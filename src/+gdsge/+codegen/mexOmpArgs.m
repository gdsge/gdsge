function args = mexOmpArgs(compilerName)
% MEXOMPARGS  Platform-specific mex() flag arguments to compile AND link the
%   OpenMP flat kernels (asg_mex, interp_construct_mex, interp_eval_mex).
%   Splat into the mex call: mex(..., args{:}).
%
%   compilerName (optional, Windows only): name or short name of the C++
%   compiler; defaults to the selected one (gdsge.codegen.compilerTag).
%
%   The kernels call omp_set_num_threads()/omp pragmas (guarded by -DUSE_OMP),
%   so the link step must pull in the OpenMP runtime. Which mex variables carry
%   the flags depends on the compiler, not just the OS: MATLAB's MinGW options
%   file never reads COMPFLAGS/OPTIMFLAGS, so MSVC-style arguments are silently
%   dropped there and the link fails with an undefined omp_set_num_threads.
%     Windows (MSVC)  : /openmp via COMPFLAGS; MSVC links the OpenMP runtime itself.
%     Windows (MinGW) : -fopenmp on both compile (CXXFLAGS) and link (LDFLAGS).
%     Linux   (gcc)   : -fopenmp on both compile (CXXFLAGS) and link (LDFLAGS).
%     macOS           : -fopenmp to compile, libomp (-lomp) to link.
if ispc
    if nargin < 1; compilerName = gdsge.codegen.compilerTag(); end
    if contains(lower(compilerName), 'mingw')
        % -fpermissive mirrors the base toolbox's compile_asg_MinGW.m.
        args = {'CXXFLAGS=$CXXFLAGS -fopenmp -fpermissive', ...
                'LDFLAGS=$LDFLAGS -fopenmp'};
    else
        args = {'OPTIMFLAGS=/O2 /DNDEBUG', ...
                'COMPFLAGS=$COMPFLAGS /wd4267 /wd4068 /wd4091 /openmp'};
    end
elseif ismac
    % macOS mex compiles with exceptions OFF by default, but the flat_hash_map
    % kernel (asg.h) calls .at(), which can throw -> need -fexceptions.
    % -fpermissive mirrors the base toolbox's compile_asg_macOS.m.
    args = {'CXXFLAGS=$CXXFLAGS -fopenmp -fexceptions -fpermissive', ...
            'CFLAGS=$CFLAGS -fopenmp -fexceptions -fpermissive', ...
            'LDFLAGS=$LDFLAGS -lomp'};
else  % isunix && ~ismac  (Linux)
    args = {'CXXFLAGS=$CXXFLAGS -fopenmp -fexceptions', ...
            'LDFLAGS=$LDFLAGS -fopenmp'};
end
end
