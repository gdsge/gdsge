function tag = compilerTag()
% COMPILERTAG  Short identity of the selected C++ MEX compiler (e.g.
%   'MSVCPP170', 'mingw64-g++', 'g++'), or 'unknown' when none is selected.
%   Used (a) by mexOmpArgs to pick per-compiler flags on Windows and (b) by
%   cacheKey so every cache-gated MEX rebuilds when the user switches
%   compilers. (b) matters for ASG models: the model MEX and asg_mex share C++
%   objects, so both must come from the same compiler.
tag = 'unknown';
try
    cc = mex.getCompilerConfigurations('C++', 'Selected');
    if ~isempty(cc); tag = char(cc(1).ShortName); end
catch
end
end
