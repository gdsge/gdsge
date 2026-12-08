function key = cacheKey(sourceText, tag)
% CACHEKEY  Text stored in a <name>.cache file: the compiled source plus one
%   trailing line naming the compiler that built the binary. needsCompile
%   compares this text, so a compiler switch invalidates the cache.
%   stripCompilerLine = cacheKey('strip', text) removes that line again
%   (the legacy cppCache output of gdsge_codegen is the bare source).
if nargin >= 2 && strcmp(sourceText, 'strip')
    key = regexprep(tag, '\n// gdsge-compiler: [^\n]*$', '');
    return;
end
if nargin < 2; tag = gdsge.codegen.compilerTag(); end
key = [sourceText newline '// gdsge-compiler: ' tag];
end
