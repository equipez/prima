function name = get_mexflags_name(language, stage)
%GET_MEXFLAGS_NAME Return the MEX variable for compiler or linker flags.
% LANGUAGE is 'Fortran', 'C', 'C++', or 'CPP'. STAGE is 'compiler' or 'linker'.
% For example, with gfortran on Linux,
%   get_mexflags_name('Fortran', 'compiler') returns 'FFLAGS'
%   get_mexflags_name('Fortran', 'linker') returns 'LDFLAGS'
% The two MEX previews below do not compile or link any files.
% If the detected name differs from the expected one (found manually on 20261218), warn and return the detected name.

callstack = dbstack;
funname = callstack(1).name; % Name of the current function

switch lower(stage)
case 'compiler'
    numbers = '1|100';
case 'linker'
    numbers = '2|200';
otherwise
    eid = sprintf('%s:InvalidStage', funname);
    error(eid, '%s: The stage must be ''compiler'' or ''linker''.', funname);
end

[source, mexname] = official_mex_example(language);
compiler = mex.getCompilerConfigurations(language, 'Selected');
if numel(compiler) ~= 1
    eid = sprintf('%s:NoCompiler', funname);
    error(eid, '%s: Expected one selected MEX compiler for %s. Found %d.', funname, language, numel(compiler));
end

folder = tempname;
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));
if any(strcmpi(language, {'c++', 'cpp'}))
    % The official example is a .c file. MEX selects the compiler by the file extension.
    cpp_source = fullfile(folder, [mexname, '.cpp']);
    copyfile(source, cpp_source);
    source = cpp_source;
end

% Get the flag variables from MEX, excluding the separate optimization and debug options.
args = {source, '-outdir', folder};
record = evalc('mex(''-n'', ''-v'', args{:})');
names = regexp(record, '(?m)^[ \t]*[A-Z]\w*FLAGS\w*(?=[ \t]*:)', 'match');
names = unique(strtrim(names));
names(contains(names, {'OPTIMFLAGS', 'DEBUGFLAGS'})) = [];
if isempty(names)
    eid = sprintf('%s:UnknownFlags', funname);
    error(eid, '%s: MEX listed no usable flag variables for %s.', funname, language);
end

% Replace the values in the second preview. Appending markers would identify both CFLAGS
% and CXXFLAGS when MEX defines CXXFLAGS="$CFLAGS" and compiles with $CXXFLAGS.
markers = strcat('MEX_CHECK_', names, '_END');
args = [strcat(names, '=-D', markers), args];  %#ok<NASGU> Used by evalc.
record = evalc('mex(''-n'', ''-v'', args{:})');

% Inspect only the requested commands. The variable list and SETENV can contain unused flags.
pattern = ['(?m)^[ \t]*CMDLINE(?:', numbers, ')(?:_\d+)?[ \t]*:[^\r\n]*'];
commands = regexp(record, pattern, 'match');
% Match whole macro names since the marker for FFLAGS is a prefix of the one for FFLAGS_END.
macros = regexp(strjoin(commands), '(?<=[-/]D)\w+', 'match');
found = ismember(markers, macros);
if ~any(found)
    eid = sprintf('%s:UnknownFlags', funname);
    error(eid, '%s: Could not identify the MEX %s flags for %s.', funname, stage, language);
elseif nnz(found) > 1
    eid = sprintf('%s:AmbiguousFlags', funname);
    error(eid, '%s: Multiple MEX variables reach the %s for %s (%s).', ...
        funname, stage, language, strjoin(names(found), ', '));
end
name = names{found};

expected = expected_mexflags_name(language, stage, compiler.Manufacturer);
if ~isempty(expected) && ~strcmp(name, expected)
    wid = sprintf('%s:UnexpectedFlags', funname);
    warning(wid, '%s: MEX uses %s for the %s %s flags. The expected name is %s.', ...
        funname, name, language, stage, expected);
end
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function name = expected_mexflags_name(language, stage, compiler_manufacturer)
%EXPECTED_MEXFLAGS_NAME Return the expected name, or '' if no mapping is known.

callstack = dbstack;
funname = callstack(1).name; % Name of the current function

name = '';
if ~strcmpi(language, 'fortran')
    wid = sprintf('%s:UnsupportedLang', funname);
    warning(wid, '%s: Language ''%s'' is not supported by %s.', funname, language, funname);
    return
end

compiler_manufacturer = lower(compiler_manufacturer);
if ispc && contains(compiler_manufacturer, 'intel')  % Windows with Intel Fortran
    compiler_flags_name = 'COMPFLAGS';
    linker_flags_name = 'LINKFLAGS';
elseif ispc && contains(compiler_manufacturer, 'gnu')  % Windows with MinGW
    compiler_flags_name = 'FCFLAGS';
    linker_flags_name = 'FFLAGS';
elseif ismac && contains(compiler_manufacturer, 'intel')  % macOS with Intel Fortran
    compiler_flags_name = 'FFLAGS';
    linker_flags_name = 'LDFLAGSVER';
elseif ismac && contains(compiler_manufacturer, 'nag')  % macOS with NAG Fortran
    compiler_flags_name = 'FFLAGS';
    linker_flags_name = 'LDFLAGS';
elseif isunix && ~ismac && contains(compiler_manufacturer, 'gnu')  % Linux with gfortran
    compiler_flags_name = 'FFLAGS';
    linker_flags_name = 'LDFLAGS';
else
    wid = sprintf('%s:UnrecognizedCompiler', funname);
    warning(wid, '%s: Unrecognized compiler %s on platform %s.', funname, compiler_manufacturer, computer());
    return
end

if strcmpi(stage, 'compiler')
    name = compiler_flags_name;
else
    name = linker_flags_name;
end
end
