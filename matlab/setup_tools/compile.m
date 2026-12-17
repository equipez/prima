function compile(solvers, mexdir, fortd, gateways, options)
%COMPILE mexifies the Fortran solvers.
% solvers: list of the solvers to mexify
% mexdir: the directory that will contain the mexified solvers
% fortd: the directory containing the source files of the Fortran solvers
% gateways: the directory containing the MEX gateways of the Fortran solvers
% options: some options

% Remarks on the working directory:
% During the compilation, it is important to work in the correct directory. Otherwise, the files can
% be linked mistakenly, leading to runtime errors such as SEGFAULT.
% 1. Each [precision, debug_flag] specifies a version of the common files; they are compiled in
% work_dir = fullfile(directory_of_common_files, pdstr(precision, debug_flag));
% 2. Each [variant, precision, debug_flag] specifies a version of the solver; it is compiled in
% work_dir = fullfile(directory_of_solver_variant, pdstr(precision, debug_flag));
% 3. When compiling the solver corresponding to [variant, precision, debug_flag], we need the
% module and object files in
% common_dir = fullfile(directory_of_common_files, pdstr(precision, debug_flag)).
% 4. All the working directories (i.e., `work_dir`) should be sanitized (i.e., removing the existing
% module and object files) before the compilation.
%
% Remarks on the compilation options -O and -g:
% -O and -g may lead to (slightly) different behaviors of the mexified code. This was observed
% on 2021-09-09 in a test of NEWUOA on the AKIVA problem of CUTEst. It was because the mexified code
% produced different results when it was supposed to evaluate COS(0.59843577329095299_DP) amid OTHER
% CALCULATIONS: with -O, the result was 0.82621783366991353; with -g, it became 0.82621783366991364.
% Bizarrely, if we write a short Fortran program to evaluate only COS(0.59843577329095299_DP),
% then the result is always 0.82621783366991364, regardless of -O or -g. No idea why.


% COMPILE starts

% Directories
cpwd = pwd();  % The current directory, which may not be the directory containing this m file.
% `modern_fortd`: the directory containing the modernized source files of the Fortran solvers
modern_fortd = fortd;
% `classical_fortd`: the directory containing the classical source files of the Fortran solvers
classical_fortd = fullfile(fortd, 'classical');
% `common`: the directory that contains some common source files shared by all the Fortran solvers
common = fullfile(fortd, 'common');

% `options.debug_only` and `options.debug` indicate whether to compile the debugging version of the
% solvers. `debug_only` prevails if both of them are present (e.g., debug_only = true, debug = false).
% `debug_only` is needed only during the development to save compilation time.
if isfield(options, 'debug_only') && islogicalscalar(options.debug_only) && options.debug_only
    debug_flags = {true};
elseif isfield(options, 'debug') && islogicalscalar(options.debug) && options.debug
    debug_flags = {true, false};
else
    debug_flags = {false};  % This is the default: only compile the non-debugging optimized version.
end
precisions = all_precisions();
variants = all_variants();

% `options.verbose` indicates whether to do the compilation in the verbose mode.
verbose = (isfield(options, 'verbose') && islogicalscalar(options.verbose) && options.verbose);
if verbose
    verbose_option = '-v';
else
    verbose_option = '-silent';
end


% Modify the options for the compiler and the linker.
% See Append Compiler Options and Link Command Options in https://www.mathworks.com/help/matlab/ref/mex.html.
% 1. We force the Fortran compiler to allocate arrays on the heap instead of the stack. Otherwise,
% the solvers will encounter stack overflow when the problem size is large. As of gfortran 12.0,
% `-fno-stack-arrays` is indeed the default, and we specify it for safety; as of Intel oneAPI
% 2023.1.0, `-no-heap-arrays` is the default, so we must specify `-heap-arrays`.
% N.B.: We assume that the function evaluation is much more expensive than the memory allocation,
% so the performance loss due to the heap allocation is negligible. This is true for derivative-free
% optimization, but may not be true for optimization with derivatives.
% 2. We require the Fortran compiler to compile the solvers so that they can be called recursively.
% Otherwise, the solvers will not work properly in recursive invocations. See
% https://fortran-lang.discourse.group/t/frecursive-assume-recursion-and-recursion-thread-safety
compiler_configurations = mex.getCompilerConfigurations('fortran', 'selected');
compiler_manufacturer = lower(compiler_configurations.Manufacturer);
% Get the major version of the compiler. `sscanf(..., '%d')` stops at the first non-digit, so it
% works for '14', '14.1', '14.1.2', etc.
compiler_major_version = sscanf(compiler_configurations.Version, '%d');
if isempty(compiler_major_version)
    compiler_major_version = NaN;  % Failed to get the version number
end

% Before starting, define the names of the compiler and linker flags to modify according to the
% platform and compiler.
% N.B.:
% 1. On Windows with MinGW,  the compiler options should be passed via FCFLAGS rather than COMPFLAGS.
% This seems to be undocumented.
% 2. On macOS with Intel compiler, the linker options should be passed via `LDFLAGSVER`; on Windows
% with MinGW, it is `FFLAGS`. Setting `LDFLAGS` or `LINKFLAGS` does not work, although the latter is
% suggested at https://www.mathworks.com/help/matlab/ref/mex.html.
if ispc && contains(compiler_manufacturer, 'intel')  % Windows with Microsoft Visual Studio compilers
    compiler_flags_name = 'COMPFLAGS';
    linker_flags_name = 'LINKFLAGS';
elseif ispc && contains(compiler_manufacturer, 'gnu')  % Windows with MinGW
    compiler_flags_name = 'FCFLAGS';
    linker_flags_name = 'FFLAGS';
elseif ismac && contains(compiler_manufacturer, 'intel')  % macOS with Intel compiler
    compiler_flags_name = 'FFLAGS';
    linker_flags_name = 'LDFLAGSVER';
elseif ismac && contains(compiler_manufacturer, 'nag')  % macOS with nagfor
    compiler_flags_name = 'FFLAGS';
    linker_flags_name = 'LDFLAGS';
else  % on Linux
    compiler_flags_name = 'FFLAGS';
    linker_flags_name = 'LDFLAGS';
end

% Set `extra_compiler_options` to the extra compiler options needed by the Fortran compiler.
extra_compiler_options = '';
if contains(compiler_manufacturer, 'gnu')  % gfortran
    % 1. -Wno-missing-include-dirs is needed to suppress the warning about missing include directories
    % when Simulink is not installed. Note the space before the new options.
    % 2. Due to a bug of MinGW 8 on Windows, `-g` causes "internal compiler error: in based_loc_descr, at dwarf2out.c:14264"
    if ispc && compiler_major_version ~= 8
        extra_compiler_options = [extra_compiler_options, ' -g'];
    end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    extra_compiler_options = [extra_compiler_options, ' -Wno-missing-include-dirs -fno-stack-arrays -frecursive -fbacktrace'];
    extra_compiler_options = [extra_compiler_options, ' -fno-stack-protector'];
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    % -ftrampoline-impl=heap instructs the compiler to put the trampolines on the heap instead of the
    % stack. This option is available since gcc/gfortran 14. Without this option, executable stacks
    % will be generated by the internal subroutines passed as actual arguments. This is related to
    % an issue with MATLAB R2025a+ on Linux, which segfaults when handling Fortran MEX files with internal
    % procedures. For details, see the `support_internal_procedures` part below and
    % https://fortran-lang.discourse.group/t/implementation-of-a-parametrized-objective-function-without-using-module-variables-or-internal-subroutines/9919?u=zaikunzhang
    % First, get the major version of GCC corresponding to the libgcc used by the Fortran MEX
    % (it is $MATLABROOT/sys/os/glnxa64/libgcc_s.so.1 by default, but we will not rely on this path).
    try
        gcc_version = getMexLibgcc().latestGccVersion;  % Latest gcc version string embedded in libgcc
    catch exception
        gcc_version = '';
        % As of 20250902, getMexLibgcc supports only Linux; indeed, if MEX is configured according
        % to the documentation of MathWorks, compiler_manufacturer contains 'gnu' only on Linux
        % and Windows with MinGW, but getMexLibgcc uses ldd, which is not included in MinGW.
        if verbose && isunix && ~ismac
            warning('prima:FailToGetGccVersion', 'Fail to get the version of libgcc: %s', exception.message);
        end
    end
    gcc_major_version = sscanf(gcc_version, '%d');
    if isempty(gcc_major_version)
        gcc_major_version = NaN;  % Failed to get the version number
    end
    % Now add -ftrampoline-impl=heap if both the Fortran compiler and libgcc are of version 14+.
    if compiler_major_version >= 14 && gcc_major_version >= 14
        extra_compiler_options = [extra_compiler_options, ' -ftrampoline-impl=heap'];  % Note the space
    end
elseif contains(compiler_manufacturer, 'intel')  % Intel compiler
    if ispc
        extra_compiler_options = [extra_compiler_options, ' /Z7 /heap-arrays /assume:recursion /traceback'];
    else
        extra_compiler_options = [extra_compiler_options, ' -g -heap-arrays -assume recursion -traceback'];
    end
elseif contains(compiler_manufacturer, 'nag')  % NAG compiler
    extra_compiler_options = [extra_compiler_options, ' -g -recursive -thread_safe'];
else
    warning('prima:UnrecognizedCompiler', 'Unrecognized compiler %s. The package may not work.', ...
        compiler_configurations.Name);
end

% Set `compiler_options` so that `extra_compiler_options` is appended to the compiler flags when
% MEX is called  with `compiler_options`.
compiler_options = append_flags(compiler_flags_name, extra_compiler_options);


% Set `extra_linker_options` to the extra linker options needed by the Fortran compiler.
extra_linker_options = '';

% Zaikun 20240216: The following is a workaround for https://github.com/libprima/prima/issues/161,
% where MEX fails due to incompatibility between the new linker of Xcode 15 on macOS and Intel oneAPI 2023.
% The fix is to replace the linker option "-undefined error" with "-undefined dynamic_lookup".
% See also https://github.com/libprima/prima/issues/158.
if ismac && contains(compiler_manufacturer, 'intel')  % macOS with Intel compiler
    extra_linker_options = '-undefined dynamic_lookup';
end

% Zaikun 20261213: The following circumvents a bug of MinGW 12--16 that causes MATLAB to crash on
% Windows during formatted I/O of MEX functions. Briefly speaking, during formatted I/O, MinGW
% libgfortran may restore a locale using a pointer invalidated by UCRT. We wrap setlocale to
% preserve the queried numeric locale. For details, see https://github.com/libprima/prima/pull/321.
% N.B.:
% 1. We assume that MinGW 17 will fix this issue. Otherwise, revise the version range below when new
% versions of MinGW are available.
% 2. This workaround makes the MEX functions thread-unsafe and recursion-unsafe due to a saved
% module variable in setlocale_wrapper.f90. Thus we should apply it only when necessary.
use_setlocale_wrapper = ispc && contains(compiler_manufacturer, 'gnu') && ...
    compiler_major_version >= 12 && compiler_major_version <= 16;
if use_setlocale_wrapper
    % Intercept both direct calls and calls via the MinGW DLL import pointer.
    extra_linker_options = ['-Wl,--wrap=setlocale,--wrap=__imp_setlocale,', ...
        '--defsym,__wrap___imp_setlocale=prima_setlocale_import'];
    if verbose
        warning('prima:ThreadRecursionUnsafe', ...
            ['MinGW 12--16 has a bug that causes MATLAB to crash on Windows during formatted I/O of MEX functions.\n', ...
            '         PRIMA is adapted to circumvent this but it becomes thread-unsafe and recursion-unsafe.']);
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Zaikun 20250720:
% The following code is to circumvent a problem in MATLAB R2025a+, which segfaults on Linux when the
% Fortran files contain internal procedures that are passed as actual arguments to other procedures,
% provided that the Fortran compiler is gfortran and the option -ftrampoline-impl=heap is not used.
% To avoid this, if gfortran is being used without -ftrampoline-impl=heap (effectively means we are
% on Linux and either gfortran or libgcc is below 14; see the definition of extra_compiler_options),
% we replace gateways/*_mex.F90 with gateways/R2025a/*_mex.F90,
% and fortd/classical/cobyla/cobyla.f90 with gateways/R2025a/classical_cobyla.f90,
% the latter of which use module variables instead of internal procedures. The price is that PRIMA
% becomes thread-unsafe and recursion-unsafe. See MathWorks Technical Support Case 07931486 and
% https://www.mathworks.com/matlabcentral/answers/2179869-why-does-my-fortran-mex-file-with-internal-subroutines-crash-on-linux-with-matlab-r2025a
% https://www.mathworks.com/matlabcentral/answers/2178414-bug-matlab-2025a-segfaults-on-ubuntu-when-handling-fortran-mex-files-with-internal-subroutines
% https://stackoverflow.com/questions/79699706/matlab-2025a-vs-fortran-mex-files-with-internal-subroutines
% https://fortran-lang.discourse.group/t/implementation-of-a-parametrized-objective-function-without-using-module-variables-or-internal-subroutines
% https://stackoverflow.com/questions/79705107/fortran-implementating-a-parametrized-objective-function-without-using-module-v
% When both gfortran and libgcc being used are of version 14+ (the latter depends on MATLAB),
% -ftrampoline-impl=heap is included in extra_compiler_options, and the problem should disappear.
%
% Zaikun 20261215:
% MinGW on Windows also has the problem of executable stacks when handling internal procedures, yet
% MATLAB R2025a+ does not segfault on Windows as of 20261215. The above mentioned MathWorks answer
% 2179869 explicitly says that the problem is on Linux only. So we do not need to worry about
% Windows. The other two compilers (nagfor 7.2+ and ifx 2025.2+) supported by MATLAB do not have
% this problem as of 20261215, because they do not use executable stacks when handling internal procedures.
matlab_supports_ip = isMATLABReleaseOlderThan('R2025a') || ispc || ismac;
compiler_supports_ip = (~contains(compiler_manufacturer, 'gnu') || contains(compiler_options, '-ftrampoline-impl=heap'));
support_internal_procedures = (matlab_supports_ip || compiler_supports_ip);
if ~support_internal_procedures
    if verbose
        warning('prima:ThreadRecursionUnsafe', ...
            ['MATLAB R2025a and above encounters segmentation faults when handling Fortran MEX files with internal procedures.\n', ...
            '         PRIMA is adapted to circumvent this but it becomes thread-unsafe and recursion-unsafe.']);
    end
    % Replace the files. N.B.: The .*90 files have become .* after the code refactoring in setup.m.
    replacement_dir = fullfile(gateways, 'R2025a');
    for isol = 1 : length(solvers)
        solver = solvers{isol};
        copyfile(fullfile(replacement_dir, [solver, '_mex.F']), fullfile(gateways, [solver, '_mex.F']));
        if strcmp(solver, 'cobyla')
            % For COBYLA, we also need to replace the classical cobyla.f.
            copyfile(fullfile(replacement_dir, 'classical_cobyla.f'), fullfile(fortd, 'classical', 'cobyla', 'cobyla.f'));
        end
    end
end

% On Linux with gfortran, if internal procedures are supported, suppress the warning about executable
% stacks if the linker selected by gfortran supports `--no-warn-execstack`.
if isunix && ~ismac && contains(compiler_manufacturer, 'gnu') && support_internal_procedures
    compiler = compiler_configurations.Details.CompilerExecutable;
    [status, linker_help] = system(sprintf('"%s" -Wl,--help', compiler));
    if status == 0 && contains(linker_help, '--no-warn-execstack')
        extra_linker_options = '-Wl,--no-warn-execstack';
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Set `linker_options` so that `extra_linker_options` is appended to the linker flags when
% MEX is called  with `linker_options`.
linker_options = append_flags(linker_flags_name, extra_linker_options);


% Build the MEX options shared by all compiling processes below.
common_mex_options = {verbose_option, compiler_options, linker_options};


% Name of the file that contains the list of Fortran files. There should be such a file in each
% Fortran source code directory, and the list should indicate the dependence among the files.
filelist = 'ffiles.txt';


% Compile the common files. They are shared by all solvers. We compile them only once.
% Common Fortran source files.
common_files = [list_files(common, filelist), fullfile(gateways, 'fmxapi.F'), fullfile(gateways, 'cbfun.F')];

% gateways/debug.F contains debugging subroutines tailored for MEX. It replaces common/debug.F.
copyfile(fullfile(gateways, 'debug.F'), common);

% gateways/fprint.F contains printing subroutines tailored for MEX. It replaces common/fprint.f.
% N.B.: In the following, `delete` should not be called after `copyfile`, or it will not work on
% Windows and macOS. On Windows, it is likely because of the case insensitivity of the file system.
delete(fullfile(common, 'fprint.f'));
copyfile(fullfile(gateways, 'fprint.F'), common);
% Replace "fprint.f" with "fprint.F" in `common_files`.
common_files = replace(common_files, 'fprint.f', 'fprint.F');

% common/ppf.h contains preprocessing directives. It is needed only when compiling the common files.
header_file = fullfile(common, 'ppf.h');
header_file_bak = fullfile(common, 'ppf.bak');
copyfile(header_file, header_file_bak);

if use_setlocale_wrapper
    % setlocale_wrapper.f90 is needed for the setlocale workaround; see https://github.com/libprima/prima/pull/321.
    common_files{end + 1} = fullfile(gateways, 'setlocale_wrapper.f');
end

fprintf('Compiling the common files ... ');
for idbg = 1 : length(debug_flags)
    mex_options = [common_mex_options, {['-', dbgstr(debug_flags{idbg})]}];
    for iprc = 1 : length(precisions)
        prepare_header(header_file, precisions{iprc}, debug_flags{idbg});
        work_dir = fullfile(common, pdstr(precisions{iprc}, debug_flags{idbg}));
        prepare_work_dir(work_dir);
        % Keep a copy of the modified header file in the working directory for debugging purposes.
        % It is NOT used during the compilation. Removing it does not affect the compilation.
        copyfile(header_file, fullfile(work_dir, 'ppf.h'));
        cd(work_dir);
        % We can NOT write the loop below as `mex(mex_options{:}, '-c', common_files{:});`
        % Because such a command may not respect the order of common_files{:}, which is critical here.
        for icf = 1 : length(common_files)
            if verbose
                mex(mex_options{:}, '-c', common_files{icf});
            else
                evalc('mex(mex_options{:}, ''-c'', common_files{icf})');  % Suppress the output.
            end
            % The module/object files are dumped to the current directory, namely `work_dir`.
        end
    end
end
fprintf('Done.\n');


% Compile the solvers.
for isol = 1 : length(solvers)
    solver = solvers{isol};
    fprintf('Compiling %s ... ', solver);
    gateway = fullfile(gateways, [solver, '_mex.F']);
    for ivar = 1 : length(variants)
        if strcmp(variants{ivar}, 'classical')
            soldir = fullfile(classical_fortd, solver);
        else
            soldir = fullfile(modern_fortd, solver);
        end
        for idbg = 1 : length(debug_flags)
            if strcmp(variants{ivar}, 'classical') && debug_flags{idbg}
                % The support for the classical variant is limited. No debugging version.
                continue
            end
            mex_options = [common_mex_options, {['-', dbgstr(debug_flags{idbg})]}];
            for iprc = 1 : length(precisions)
                work_dir = fullfile(soldir, pdstr(precisions{iprc}, debug_flags{idbg}));
                prepare_work_dir(work_dir);
                common_dir = fullfile(common, pdstr(precisions{iprc}, debug_flags{idbg}));
                copyfiles(list_mod_files(common_dir), work_dir);
                cd(work_dir);
                src_files = list_files(soldir, filelist);
                % We can NOT write the loop below as `mex(mex_options{:}, '-c', common_files{:});`
                % Because such a command may not respect the order of common_files{:}, which is critical here.
                for isf = 1 : length(src_files)
                    if verbose
                        mex(mex_options{:}, '-c', src_files{isf});
                    else
                        evalc('mex(mex_options{:}, ''-c'', src_files{isf})');  % Suppress the output.
                    end
                    % The module/object files are dumped to the current directory, namely `work_dir`.
                end
                obj_files = [list_obj_files(common_dir), list_obj_files(work_dir)];
                mexname = get_mexname(solver, precisions{iprc}, debug_flags{idbg}, variants{ivar});
                if verbose
                    mex(mex_options{:}, obj_files{:}, gateway, '-output', mexname, '-outdir', mexdir);
                else
                    evalc('mex(mex_options{:}, obj_files{:}, gateway, ''-output'', mexname, ''-outdir'', mexdir)');  % Suppress the output.
                end
                % On macOS, .o files are produced in `mexdir`. Remove them.
                cellfun(@(filename) delete(filename), list_modo_files(mexdir));
            end
        end
    end
    fprintf('Done.\n');
end


% Restore header_file.
if exist(header_file_bak, 'file')
    movefile(header_file_bak, header_file);
end

cd(cpwd);  % Go back to `cpwd`.


% COMPILE ends
return


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function files = list_files(directory, filelist)
%LIST_FILES lists the files in `directory` according to `filelist`, which should be a plain text
% file under `directory`.

files = regexp(fileread(fullfile(directory, filelist)), '\n', 'split');
files = strtrim(files(~cellfun(@isempty, files)));
files = fullfile(directory, files);

% LIST_FILES ends
return


function prepare_header(header_file, precision, debug_flag)
%PREPARE_HEADER prepares `header_file` for the compilation according to `precision` and `debug_flag`.

switch precision
case {'h', 'half'}
    rep_str(header_file, '#define PRIMA_REAL_PRECISION 32', '#define PRIMA_REAL_PRECISION 16');
    rep_str(header_file, '#define PRIMA_REAL_PRECISION 64', '#define PRIMA_REAL_PRECISION 16');
    rep_str(header_file, '#define PRIMA_REAL_PRECISION 128', '#define PRIMA_REAL_PRECISION 16');
    rep_str(header_file, '#define PRIMA_HP_AVAILABLE 0', '#define PRIMA_HP_AVAILABLE 1');
    rep_str(header_file, '#define PRIMA_QP_AVAILABLE 1', '#define PRIMA_QP_AVAILABLE 0');
case {'s', 'single'}
    rep_str(header_file, '#define PRIMA_REAL_PRECISION 16', '#define PRIMA_REAL_PRECISION 32');
    rep_str(header_file, '#define PRIMA_REAL_PRECISION 64', '#define PRIMA_REAL_PRECISION 32');
    rep_str(header_file, '#define PRIMA_REAL_PRECISION 128', '#define PRIMA_REAL_PRECISION 32');
    rep_str(header_file, '#define PRIMA_HP_AVAILABLE 1', '#define PRIMA_HP_AVAILABLE 0');
    rep_str(header_file, '#define PRIMA_QP_AVAILABLE 1', '#define PRIMA_QP_AVAILABLE 0');
case {'q', 'quadruple'}
    rep_str(header_file, '#define PRIMA_REAL_PRECISION 16', '#define PRIMA_REAL_PRECISION 128');
    rep_str(header_file, '#define PRIMA_REAL_PRECISION 32', '#define PRIMA_REAL_PRECISION 128');
    rep_str(header_file, '#define PRIMA_REAL_PRECISION 64', '#define PRIMA_REAL_PRECISION 128');
    rep_str(header_file, '#define PRIMA_HP_AVAILABLE 1', '#define PRIMA_HP_AVAILABLE 0');
    rep_str(header_file, '#define PRIMA_QP_AVAILABLE 0', '#define PRIMA_QP_AVAILABLE 1');
otherwise
    rep_str(header_file, '#define PRIMA_REAL_PRECISION 16', '#define PRIMA_REAL_PRECISION 64');
    rep_str(header_file, '#define PRIMA_REAL_PRECISION 32', '#define PRIMA_REAL_PRECISION 64');
    rep_str(header_file, '#define PRIMA_REAL_PRECISION 128', '#define PRIMA_REAL_PRECISION 64');
    rep_str(header_file, '#define PRIMA_HP_AVAILABLE 1', '#define PRIMA_HP_AVAILABLE 0');
    rep_str(header_file, '#define PRIMA_QP_AVAILABLE 1', '#define PRIMA_QP_AVAILABLE 0');
end

if debug_flag
    rep_str(header_file, '#define PRIMA_DEBUGGING 0', '#define PRIMA_DEBUGGING 1');
else
    rep_str(header_file, '#define PRIMA_DEBUGGING 1', '#define PRIMA_DEBUGGING 0');
end

% PREPARE_HEADER ends
return


function s = pdstr(precision, debug_flag)
%PDSTR returns a string according to `precision` and `debug_flag`.
s = [precision(1), dbgstr(debug_flag)];
% PDSTR ends
return


function prepare_work_dir(directory)
%PREPARE_WORKDIR prepares `directory` for the compilation: if it does not exist, create it;
% otherwise, clean it up.
if exist(directory, 'dir')
    % Clean up `directory` so that it is proper for the compilation. Without doing this, files may
    % be linked mistakenly, leading to runtime errors such as SEGFAULT.
    cellfun(@(filename) delete(filename), list_modo_files(directory));
else
    mkdir(directory);
end
% PREPARE_WORKDIR ends
return


function mod_files = list_mod_files(dir_name)
%LIST_MOD_FILES lists all module files (*.mod) in a directory

mod_files = files_with_wildcard(dir_name, '*.mod');

return


function obj_files = list_obj_files(dir_name)
%LIST_OBJ_FILES lists all object files (*.o, *.obj) in a directory

obj_files = [files_with_wildcard(dir_name, '*.o'), files_with_wildcard(dir_name, '*.obj')];

return


function modo_files = list_modo_files(dir_name)
%LIST_MODO_FILES lists all module or object files in a directory

modo_files = [list_mod_files(dir_name), list_obj_files(dir_name)];

return


function flags = append_flags(flags_name, extra_flags)
%APPEND_FLAGS returns a string that can be passed to MEX to append `extra_flags` to the existing
% flags specified by `flags_name`.

flags = [flags_name, '="$', flags_name, ' ', extra_flags, '"'];

return
