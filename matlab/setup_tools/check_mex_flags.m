function result = check_mex_flags()
%CHECK_MEX_FLAGS Trace Fortran flags through the selected MEX configuration.
% Run check_mex_flags in MATLAB. MEX previews the build with -n.
% Each row tests one variable in a separate invocation. A "yes" means that
% the marker reached the indicated command. "unknown" means the preview
% did not supply enough information. No compiler configuration is changed.

cfg = mex.getCompilerConfigurations('Fortran', 'Selected');
if numel(cfg) ~= 1
    error('This check requires one selected Fortran MEX compiler.');
end
fprintf('MATLAB %s, %s, %s %s\n', version('-release'), computer('arch'), cfg.Name, cfg.Version);
source = fullfile(matlabroot, 'extern', 'examples', 'refbook', 'timestwo.F');
if ~isfile(source)
    source = [source, '90'];
end
if ~isfile(source)
    error('Could not find the MathWorks Fortran example timestwo.F or timestwo.F90.');
end

folder = tempname;
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));

names = {'COMPFLAGS'; 'FCFLAGS'; 'FFLAGS'; 'F90FLAGS'; 'CFLAGS'; ...
         'LINKFLAGS'; 'LDFLAGS'; 'LDFLAGSVER'; 'LINKFLAGSVER'};
comp = repmat({'unknown'}, size(names));
link = comp;
for k = 1:numel(names)
    name = names{k};
    marker = ['MEX_CHECK_', name, '_END'];
    arg = [name, '="$', name, ' -D', marker, '"'];  %#ok<NASGU> Used by evalc.
    try
        log = evalc('mex(''-n'', ''-v'', arg, source, ''-outdir'', folder)');
    catch err
        fprintf('Preview failed for %s. %s\n', name, err.message);
        continue
    end
    % Exclude the variable list and SETENV, which may contain unused flags.
    if contains(log, marker)
        comp{k} = reached(log, '1|100', marker);
        link{k} = reached(log, '2|200', marker);
    end
end
report = table(names, comp, link, 'VariableNames', {'Variable','Compile','Link'});
if nargout == 0
    disp(report);
else
    result = report;
end
end

function value = reached(log, numbers, marker)
pattern = ['(?m)^[ \t]*CMDLINE(?:', numbers, ')(?:_[0-9]+)?[ \t]*:[ \t]*[^\r\n]+'];
commands = regexp(log, pattern, 'match');
if isempty(commands)
    value = 'unknown';
elseif any(contains(commands, marker))
    value = 'yes';
else
    value = 'no';
end
end
