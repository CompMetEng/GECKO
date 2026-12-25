function package_addon(geckoDir, version, outFile, identifier)
% package_addon  Pack a GECKO folder as a MATLAB Add-On (.mltbx).
%
% geckoDir  folder with GECKO, without the folder .git
% version   version of the Add-On, three numbers separated by dots
% outFile   path of the .mltbx file
% identifier  identifier of the Add-On (the same for every version, so that an installed
%            Add-On is upgraded and not duplicated)
%
% The Add-On is named 'GECKO Toolbox', as its entry on MATLAB File Exchange. Its path is the one
% that GECKOInstaller.install sets, without the tests.

assert(~isempty(char(identifier)), 'the identifier of the Add-On is empty');
assert(~isempty(regexp(version, '^\d+\.\d+\.\d+$', 'once')), 'the version must be three numbers, not %s', version);
geckoDir = char(geckoDir);
oldPath = addpath(geckoDir);
restore = onCleanup(@() path(oldPath));
paths = strsplit(GECKOInstaller.GetFilteredSubPaths(geckoDir, GECKOInstaller.FILE_FILTER), pathsep);
paths = paths(~startsWith(paths, fullfile(geckoDir, 'test')));
% only folders that hold files can be on the path of the Add-On
hasFiles = false(size(paths));
for k = 1:numel(paths)
    d = dir(paths{k});
    hasFiles(k) = any(~[d.isdir]);
end
opts = matlab.addons.toolbox.ToolboxOptions(geckoDir, char(identifier));
opts.ToolboxName = 'GECKO Toolbox';
opts.ToolboxVersion = version;
opts.Summary = 'Reconstruction, simulation and analysis of enzyme-constrained metabolic models (ecModels)';
opts.ToolboxImageFile = fullfile(geckoDir, 'img', 'gecko-addon.png');
opts.ToolboxMatlabPath = paths(hasFiles);
opts.OutputFile = outFile;
matlab.addons.toolbox.packageToolbox(opts);
fprintf('wrote %s\n', outFile);
end
