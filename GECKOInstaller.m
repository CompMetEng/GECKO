classdef GECKOInstaller
    % GECKOInstaller
    %   Support for installing and uninstalling
    %   Run GECKOInstaller.install to install (will set up the path in MATLAB)
    %   Run GECKOInstaller.uninstall to clear the path from MATLAB
    %   To install, you first need to cd to the GECKO root.

    methods (Static)
        function install
            sourceDir = fileparts(which(mfilename));
            paths = GECKOInstaller.GetFilteredSubPaths(sourceDir, GECKOInstaller.FILE_FILTER);

            GECKOInstaller.checkRAVENversion('3.0.0'); % Minimum RAVEN version
            % checkRaven adds RAVEN to the path, downloads the binaries that are
            % missing (HiGHS, libSBML) and tests model import and the solvers.
            if exist('checkRaven','file') == 2
                checkRaven;
            end
            GECKOInstaller.checkRAVENExperiments(); % loadExperimentData and related functions of RAVEN

            % Check unique function names
            if ~exist("checkFunctionUniqueness.m")
                error(['Cannot find RAVEN Toolbox in the MATLAB path. Make ' ...
                    'sure you have installed RAVEN in accordance to the ' ...
                    'following instructions, including running ''checkRaven'': ' ...
                    'https://raven-docs.readthedocs.io/en/latest/installation/raven.html'])
            else
                status=checkFunctionUniqueness(paths);
                if ~status
                    error(['You might have multiple GECKO installations in your ' ...
                        'MATLAB path. Rerun GECKOInstaller.install after ' ...
                        'resolving the conflicting functions.'])
                end
            end
            if ~GECKOInstaller.isAddOnFolder(sourceDir) % MATLAB sets the path of an Add-On
                addpath(paths);
                savepath;
            end
            GECKOInstaller.checkGECKOversion;
        end
        function uninstall
            sourceDir = fileparts(which(mfilename));
            if GECKOInstaller.isAddOnFolder(sourceDir)
                error('GECKO:addOn', ['This GECKO version is installed as MATLAB Add-On. Uninstall it under ' ...
                    'Add-Ons > Manage Add-Ons (from R2025a: the Add-Ons panel).'])
            end
            paths = GECKOInstaller.GetFilteredSubPaths(sourceDir, GECKOInstaller.FILE_FILTER);
            rmpath(paths);
            savepath;
        end
        function path = getGECKOMainPath()
            path = fileparts(which(mfilename));
            path = strrep(path, '\', '/'); %get rid of backslashes in Windows
            if ~endsWith(path, '/')
                path = strcat(path,'/');
            end
        end

        function newPaths = GetFilteredSubPaths(path_, filter_)
            pathSep = pathsep();
            %Check that there are no separators in the path - that will cause
            %problems since the separator is used to separate paths in a string
            if contains(path_, pathSep)
                error('The path in which GECKO resides may not contain semicolons for this installation to work!');
            end
            paths = genpath(path_);
            splitPaths = strsplit(paths, pathSep);
            %remove the last, it is empty
            splitPaths = splitPaths(1,1:end-1);
            % The filter applies to the folders below path_, not to the
            % folders that hold GECKO.
            relPaths = cellfun(@(p) p(numel(path_)+1:end), splitPaths, 'UniformOutput', false);
            matches = regexp(relPaths, filter_, 'match');
            okPaths = cellfun(@isempty, matches);
            pathsLeft = splitPaths(1,okPaths);
            newPaths = char(join(pathsLeft, pathSep));
        end

        function checkRAVENExperiments()
            % GECKO scores and constrains models against measured conditions with
            % the functions of the experiments folder of RAVEN (loadFluxData,
            % loadExperimentData, simulateConditions, computeCarbonWeights,
            % experimentDistance, applyFluxDataConstraints). The version check
            % ignores the pre-release suffix of RAVEN, so it cannot tell a RAVEN
            % that has these functions from one that has not.
            if exist('loadExperimentData','file') ~= 2 || exist('applyFluxDataConstraints','file') ~= 2
                error(['The installed RAVEN does not have the experiments functions ' ...
                    '(loadExperimentData, applyFluxDataConstraints, ...), which GECKO requires. ' ...
                    'Upgrade RAVEN by following the instructions available ' ...
                    '<a href="https://raven-docs.readthedocs.io/en/latest/installation/raven.html#upgrade">here</a>.'])
            end
        end

        function checkRAVENversion(minmVer)
            wrongVersion = false;
            try
                if exist('checkRaven','file') == 2
                    currVer = checkRaven('versionOnly');
                else
                    currVer = checkInstallation('versionOnly');
                end
                if strcmp(currVer,'develop')
                    printOrange('WARNING: Cannot determine your RAVEN version as it is in a development branch.\n');
                else
                    % A pre-release suffix of the installed RAVEN (3.0.0b2) is
                    % ignored: it satisfies the minimum 3.0.0.
                    wrongVersion = GECKOInstaller.isOlderVersion( ...
                        GECKOInstaller.releaseOf(currVer), minmVer);
                end
            catch
                warning(['Cannot find RAVEN Toolbox in the MATLAB path, or the version ' ...
                    'is too old for this GECKO version (RAVEN ' minmVer ' is required). ' ...
                    'Make sure you have installed RAVEN following the instructions available '...
                    '<a href="https://raven-docs.readthedocs.io/en/latest/installation/raven.html#install">here</a>, '...
                    'including running ''checkRaven''.'])
            end
            if wrongVersion && startsWith(currVer,'2.')
                error('GECKO:raven2',['RAVEN %s is installed, and this GECKO version works only with RAVEN 3 ' ...
                    '(%s or later). RAVEN 3 is a separate installation, not an update of RAVEN 2. Install it by following ' ...
                    'the instructions available <a href="https://raven-docs.readthedocs.io/en/latest/installation/raven.html#install">here</a>. ' ...
                    'To continue with RAVEN 2, use GECKO 3.'], currVer, minmVer)
            elseif wrongVersion
                error(['Installed RAVEN version is %s, while the minimum is %s. '...
                    'Upgrade RAVEN by following the instructions available ' ...
                    '<a href="https://raven-docs.readthedocs.io/en/latest/installation/raven.html#upgrade">here</a>. ' ...
                    'Do not attempt to run GECKO before upgrading.'], ...
                    currVer,minmVer)
            end
        end

        function checkGECKOversion
            sourceDir = fileparts(which(mfilename));
            hasGit=isfolder(fullfile(sourceDir,'.git'));
            
            if exist(fullfile(sourceDir,'version.txt'), 'file') == 2
                currVer = fgetl(fopen(fullfile(sourceDir,'version.txt')));
                fclose('all');
                fprintf('GECKO version %s installed',currVer)
                try
                    newVer=strtrim(webread('https://raw.githubusercontent.com/CompMetEng/GECKO/main/version.txt'));
                    if GECKOInstaller.isOlderVersion(currVer, newVer)
                        fprintf(', newer version %s is available',newVer)
                        fprintf('\n%s\n', GECKOInstaller.updateInstructions(hasGit));
                    else
                        fprintf('\n');
                    end
                catch
                    fprintf('\n');
                end
            else
                fprintf('GECKO installed, unknown version (cannot find version.txt).\n')
            end
        end
    end

    methods (Static, Hidden)
        function yes = isAddOnFolder(folder)
            % isAddOnFolder  True for a folder below the installation folder
            % of MATLAB Add-Ons, which has the name 'MATLAB Add-Ons' unless
            % the user changed the setting.
            yes = contains(folder, 'MATLAB Add-Ons');
            try
                s = settings;
                addOnFolder = char(s.matlab.addons.InstallationFolder.ActiveValue);
                yes = yes || (~isempty(addOnFolder) && startsWith(folder, [addOnFolder filesep]));
            catch
            end
        end

        function text = updateInstructions(hasGit)
            % updateInstructions  How to update a GECKO that is a git clone
            % (hasGit true) or a downloaded copy (false).
            if hasGit
                text = 'Run git pull in your favourite git client to update GECKO';
            else
                text = 'Instructions on how to upgrade <a href="https://gecko-docs.readthedocs.io/en/latest/installation/">here</a>';
            end
        end

        function older = isOlderVersion(ver, refVer)
            % isOlderVersion  True if version string ver precedes refVer.
            % Compares major.minor.patch numerically, from major down to
            % the first number that differs. Pre-releases of one release
            % come before the release itself (4.0.0b1 before 4.0.0) and
            % are ordered by type (a, b, rc) and then by number, so
            % 4.0.0b2 is older than 4.0.0b10 and 4.0.0rc1.
            [verNum, verPre] = GECKOInstaller.parseVersion(ver);
            [refNum, refPre] = GECKOInstaller.parseVersion(refVer);
            verKey = [verNum verPre];
            refKey = [refNum refPre];
            firstDiff = find(verKey ~= refKey, 1);
            older = ~isempty(firstDiff) && verKey(firstDiff) < refKey(firstDiff);
        end

        function release = releaseOf(ver)
            % releaseOf  The major.minor.patch part of a version string
            % without its pre-release suffix (3.0.0b2 gives 3.0.0).
            num = GECKOInstaller.parseVersion(ver);
            release = sprintf('%d.%d.%d', num);
        end

        function [num, pre] = parseVersion(ver)
            % parseVersion  Leading numbers of major.minor.patch, and the
            % rank of the pre-release suffix of the patch number as
            % [type number]: type 1, 2 and 3 for a, b and rc (0 for any
            % other suffix), Inf for a release without suffix.
            parts = strsplit(strtrim(char(ver)), '.');
            parts(end+1:3) = {'0'};
            num = zeros(1,3);
            for i = 1:3
                lead = regexp(parts{i}, '^\d+', 'match', 'once');
                if ~isempty(lead)
                    num(i) = str2double(lead);
                end
            end
            if ~isempty(regexp(parts{3}, '^\d*$', 'once'))
                pre = [Inf 0];
                return
            end
            suffix = regexprep(parts{3}, '^\d*[-_]?', '');
            tok = regexp(lower(suffix), '^([a-z]*)(\d*)', 'tokens', 'once');
            type = find(strcmp(tok{1}, {'a', 'b', 'rc'}));
            if isempty(type)
                type = 0;
            end
            number = str2double(tok{2});
            if isnan(number)
                number = 0;
            end
            pre = [type number];
        end
    end

    properties (Constant)
        % Folders left out of the path, by name, below the GECKO root.
        FILE_FILTER = '(^|[\\/])(\.git|\.idea|tutorials|\.github|_MACOSX|doc)([\\/]|$)';
    end
end
