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
            addpath(paths);
            savepath;
            GECKOInstaller.checkGECKOversion;
        end
        function uninstall
            sourceDir = fileparts(which(mfilename));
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
            matches = regexp(splitPaths, filter_, 'match');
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
                        if hasGit
                            fprintf('\nRun git pull in your favourite git client to update GECKO\n');
                        else
                            fprintf('\nInstructions on how to upgrade <a href="https://gecko-docs.readthedocs.io/en/latest/installation/">here</a>\n');
                        end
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
        function older = isOlderVersion(ver, refVer)
            % isOlderVersion  True if version string ver precedes refVer.
            % Compares major.minor.patch numerically, from major down to
            % the first number that differs. A pre-release suffix on the
            % patch number (e.g. 4.0.0b1) ranks before the release itself
            % (4.0.0); two pre-releases of one release compare as equal.
            [verNum, verPre] = GECKOInstaller.parseVersion(ver);
            [refNum, refPre] = GECKOInstaller.parseVersion(refVer);
            firstDiff = find(verNum ~= refNum, 1);
            if isempty(firstDiff)
                older = verPre && ~refPre;
            else
                older = verNum(firstDiff) < refNum(firstDiff);
            end
        end

        function release = releaseOf(ver)
            % releaseOf  The major.minor.patch part of a version string
            % without its pre-release suffix (3.0.0b2 gives 3.0.0).
            num = GECKOInstaller.parseVersion(ver);
            release = sprintf('%d.%d.%d', num);
        end

        function [num, isPre] = parseVersion(ver)
            % parseVersion  Leading numbers of major.minor.patch, and
            % whether the patch number carries a pre-release suffix.
            parts = strsplit(strtrim(char(ver)), '.');
            parts(end+1:3) = {'0'};
            num = zeros(1,3);
            for i = 1:3
                lead = regexp(parts{i}, '^\d+', 'match', 'once');
                if ~isempty(lead)
                    num(i) = str2double(lead);
                end
            end
            isPre = ~isempty(regexp(parts{3}, '^\d*[^\d]', 'once'));
        end
    end

    properties (Constant)
        FILE_FILTER = '.*\.git|\.idea|tutorials.*|\.github|_MACOSX|doc';
    end
end
