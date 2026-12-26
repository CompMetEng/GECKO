function report = updateKcatSources(model, varargin)
% updateKcatSources  Gather the kcat sources that the configuration needs.
%
% Lists the kcat source files that [kcat_assignment] in model_adapter.toml
% uses (see collectKcats), and gathers those that are missing or outdated
% with kcatsFromBrenda, kcatsFromECTree, kcatsFromDLKcat and kcatsFromOKP:
%
% - a file is outdated when its header records other settings than
%   [kcat_sources.<name>] asks for (presets set these for brenda and
%   ec_tree), other EC numbers, enzymes, sequences or SMILES than the model
%   has (as far as the header records the data the file was computed from;
%   a file without that record is not compared), when it was gathered for
%   some of the reactions only (ecRxns), or, for brenda, ec_tree and
%   homologs, when it was made from another BRENDA release than the BRENDA
%   files in use;
% - brenda and ec_tree are made again; dlkcat reads data/DLKcat.tsv if it
%   exists and otherwise predicts with the DLKcat method of
%   OpenKineticsPredictor (see kcatsFromDLKcat); okp_<method> and dlkcat
%   submit or fetch a job, and report it as pending while the job runs. The
%   file of a job that was submitted for other enzymes, sequences or SMILES
%   stays outdated, and the note gives the call that submits a new job; no
%   new job is submitted for a method that has one, as a key has a daily
%   quota. A dlkcat or okp_<method> file that was gathered for some of the
%   reactions only is reported as outdated with that call in the note and is
%   not gathered again, because gathering it reads the same prediction;
% - custom.tsv and other files it cannot gather are left as they are.
%
% Requirements are checked first: an OpenKineticsPredictor API key for
% OKP and for dlkcat without data/DLKcat.tsv. Calling it again is safe: files
% that are current are not gathered again.
%
% Per-source settings are read from model_adapter.toml, for instance:
%
%     [kcat_sources.brenda]
%     aggregation = "median"
%
%     [kcat_sources.okp]
%     method = "KinForm-H"
%
% The keys that a [kcat_sources.<name>] table can set are aggregation and
% force_wildcard_level for brenda, k for ec_tree, k, min_identity and
% coverage for homologs, and method for okp; the okp_<method> files
% have none (their method is the one whose file name they carry).
%
% Parameters
% ----------
% model : struct
%     an ecModel (with ecModel.ec structure).
%
% Name-Value Arguments
% --------------------
% dryRun : logical
%     only report what would be gathered (default false).
% modelAdapter : ModelAdapter
%     a loaded model adapter (default: the current default model adapter).
%
% Returns
% -------
% report : table
%     one row per source: source, status (current, gathered, pending,
%     outdated, missing, failed or skipped) and note.
%
% Examples
% --------
%     updateKcatSources(ecModel, 'dryRun', true)
%     updateKcatSources(ecModel);
%
% See also
% --------
% collectKcats, assignKcats, kcatsFromBrenda, kcatsFromDLKcat, kcatsFromOKP

checkOptions(varargin, {'dryRun','modelAdapter'}, 'updateKcatSources');
p = parseRAVENargs(varargin, {'dryRun', false; 'modelAdapter', []});
modelAdapter = p.modelAdapter;
if isempty(modelAdapter)
    modelAdapter = ModelAdapterManager.getDefault();
    if isempty(modelAdapter)
        error('Either send in a modelAdapter or set the default model adapter in the ModelAdapterManager.')
    end
end
params = modelAdapter.params;
config = kcatAssignmentConfig(params);
kcatDir = fullfile(params.path, 'data', 'kcats');

names = {};
for s = 1:numel(config.stages)
    for t = 1:numel(config.stages(s).files)
        token = config.stages(s).files{t};
        if startsWith(token, 'database_')
            token = 'brenda';
        end
        if ~any(strcmp(names, token))
            names{end+1} = token; %#ok<AGROW>
        end
    end
end

status = cell(numel(names), 1);
note = cell(numel(names), 1);
for k = 1:numel(names)
    name = names{k};
    file = fullfile(kcatDir, [name '.tsv']);
    wanted = struct();
    if isfield(config.sources, name)
        wanted = config.sources.(name);
    end
    [status{k}, note{k}, gatherable] = check(name, file, wanted);
    if any(strcmp(status{k}, {'missing','outdated'})) && gatherable && ~p.dryRun
        [status{k}, note{k}] = gather(model, name, wanted, modelAdapter);
    end
end
report = table(names(:), status, note, 'VariableNames', {'source','status','note'});
disp(report)

    function [st, nt, gatherable] = check(name, file, wanted)
        st = 'current'; nt = ''; gatherable = true;
        if strcmp(name, 'custom')
            st = 'skipped'; nt = 'curated by hand';
            return
        elseif ~any(strcmp(name, {'brenda','ec_tree','homologs','dlkcat'})) && ~startsWith(name, 'okp_')
            st = 'skipped'; nt = 'not a source GECKO gathers';
            return
        end
        if ~isfile(file)
            st = 'missing';
            return
        end
        meta = readHeaderLines(file);
        recorded = struct();
        if isfield(meta, 'parameters') && ~isempty(meta.parameters)
            recorded = jsondecode(meta.parameters);
        end
        f = fieldnames(wanted);
        for i = 1:numel(f)
            if ~isfield(recorded, f{i}) || ~isequal(normalizeValue(recorded.(f{i})), normalizeValue(wanted.(f{i})))
                st = 'outdated';
                nt = sprintf('%s differs from model_adapter.toml', f{i});
                return
            end
        end
        nt = subsetNote(model, recorded);
        if ~isempty(nt)
            st = 'outdated';
            if strcmp(name, 'dlkcat') || startsWith(name, 'okp_')
                % Gathering reads the prediction of the same job again.
                nt = subsetAdvice(name, nt);
                gatherable = false;
            end
            return
        end
        if isfield(meta, 'inputs') && ~isempty(meta.inputs)
            % What the file was computed from, as far as it records it
            recordedInputs = jsondecode(meta.inputs);
            changed = changedInput(model, recordedInputs);
            if ~isempty(changed)
                st = 'outdated';
                nt = sprintf('%s of the model differ from those of the file', changed);
                return
            end
        elseif startsWith(name, 'okp_')
            nt = 'no record of its inputs; a new job (''resubmit'', true) records them';
        elseif ~strcmp(name, 'dlkcat')
            nt = 'no record of its inputs; delete the file to gather it again';
        end
        if any(strcmp(name, {'brenda','ec_tree','homologs'}))
            release = brendaRelease(modelAdapter, name);
            if isfield(meta, 'data') && ~isempty(release) && ~strcmp(meta.data, release)
                st = 'outdated';
                nt = sprintf('made from %s; GECKO has %s', meta.data, release);
            end
        end
    end
end

function [st, nt] = gather(model, name, wanted, modelAdapter)
st = 'gathered'; nt = '';
try
    if strcmp(name, 'brenda')
        args = {};
        if isfield(wanted, 'aggregation'), args = [args, {'aggregation', wanted.aggregation}]; end
        if isfield(wanted, 'force_wildcard_level'), args = [args, {'forceWClvl', wanted.force_wildcard_level}]; end
        kcatsFromBrenda(model, args{:}, 'modelAdapter', modelAdapter);
    elseif strcmp(name, 'ec_tree')
        args = {};
        if isfield(wanted, 'k'), args = {'k', double(wanted.k)}; end
        kcatsFromECTree(model, args{:}, 'modelAdapter', modelAdapter);
    elseif strcmp(name, 'homologs')
        args = {};
        if isfield(wanted, 'k'), args = [args, {'k', double(wanted.k)}]; end
        if isfield(wanted, 'min_identity'), args = [args, {'minIdentity', double(wanted.min_identity)}]; end
        if isfield(wanted, 'coverage'), args = [args, {'coverage', double(wanted.coverage)}]; end
        kcatsFromHomologs(model, args{:}, 'modelAdapter', modelAdapter);
    elseif strcmp(name, 'dlkcat')
        if ~isfile(fullfile(modelAdapter.params.path, 'data', 'DLKcat.tsv'))
            resolveOkpApiKey('', modelAdapter.params.path); % errors without a key
        end
        [~, done] = kcatsFromDLKcat(model, 'modelAdapter', modelAdapter);
        if ~done
            st = 'pending'; nt = 'OKP job for DLKcat still running; call again later';
        else
            [st, nt] = gatheredOkp(model, name, 'DLKcat', modelAdapter);
        end
    else % okp_<method>
        method = okpMethod(name);
        resolveOkpApiKey('', modelAdapter.params.path); % errors without a key
        [~, done] = kcatsFromOKP(model, 'method', method, 'saveAs', name, 'modelAdapter', modelAdapter);
        if ~done
            st = 'pending'; nt = sprintf('OKP job for %s still running; call again later', method);
        else
            [st, nt] = gatheredOkp(model, name, method, modelAdapter);
        end
    end
catch err
    st = 'failed'; nt = err.message;
end
end

function [st, nt] = gatheredOkp(model, name, method, modelAdapter)
% Status of a file made from an OKP job: outdated when the model has changed
% since the job was submitted.
st = 'gathered'; nt = '';
meta = readHeaderLines(fullfile(modelAdapter.params.path, 'data', 'kcats', [name '.tsv']));
if isfield(meta, 'parameters') && ~isempty(meta.parameters)
    nt = subsetNote(model, jsondecode(meta.parameters));
end
if ~isempty(nt)
    st = 'outdated';
    nt = subsetAdvice(name, nt);
    return
end
if isfield(meta, 'inputs') && ~isempty(meta.inputs)
    changed = changedInput(model, jsondecode(meta.inputs));
    if ~isempty(changed)
        st = 'outdated';
        nt = sprintf(['%s of the model differ from those of the OKP job; submit a new job with ' ...
            'kcatsFromOKP(model, ''method'', ''%s'', ''saveAs'', ''%s'', ''resubmit'', true)'], ...
            changed, method, name);
    end
end
end

function deleteIfExists(file)
if isfile(file)
    delete(file)
end
end

function nt = subsetAdvice(name, nt)
% The subset note of a file of a job, with the call that gathers it for all
% reactions.
if strcmp(name, 'dlkcat')
    nt = sprintf(['%s; run DLKcat for all reactions and write data/DLKcat.tsv again, or ' ...
        'submit a new job with kcatsFromOKP(model, ''method'', ''DLKcat'', ''saveAs'', ''dlkcat'', ''resubmit'', true)'], nt);
else
    nt = sprintf(['%s; submit a new job with kcatsFromOKP(model, ''method'', ''%s'', ' ...
        '''saveAs'', ''%s'', ''resubmit'', true)'], nt, okpMethod(name), name);
end
end

function nt = subsetNote(model, parameters)
% Says so when a file was gathered for some of the reactions only.
nt = '';
if isfield(parameters, 'ec_rxns') && parameters.ec_rxns < numel(model.ec.rxns)
    nt = sprintf('gathered for %d of the %d reactions', parameters.ec_rxns, numel(model.ec.rxns));
end
end

function changed = changedInput(model, recorded)
% The first kind of recorded input that differs from the model, as the notes
% name it; empty when none does.
labels = struct('ec', 'EC numbers', 'enzymes', 'enzymes', 'sequences', 'sequences', 'smiles', 'SMILES');
keys = intersect(fieldnames(recorded), fieldnames(labels), 'stable');
current = kcatSourceInputs(model, keys);
changed = '';
for i = 1:numel(keys)
    if ~strcmp(recorded.(keys{i}), current.(keys{i}))
        changed = labels.(keys{i});
        return
    end
end
end

function method = okpMethod(name)
% The OKP method of okp_<method>: the known method whose file name is name,
% that is okp_ and the lower-case method name, with runs of characters
% other than letters and digits replaced by _.
known = {'CataPro','CatRange','DLKcat','EITLEM','KinForm-H','KinForm-L', ...
    'OmniESI','OmniESI-O2DENet','UniKP'};
tags = cellfun(@(m) ['okp_' lower(regexprep(regexprep(m, '[^A-Za-z0-9]+', '_'), '^_+|_+$', ''))], ...
    known, 'UniformOutput', false);
hit = strcmp(tags, name);
if ~any(hit)
    error('updateKcatSources:okpMethod', ['%s is not the file of a known OKP method; ' ...
        'the files are %s.'], name, strjoin(tags, ', '))
end
method = known{hit};
end

function v = normalizeValue(v)
if isstring(v)
    v = char(v);
end
if ischar(v)
    v = lower(v);
elseif islogical(v)
    v = double(v);
end
end

function release = brendaRelease(modelAdapter, name)
% The release line of the BRENDA file a source is made from.
release = '';
files = struct('brenda', 'kcat.tsv', 'ec_tree', 'measurements.tsv', 'homologs', 'measurements.tsv');
file = fullfile(modelAdapter.getBrendaDBFolder(), files.(name));
line = '';
if ~strcmp(name, 'brenda') && isfile([file '.xz'])
    % loadBrendaMeasurements reads the .xz file when both exist
    tempFile = [tempname() '.tsv'];
    cleanup = onCleanup(@() deleteIfExists(tempFile)); %#ok<NASGU>
    [status, output] = system(sprintf('xz -dc "%s.xz" > "%s"', file, tempFile));
    if status ~= 0
        warning('updateKcatSources:xz', ['Could not read the BRENDA release of %s.xz with the xz ' ...
            'command, so the release of the file is not compared: %s'], file, strtrim(output))
        return
    end
    file = tempFile;
end
fid = fopen(file, 'r');
if fid < 0
    return
end
line = fgetl(fid);
fclose(fid);
if ~ischar(line) % empty file
    line = '';
end
tok = regexp(line, '^#\s*(BRENDA release \S+)', 'tokens', 'once');
if ~isempty(tok)
    release = tok{1};
end
end

function meta = readHeaderLines(filename)
% Only the header lines at the top, so that a damaged table does not stop
% a gathered file from being written again.
meta = struct();
fid = fopen(filename, 'r', 'n', 'UTF-8');
if fid < 0
    return
end
cleanup = onCleanup(@() fclose(fid));
line = fgetl(fid);
if ischar(line)
    line = regexprep(line, ['^' char(65279)], '');
end
while ischar(line) && (isempty(strtrim(line)) || startsWith(unquoteField(line), '#'))
    [key, value] = parseHeaderLine(line);
    if ~isempty(key)
        meta.(key) = value;
    end
    line = fgetl(fid);
end
end

function [key, value] = parseHeaderLine(line)
key = ''; value = '';
tok = regexp(unquoteField(line), '^\s*#\s*([A-Za-z][A-Za-z0-9_]{0,62})\s*:\s?(.*)$', 'tokens', 'once');
if ~isempty(tok)
    key = lower(tok{1});
    value = strtrim(tok{2});
end
end

function t = unquoteField(t)
t = strtrim(t);
if numel(t) >= 2 && t(1) == '"' && t(end) == '"'
    t = strtrim(strrep(t(2:end-1), '""', '"'));
end
end

function checkOptions(args, names, functionName)
% Options are name-value pairs with known names, so a misspelled option is
% an error instead of being taken as a positional argument.
id = [functionName ':arguments'];
given = args(1:2:end);
if mod(numel(args), 2) ~= 0 || ~all(cellfun(@(x) ischar(x) || (isstring(x) && isscalar(x)), given))
    error(id, 'Options of %s are name-value pairs. Options: %s.', functionName, strjoin(names, ', '))
end
unknown = setdiff(cellfun(@char, given, 'UniformOutput', false), names);
if ~isempty(unknown)
    error(id, 'Unknown option of %s: %s. Options: %s.', functionName, strjoin(unknown, ', '), ...
        strjoin(names, ', '))
end
end
