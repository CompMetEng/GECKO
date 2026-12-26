function config = kcatAssignmentConfig(params)
% kcatAssignmentConfig  The kcat assignment settings of a model adapter.
%
% Reads [kcat_assignment] and [kcat_sources.*] of model_adapter.toml (or
% params.kcat_assignment and params.kcat_sources of an adapter class), and
% expands a preset into its stages, as collectKcats and updateKcatSources
% use them. Without a preset or stages the preset is brenda_ec_tree. An
% empty preset, an unknown criteria (the names are lower case), a stage
% whose sources is not a list, and a select stage that lists brenda,
% sabio_rk or an unknown database_ tier (the tiers are database_exact,
% database_top and database_bottom) raise kcatAssignment:config. geckopy's
% kcat_assignment_config gives the same settings.
%
% Parameters
% ----------
% params : struct
%     the parameters of a model adapter (modelAdapter.params).
%
% Returns
% -------
% config : struct
%     - preset: the preset name, or '' when stages are given;
%     - isozymes, standard: logical;
%     - stages: struct array with action ('select' or 'combine'), sources
%       (cell, as given), files (the source files they read, with okp
%       replaced by the file of the OKP method), criteria, topOriginLimit,
%       bottomOriginLimit and wildcardLimit;
%     - okpMethod: the OKP method of the okp source group ([kcat_sources.okp]
%       method; default {'KinForm-H'});
%     - sources: per source name its options: those of the preset, with
%       the keys that a [kcat_sources.<name>] table sets taking their value
%       from that table.
%
% Examples
% --------
%     config = kcatAssignmentConfig(modelAdapter.params);
%     config.stages(1).sources   % the order of the sources
%
% See also
% --------
% collectKcats, assignKcats, updateKcatSources

a = struct();
if isfield(params, 'kcat_assignment') && isstruct(params.kcat_assignment)
    a = params.kcat_assignment;
end
config.preset = '';
config.isozymes = getOr(a, 'isozymes', true);
config.standard = getOr(a, 'standard', true);
config.sources = struct();
hasPreset = isfield(a, 'preset') && ~(isnumeric(a.preset) && isempty(a.preset));
if hasPreset && (~(ischar(a.preset) || isstring(a.preset)) || strlength(string(a.preset)) == 0)
    error('kcatAssignment:config', 'The preset of [kcat_assignment] must be the name of a preset.')
end
hasStages = isfield(a, 'stage') && ~isempty(a.stage);
if hasPreset && hasStages
    error('kcatAssignment:config', ['[kcat_assignment] gives both a preset and stages; ' ...
        'give one of the two.'])
end
if hasStages
    config.stages = arrayfun(@readStage, a.stage(:)');
else
    preset = 'brenda_ec_tree';
    if hasPreset
        preset = char(a.preset);
    end
    [config.stages, config.sources] = presetStages(preset);
    config.preset = preset;
end
if isfield(params, 'kcat_sources') && isstruct(params.kcat_sources)
    % A [kcat_sources.<name>] table overrides only the keys it sets
    names = fieldnames(params.kcat_sources);
    for k = 1:numel(names)
        given = params.kcat_sources.(names{k});
        if ~isfield(config.sources, names{k}) || ~isstruct(given)
            config.sources.(names{k}) = given;
            continue
        end
        keys = fieldnames(given);
        for j = 1:numel(keys)
            config.sources.(names{k}).(keys{j}) = given.(keys{j});
        end
    end
end
% The okp group: the OKP method of [kcat_sources.okp] method.
% The methods kcatsFromOKP accepts: those that predict from one enzyme and
% one substrate (CatPred and TurNup read whole reactions).
known = {'CataPro','CatRange','DLKcat','EITLEM','KinForm-H','KinForm-L', ...
    'OmniESI','OmniESI-O2DENet','UniKP'};
% The default: KinForm-H.
config.okpMethod = {'KinForm-H'};
if isfield(config.sources, 'okp') && isfield(config.sources.okp, 'method') && ~isempty(config.sources.okp.method)
    given = config.sources.okp.method;
    if ~(ischar(given) || (iscell(given) && all(cellfun(@ischar, given))))
        error('kcatAssignment:config', 'kcat_sources.okp.method must be a string or a non-empty list of strings');
    end
    config.okpMethod = cellstr(given);
    config.okpMethod = config.okpMethod(:)';
end
unknown = unique(config.okpMethod(~ismember(config.okpMethod, known)), 'stable');
if ~isempty(unknown)
    error('kcatAssignment:config', 'Unknown OKP method %s in [kcat_sources.okp] method; supported: %s', ...
        strjoin(unknown, ', '), strjoin(known, ', '))
end
% The file of the method: okp_ and the lower-case method name, with runs of
% characters other than letters and digits replaced by _.
okpFiles = cellfun(@(m) ['okp_' lower(regexprep(regexprep(m, '[^A-Za-z0-9]+', '_'), '^_+|_+$', ''))], ...
    config.okpMethod, 'UniformOutput', false);
for s = 1:numel(config.stages)
    files = {};
    for t = config.stages(s).sources
        if strcmp(t{1}, 'okp')
            files = [files, okpFiles]; %#ok<AGROW>
        else
            files{end+1} = t{1}; %#ok<AGROW>
        end
    end
    [~, first] = unique(files, 'stable');
    config.stages(s).files = files(sort(first));
end
end

function [stages, sources] = presetStages(preset)
% The presets of kcat assignment; geckopy defines the same.
stage = @(action, srcs, top) struct('action', action, 'sources', {srcs}, 'criteria', 'max', ...
    'topOriginLimit', top, 'bottomOriginLimit', 6, 'wildcardLimit', 3);
order = {'custom', 'database_top', 'dlkcat', 'database_bottom'};
own = {'custom', 'database_top'}; % with topOriginLimit 1: the organism's own BRENDA value
sources = struct();
switch preset
    case 'brenda_ec_tree'
        stages = [stage('select', [own, {'ec_tree'}], 1), stage('combine', {'okp'}, 4)];
        sources.brenda = struct('aggregation', 'median');
        sources.ec_tree = struct('k', 5);
    case 'ec_tree_homologs'
        stages = [stage('select', own, 1), stage('combine', {'ec_tree', 'homologs'}, 4), ...
            stage('combine', {'okp'}, 4)];
        sources.brenda = struct('aggregation', 'median');
        sources.ec_tree = struct('k', 5);
    case 'ec_tree_okp'
        stages = [stage('select', own, 1), stage('combine', {'ec_tree', 'homologs', 'okp'}, 4), ...
            stage('combine', {'okp'}, 4)];
        sources.brenda = struct('aggregation', 'median');
        sources.ec_tree = struct('k', 5);
    case 'okp'
        stages = [stage('select', {'custom'}, 4), stage('combine', {'okp'}, 4)];
    case 'gecko_median'
        stages = stage('select', order, 4);
        sources.brenda = struct('aggregation', 'median');
    case 'gecko_classic'
        stages = stage('select', order, 6);
        sources.brenda = struct('aggregation', 'max');
    otherwise
        error('kcatAssignment:config', 'Unknown kcat assignment preset "%s". Presets: %s.', ...
            preset, 'brenda_ec_tree, ec_tree_homologs, ec_tree_okp, okp, gecko_median, gecko_classic')
end
end

function stage = readStage(s)
stage.action = getOr(s, 'action', 'select');
if ~any(strcmp(stage.action, {'select', 'combine'}))
    error('kcatAssignment:config', ['Unknown stage action "%s"; this GECKO version knows ' ...
        '"select" and "combine".'], stage.action)
end
sources = getOr(s, 'sources', {});
if ~iscell(sources)
    error('kcatAssignment:config', 'The sources of a [[kcat_assignment.stage]] must be a list of source names.')
end
if isempty(sources)
    error('kcatAssignment:config', 'A [[kcat_assignment.stage]] needs sources.')
end
stage.sources = sources(:)';
if strcmp(stage.action, 'select')
    % The BRENDA rows are read through the tiers database_exact,
    % database_top and database_bottom; the labels brenda and sabio_rk
    % select no row.
    tiers = {'database_exact', 'database_top', 'database_bottom'};
    for t = stage.sources
        token = char(t{1});
        if any(strcmpi(token, {'brenda', 'sabio_rk'})) || (startsWith(token, 'database_') && ~any(strcmp(token, tiers)))
            error('kcatAssignment:config', ['"%s" is not a source of a [[kcat_assignment.stage]]. ' ...
                'The BRENDA kcats are read through %s.'], token, strjoin(tiers, ', '))
        end
    end
end
stage.criteria = getOr(s, 'criteria', 'max');
if ~((ischar(stage.criteria) || isstring(stage.criteria)) && ...
        any(strcmp(stage.criteria, {'max','min','median','mean'})))
    error('kcatAssignment:config', 'Unknown criteria of a [[kcat_assignment.stage]]; criteria: max, min, median, mean.')
end
stage.criteria = char(stage.criteria);
stage.topOriginLimit = getOr(s, 'top_origin_limit', 4);
stage.bottomOriginLimit = getOr(s, 'bottom_origin_limit', 6);
stage.wildcardLimit = getOr(s, 'wildcard_limit', 3);
end

function v = getOr(s, field, default)
v = default;
if isstruct(s) && isfield(s, field) && ~isempty(s.(field))
    v = s.(field);
end
end
