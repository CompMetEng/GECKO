function [model, rxnIdx] = assignKcatValues(model,kcatList,varargin)
% assignKcatValues  Select one kcat value per reaction and write to model.ec.
%
% Low-level: collectKcats and assignKcats run this function; call it
% directly only to change kcats by hand.
%
% From a kcatList with predicted or suggested kcat values, where each
% reaction may have multiple entries, one kcat value is selected and written
% to model.ec.kcat. Zero and NaN values are discarded from the start. By default,
% the maximum value is chosen, but alternatives are available. The kcatList
% structure is an output of e.g. kcatsFromBrenda, kcatsFromDLKcat or
% kcatsFromOKP.
%
% Parameters
% ----------
% model : struct
%     an ecModel (with ecModel.ec structure).
% kcatList : struct
%     structure array with separate entries for each kcat value, with the
%     following fields:
%
%     - source : e.g. 'DLKcat' or 'gotenzymes'.
%     - rxns : reaction identifiers, matching model.ec.rxns.
%     - genes : gene identifiers, matching model.ec.genes.
%     - substrates : substrate names, matching model.metNames.
%     - kcats : predicted kcat value in /sec.
%     - kcatSource : optional, the source of each entry; entries with a zero
%       or NaN kcat are discarded together with their source.
%
% Name-Value Arguments
% --------------------
% criteria : char
%     which kcat value should be selected if multiple values are provided.
%     Options: 'max', 'min', 'median', 'mean' (default 'max'). The written
%     model.ec.source is taken from the matching entry for 'max'/'min'; for
%     'median'/'mean', where the selected value need not equal any single
%     input, it is taken from the first entry instead (arbitrary but
%     deterministic, since an aggregate has no single "winning" source).
%     The source is written in lower case snake_case, with the wildcard
%     level and origin of the entry in brackets when it has them
%     (kcatList.wildcardLvl and kcatList.origin), for example
%     'brenda (wc=0, origin=1)' (see formatKcatSource). Functions that compare
%     model.ec.source with a source name use its origin (see parseKcatSource
%     and resolveTunableContext).
% overwrite : char
%     whether existing kcat values should be overwritten. Options: 'true',
%     'false', 'ifHigher'. The last option will overwrite only if the new
%     kcat value is higher (default 'true'). A kcat of 0 or NaN in model.ec.kcat
%     counts as not assigned: 'false' and 'ifHigher' write over it.
%
% Returns
% -------
% model : struct
%     ecModel with updated model.ec.kcat and model.ec.source.
% rxnIdx : double
%     list of reaction indices (matching model.ec.rxns), to indicate which
%     kcat values have been changed.
%
% Examples
% --------
%     % optional arguments may be given positionally or as name-value pairs:
%     [model, rxnIdx] = assignKcatValues(model, kcatList);
%     [model, rxnIdx] = assignKcatValues(model, kcatList, 'criteria', 'mean');
%
% See also
% --------
% kcatsFromDLKcat, mergeKcats, assignKcats, applyKcatConstraints

p = parseRAVENargs(varargin, { ...
    'criteria',  []; ...
    'overwrite', []});
criteria  = p.criteria;
overwrite = p.overwrite;

if isempty(overwrite)
    overwrite = 'true';
elseif islogical(overwrite)
    if overwrite
        overwrite = 'true';
    else
        overwrite = 'false';
    end
end
if isempty(criteria)
    criteria = 'max';
end

% Remove zero and NaN kcat values. Only adjusting fields that are used later.
removeZero                      = kcatList.kcats == 0 | isnan(kcatList.kcats);
nEntries                        = numel(removeZero);
wildcardLvl = nan(nEntries, 1);
origin      = nan(nEntries, 1);
if isfield(kcatList,'wildcardLvl') && numel(kcatList.wildcardLvl) == nEntries
    wildcardLvl = double(kcatList.wildcardLvl(:));
end
if isfield(kcatList,'origin') && numel(kcatList.origin) == nEntries
    origin = double(kcatList.origin(:));
end
wildcardLvl(removeZero)         = [];
origin(removeZero)              = [];
kcatList.kcats(removeZero)      = [];
kcatList.rxns(removeZero)       = [];
if isfield(kcatList,'kcatSource')
    kcatList.kcatSource(removeZero) = [];
end

% Map to model.ec.rxns
[sanityCheck,idxInModel] = ismember(kcatList.rxns,model.ec.rxns);
if ~all(sanityCheck)
    error('Not all reactions in kcatList are found in model.ec.rxns')
end
% Make vector with single kcat value per reaction
idxInModelUnique = unique(idxInModel);
selectedKcats    = zeros(numel(idxInModelUnique),1);
selectedSource   = cell(numel(selectedKcats),1);
if ~isfield(kcatList,'kcatSource')
    kcatList.kcatSource = cell(numel(kcatList.kcats),1);
    kcatList.kcatSource(:) = {kcatList.source};
end
for i=1:numel(idxInModelUnique)
    ind = idxInModelUnique(i);
    idxMatch = find(idxInModel == ind);
    % Choose the maximum number
    switch criteria
        case 'max'
            [selectedKcats(i),j] = max(kcatList.kcats(idxMatch));
        case 'min'
            [selectedKcats(i),j] = min(kcatList.kcats(idxMatch));
        case 'median'
            selectedKcats(i) = median(kcatList.kcats(idxMatch));
            j = 1;
        case 'mean'
            selectedKcats(i) = mean(kcatList.kcats(idxMatch));
            j = 1;
        otherwise
            error('Invalid criteria specified')
    end
    selectedSource{i}    = matchSource(kcatList.kcatSource{idxMatch(j)}, ...
        wildcardLvl(idxMatch(j)), origin(idxMatch(j)));
end

% Populate model.ec.kcat
switch overwrite
    case 'true'
        model.ec.kcat(idxInModelUnique) = selectedKcats;
        model.ec.source(idxInModelUnique) = selectedSource;
    case 'false'
        emptyKcats = find(model.ec.kcat == 0 | isnan(model.ec.kcat));
        [idxInModelUnique,whickKcats] = intersect(idxInModelUnique,emptyKcats,'stable');
        model.ec.kcat(idxInModelUnique) = selectedKcats(whickKcats);
        model.ec.source(idxInModelUnique) = selectedSource(whickKcats);
        
    case 'ifHigher'
        higherKcats = model.ec.kcat(idxInModelUnique) < selectedKcats | isnan(model.ec.kcat(idxInModelUnique));
        selectedKcats(~higherKcats) = [];
        selectedSource(~higherKcats) = [];
        idxInModelUnique(~higherKcats) = [];
        model.ec.kcat(idxInModelUnique) = selectedKcats;
        model.ec.source(idxInModelUnique) = selectedSource;
    otherwise
        error('Invalid overwrite flag specified')
end
rxnIdx = idxInModelUnique;
end

function text = matchSource(source, wildcardLvl, origin)
% The provenance text of model.ec.source: the source label followed by the
% wildcard level and origin of a fuzzy BRENDA match, as formatKcatSource
% writes them.
detail = struct();
if ~isnan(wildcardLvl)
    detail.wc = fix(wildcardLvl) + 0;
    if ~isnan(origin)
        detail.origin = fix(origin) + 0;
    end
end
text = formatKcatSource(char(source), detail);
end
