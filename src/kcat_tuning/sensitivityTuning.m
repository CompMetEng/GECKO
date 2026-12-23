function [model, tunedKcats] = sensitivityTuning(model, varargin)
% sensitivityTuning  Relax the most limiting kcats to reach a growth rate.
%
% Iteratively increases the kcat of whichever enzyme currently limits growth
% the most, until the model reaches the desired growth rate, updating the
% tuned values in model.ec.kcat. The growth rate is maximized under the
% constraints of one condition: fluxes bound to zero (zeroFlux), fluxes
% limited to an upper bound (maxFlux), or a condition of the measured flux
% data (condition). A kcat is only increased, which can only make more flux
% possible, so the constraints must be ones that higher kcats can satisfy,
% such as no overflow metabolism. The loop also stops, with a warning, when an
% iteration raises growth by less than 1e-9. When two enzymes, or two
% reactions of an enzyme, tie (fluxes equal within a relative 1e-9), the one
% that is first in model.rxns is selected.
%
% This is the standard kcat tuning: it needs one growth rate, in one condition.
% cmaesKcatTuning is the advanced tuning, which fits kcats to maximum
% growth rates and exchange fluxes, measured in one or more conditions.
%
% Parameters
% ----------
% model : struct
%     an ecModel (with ecModel.ec structure).
%
% Name-Value Arguments
% --------------------
% desiredGrowthRate : double
%     kcats will be relaxed until this growth rate is reached (default: the
%     growth rate of the condition, if given and measured, otherwise the
%     experimental growth rate gr_exp from the model adapter).
% zeroFlux : cell
%     identifiers of reactions whose flux is bound to zero in both
%     directions while tuning, e.g. {'r_1761'} for no ethanol production. A
%     reaction that the ecModel has split into _REV or _EXP_ reactions is bound
%     in all of them. One reaction may be given as char or string. [] applies
%     no zero-flux bounds, also with condition. To use the reactions of
%     zeroFlux.tsv, pass experimentData.zeroFlux (default []).
% maxFlux : struct
%     upper bounds of fluxes while tuning, with the fields rxns (cell) and ub
%     (vector of the same length, in mmol/gDW/h). The flux of a reaction in the
%     model is at most its ub. A reaction that the ecModel has split into _REV
%     or _EXP_ reactions cannot be given an upper bound (default []).
% condition : double
%     index of a condition in experimentData.fluxData. The model is
%     constrained as in the simulation of cmaesKcatTuning: the uptake of the
%     carbon source is limited to its measured flux, the model is made anaerobic
%     if the measured oxygen flux is 0, the protein content is set if Ptot is
%     measured, and each other measured exchange flux of 0 or more (below
%     1000) is an upper bound, increased by boundTolerance (default []). The
%     oxygen flux is the column of fluxData.tsv whose metabolite is named
%     oxygen, as simulateConditions reads it; a column named otherwise (O2) is
%     one more measured exchange flux. A condition with an oxygen flux of 0
%     gives a warning when the model adapter has no make_model_anaerobic
%     function: the condition is then simulated with oxygen.
% experimentData : struct
%     the measured conditions, as returned by loadEvotuneData (default:
%     loaded from the data folder of the model adapter when condition is
%     given).
% boundTolerance : double
%     fraction by which the measured fluxes that are upper bounds of a
%     condition are increased, e.g. 0.1 for 10% (default 0).
% modelAdapter : ModelAdapter
%     a loaded model adapter (default: the current default model adapter).
% foldChange : double
%     kcat values will be increased by this fold-change (default 10).
% protToIgnore : cell
%     vector of protein ids to be ignored in tuned kcats, e.g. {'P38122',
%     'Q99271'}. One protein may be given as char or string. A protein that
%     no reaction of the model uses raises the error
%     sensitivityTuning:protToIgnore (default {}).
% verbose : logical
%     whether progress should be reported (default true).
% evidence : logical
%     add tunedKcats.evidence, the kcats that every source file of the
%     project gives for the tuned reactions next to the tuned kcat (see
%     kcatEvidence; default false).
% flag : logical
%     compare each tuned kcat with the kcats of all sources and the BRENDA
%     measurements of its EC number, and report the tuned kcats that lie far
%     above them (see flagTunedKcats; default true). The sources are all files in
%     data/kcats. A missing measurement table leaves the sources as the only
%     reference.
% flagFold : double
%     a tuned kcat is flagged when it is more than this many times the highest
%     known kcat of the reaction (default 10). One tuning step by the default
%     foldChange from the highest known kcat is not flagged.
%
% Returns
% -------
% model : struct
%     ecModel with updated model.ec.kcat.
% tunedKcats : struct
%     structure with information on tuned kcat values. For a light ecModel, a
%     tuned reaction is listed with the isozyme row whose kcat was increased: the
%     row with the lowest MW/kcat, which sets the enzyme cost of the reaction.
%     The other isozyme rows keep their kcat.
%
% The model that is returned has the constraints of the tuning removed:
% only model.ec.kcat and its constraints differ from the input model. Without
% constraints, the growth reaction is also the objective of the model.
%
% Notes
% -----
% The tunedKcats structure has the following fields:
%
% - rxns : identifiers of reactions with tuned kcat values.
% - rxnNames : names of the reactions in tunedKcats.rxns.
% - enzymes : enzymes that catalyze the reactions in tunedKcats.rxns, whose
%   kcat value has been tuned.
% - oldKcat : kcat values in the input model.
% - newKcat : kcat values in the output model, after tuning.
% - source : source label of each kcat, taken from the input model before
%   tuning.
% - evidence : only with the option evidence; the summary table of
%   kcatEvidence for the tuned reactions.
% - constraints : with zeroFlux, maxFlux or condition, the bounds that were
%   set while tuning, as a structure with the fields rxns, lb and ub.
% - growth : with these options, the growth rate that the constrained model
%   reaches with the tuned kcats.
% - reached : with these options, whether growth reaches the desired growth
%   rate.
% - flags : with the option flag, the table of flagTunedKcats: the tuned
%   kcat, the highest kcat of any source and of the BRENDA measurements of
%   the EC number, and whether the tuned kcat is flagged.
%
% model.ec.source of a tuned kcat keeps its origin and detail and gains the
% tuning status, e.g. 'brenda (wc=0, origin=1) | tuned=sensitivity
% (prior=0.05)', where prior is the kcat before the first tuning (see
% formatKcatSource). An origin that is missing is written as 'unknown'.
%
% Examples
% --------
%     % optional arguments may be given positionally or as name-value pairs:
%     [model, tunedKcats] = sensitivityTuning(model);
%     [model, tunedKcats] = sensitivityTuning(model, 'foldChange', 10);
%     [model, tunedKcats] = sensitivityTuning(model, desiredGrowthRate, modelAdapter, foldChange, protToIgnore, verbose);

warnOnGlpk('sensitivityTuning');
p = parseRAVENargs(varargin, { ...
    'desiredGrowthRate', []; ...
    'modelAdapter',      []; ...
    'foldChange',        10; ...
    'protToIgnore',      {}; ...
    'verbose',           true; ...
    'evidence',          false; ...
    'flag',              true; ...
    'flagFold',          10; ...
    'zeroFlux',          []; ...
    'maxFlux',           []; ...
    'condition',         []; ...
    'experimentData',    []; ...
    'boundTolerance',    0});
desiredGrowthRate = p.desiredGrowthRate;
modelAdapter      = p.modelAdapter;
foldChange        = p.foldChange;
protToIgnore      = idList(p.protToIgnore, 'protToIgnore');
verbose           = p.verbose;

if isempty(modelAdapter)
    modelAdapter = ModelAdapterManager.getDefault();
    if isempty(modelAdapter)
        error('Either send in a modelAdapter or set the default model adapter in the ModelAdapterManager.')
    end
end
params = modelAdapter.params;

% Without a condition, the target can only come from the adapter: stop before
% the model is changed
if isempty(desiredGrowthRate) && isempty(p.condition)
    desiredGrowthRate = adapterGrowthRate(params);
end

kcatList = [];
m = model;
[m, constraints, conditionGrowth] = constrainModel(m, p, modelAdapter);
constrained = ~isempty(constraints.rxns);
if isempty(desiredGrowthRate)
    desiredGrowthRate = conditionGrowth;
end
if isempty(desiredGrowthRate) || isnan(desiredGrowthRate)
    desiredGrowthRate = adapterGrowthRate(params);
end
m.c = double(strcmp(m.rxns, params.bioRxn));% Make sure that growth is maximized
if constrained && verbose
    disp(['Tuning with ' num2str(numel(constraints.rxns)) ' constrained reaction(s) to a growth rate of ' num2str(desiredGrowthRate)])
end

[res,hs] = solveLP(m);
if isempty(res.x)
    if constrained
        error('sensitivityTuning:infeasibleConstraints', ['FBA of the model with the constraints of zeroFlux, maxFlux or condition gives no valid result. ' ...
            'Raising kcats cannot make these constraints feasible; check the constraints and the uptake reactions.'])
    end
    error('FBA of input model gives no valid result. Reduce protein pool constraint with setProtPoolSize and/or check if exchange constraints are correctly defined.')
end
% The loop stops when growth rises by less than growthStallTol over the
% previous iteration (the first iteration has nothing to compare with).
lastGrowth = NaN;
growthStallTol = 1e-9;
tieTol = 1e-9;
tunedRow = zeros(numel(m.rxns),1); % light model: the isozyme row of ec.rxns that was increased
if ~m.ec.geckoLight
    %for the full model, we first find the draw reaction with the most flux
    drawRxns = startsWith(m.rxns, 'usage_prot_');
    idxToIgnore = zeros(numel(protToIgnore), 1);
    for i = 1:numel(protToIgnore)
        hit = find(strcmpi(model.rxns, ['usage_prot_' protToIgnore{i}]));
        if isempty(hit)
            error('sensitivityTuning:protToIgnore', ...
                'protToIgnore: no usage reaction for protein %s.', protToIgnore{i})
        end
        idxToIgnore(i) = hit(1);
    end
    iteration = 1;
    while true
        [res,hs] = solveLP(m,0,[],hs); %skip parsimonius, only takes time
        if isempty(res.f)
            printOrange('WARNING: The model has no feasible solution with the increased kcats, tuning stops.\n');
            break;
        end
        if ~isnan(lastGrowth) && res.f <= lastGrowth + growthStallTol
            printOrange('WARNING: No growth increase from increased kcats - check if the constraints on the uptake reactions are too tight.\n');
            break;
        end
        lastGrowth = res.f;
        if verbose; disp(['Iteration ' num2str(iteration) ': Growth: ' num2str(lastGrowth)]); end
        if (lastGrowth >= desiredGrowthRate)
            break;
        end
        %If you get an error here, it is likely due to numerical issues in the solver
        %The trick where we don't allow low kcats is to fix that, but maybe
        %it is not enough.
        iteration            = iteration + 1;
        %find the highest draw_prot rxn flux
        drawFluxes           = zeros(length(drawRxns),1);
        drawFluxes(drawRxns) = res.x(drawRxns);
        % Remove from the list user defined proteins
        drawFluxes(idxToIgnore) = 0;
        if ~any(drawFluxes > 0)
            printOrange('WARNING: No protein usage reaction carries flux, tuning cannot continue.\n');
            break;
        end
        % Equal fluxes (within tieTol) are a tie, which goes to the first reaction of the model.
        best                 = max(drawFluxes); % since bounds 0 to 1000
        sel                  = find(drawFluxes >= best - tieTol * max(1, abs(best)), 1);
        %Now get the metabolite
        metSel               = m.S(:,sel) > 0; % positive coeff (forward usage)
        %now find the reaction with the largest consumption of this protein
        protFluxes           = m.S(metSel,:).' .* res.x; %negative
        best                 = min(protFluxes);
        rxnSel               = find(protFluxes <= best + tieTol * max(1, abs(best)), 1);
        kcatList             = [kcatList, rxnSel];
        rxn                  = m.rxns(rxnSel);
        targetSubRxn         = strcmp(m.ec.rxns, rxn);
        m                    = markTuned(m,targetSubRxn);
        m.ec.kcat(targetSubRxn)     = m.ec.kcat(targetSubRxn) .* foldChange;
        m                    = applyKcatConstraints(m,targetSubRxn);
    end

else
    origRxns = extractAfter(m.ec.rxns,4);
    %find the reactions involved in proteins to be ignored
    idxToIgnore = cell(numel(protToIgnore), 1);
    for i = 1:numel(protToIgnore)
        col = strcmpi(m.ec.enzymes, protToIgnore{i});
        idxToIgnore{i} = find(any(m.ec.rxnEnzMat(:, col), 2));
        if isempty(idxToIgnore{i})
            error('sensitivityTuning:protToIgnore', ...
                'protToIgnore: no reaction of protein %s.', protToIgnore{i})
        end
    end
    %create an unique vector
    idxToIgnore = unique(cat(1, idxToIgnore{:}));
    %get the correct idx in model.rxns
    idxToIgnore = cellfun(@(x) find(strcmpi(m.rxns, x)), origRxns(idxToIgnore));
    iteration = 1;
    while true
        res = solveLP(m,0); %skip parsimonius, only takes time
        if isempty(res.f)
            printOrange('WARNING: The model has no feasible solution with the increased kcats, tuning stops.\n');
            break;
        end
        if ~isnan(lastGrowth) && res.f <= lastGrowth + growthStallTol
            printOrange('WARNING: No growth increase from increased kcats - check if the constraints on the uptake reactions are too tight.\n');
            break;
        end
        lastGrowth = res.f;
        if verbose; disp(['Iteration ' num2str(iteration) ': Growth: ' num2str(lastGrowth)]); end
        if (lastGrowth >= desiredGrowthRate)
            break;
        end
        %If you get an error here, it is likely due to numerical issues in the solver
        %The trick where we don't allow low kcats is to fix that, but maybe
        %it is not enough.
        iteration       = iteration + 1;
        %find the highest protein usage flux
        protPoolStoich  = m.S(strcmp(m.mets, 'prot_pool'),:).';
        protPoolStoich(idxToIgnore) = 0;
        if ~any(res.x .* protPoolStoich < 0)
            printOrange('WARNING: No reaction draws on the protein pool, tuning cannot continue.\n');
            break;
        end
        usage           = res.x .* protPoolStoich;
        best            = min(usage); %max consumption
        sel             = find(usage <= best + tieTol * max(1, abs(best)), 1);
        kcatList        = [kcatList, sel];
        rxn             = m.rxns(sel.');
        % Only the isozyme row that sets the cost of the reaction, the one with the
        % lowest MW/kcat as in applyKcatConstraints, is increased. An enzyme
        % without molecular weight counts as 0
        rows            = find(strcmp(origRxns, rxn));
        enzMW           = m.ec.mw;
        enzMW(isnan(enzMW)) = 0;
        enzMass         = full(m.ec.rxnEnzMat(rows,:) * enzMW);
        cost            = enzMass ./ m.ec.kcat(rows);
        cost(~(m.ec.kcat(rows) > 0 & enzMass > 0)) = Inf;
        [~,cheapest]    = min(cost);
        tunedRow(sel)   = rows(cheapest);
        targetSubRxns   = false(numel(m.ec.rxns),1);
        targetSubRxns(rows(cheapest)) = true;
        m               = markTuned(m,targetSubRxns);
        m.ec.kcat(targetSubRxns) = m.ec.kcat(targetSubRxns) .* foldChange;
        m               = applyKcatConstraints(m,rxn);
    end
end

kcatList        = unique(kcatList);
tunedKcats.rxns = m.rxns(kcatList);
tunedKcats.rxnNames = m.rxnNames(kcatList);
if ~model.ec.geckoLight
    [~, rxnIdx]     = ismember(tunedKcats.rxns,m.ec.rxns);
else
    rxnIdx          = tunedRow(kcatList);
end
tunedKcats.enzymes  = cell(numel(kcatList),1);
for i=1:numel(rxnIdx)
    [~, metIdx]     = find(m.ec.rxnEnzMat(rxnIdx(i),:));
    tunedKcats.enzymes{i}   = strjoin(m.ec.enzymes(metIdx),';');
end
tunedKcats.oldKcat  = model.ec.kcat(rxnIdx);
tunedKcats.newKcat  = m.ec.kcat(rxnIdx);
tunedKcats.source   = model.ec.source(rxnIdx);

if constrained
    tunedKcats.constraints = constraints;
    tunedKcats.growth      = lastGrowth;
    tunedKcats.reached     = lastGrowth >= desiredGrowthRate;
    if ~tunedKcats.reached
        printOrange(sprintf('WARNING: With the constraints, the model reaches a growth rate of %g and not %g.\n', lastGrowth, desiredGrowthRate));
    end
    changed = m.ec.kcat ~= model.ec.kcat & ~(isnan(m.ec.kcat) & isnan(model.ec.kcat));
    model.ec.kcat   = m.ec.kcat;
    model.ec.source = m.ec.source;
    if any(changed)
        model = applyKcatConstraints(model, model.ec.rxns(changed));
    end
else
    model = m;
end
if p.evidence
    try
        [~, tunedKcats.evidence] = kcatEvidence(model, 'tunedKcats', tunedKcats, 'modelAdapter', modelAdapter);
    catch err
        printOrange(sprintf('The evidence of the tuned kcats could not be read: %s\n', err.message));
    end
end
if p.flag
    try
        tunedKcats.flags = flagTunedKcats(model, tunedKcats, 'foldAbove', p.flagFold, 'modelAdapter', modelAdapter);
        reportFlags(tunedKcats.flags, p.flagFold);
    catch err
        printOrange(['The tuned kcats were not compared with the known kcats: ' escapeFormat(err.message) '\n']);
    end
end
end

function growthRate = adapterGrowthRate(params)
if ~isfield(params, 'gR_exp') || isempty(params.gR_exp)
    error('GECKO:grExpNotSet', 'gr_exp is not set in model_adapter.toml')
end
growthRate = params.gR_exp;
end

function [m, constraints, growth] = constrainModel(m, p, modelAdapter)
% Apply the condition, the zero fluxes and the upper bounds of the tuning to
% the model. constraints holds the reactions whose bounds differ from those of
% the input model, growth the measured growth rate of the condition ([] if
% there is no condition or it has none).
original = m;
growth = [];
zeroFlux = idList(p.zeroFlux, 'zeroFlux');
carbonRxn = '';
if ~isempty(p.condition)
    experimentData = p.experimentData;
    if isempty(experimentData)
        experimentData = loadEvotuneData('modelAdapter', modelAdapter);
    end
    [m, carbonRxn, growth] = applyCondition(m, experimentData.fluxData, p.condition, modelAdapter, p.boundTolerance);
end
if ~isempty(zeroFlux)
    idx = findReactions(m, zeroFlux, 'sensitivityTuning:missingReaction');
    m.lb(idx) = 0;
    m.ub(idx) = 0;
end
if ~isempty(p.maxFlux)
    maxFlux = p.maxFlux;
    if ~isstruct(maxFlux) || ~all(isfield(maxFlux, {'rxns', 'ub'})) || numel(maxFlux.rxns) ~= numel(maxFlux.ub)
        error('sensitivityTuning:maxFlux', 'maxFlux must be a structure with the fields rxns (cell) and ub (vector of the same length).')
    end
    [found, idx] = ismember(maxFlux.rxns(:), m.rxns);
    if ~all(found)
        split = findReactions(m, maxFlux.rxns(~found), 'sensitivityTuning:missingReaction');
        error('sensitivityTuning:maxFluxSplitReaction', ...
            'The reactions %s are split into several reactions in the model, so the flux cannot be limited with maxFlux (%d reactions found).', ...
            strjoin(maxFlux.rxns(~found), ', '), numel(split))
    end
    ub = maxFlux.ub(:);
    m.ub(idx) = min(m.ub(idx), ub);
    if any(m.lb(idx) > m.ub(idx))
        error('sensitivityTuning:maxFlux', 'An upper bound of maxFlux is below the lower bound of the reaction.')
    end
end
changed = find(m.lb ~= original.lb | m.ub ~= original.ub);
constraints.rxns = m.rxns(changed);
constraints.lb   = m.lb(changed);
constraints.ub   = m.ub(changed);
end

function [m, carbonRxn, growth] = applyCondition(m, fluxData, idx, modelAdapter, boundTolerance)
% Apply condition idx of the flux data as simulateConditions does, and limit
% the other measured exchange fluxes of 0 or more (below 1000) from above.
if isempty(fluxData)
    error('sensitivityTuning:noData', 'The condition needs experimentData.fluxData (data/fluxData.tsv).')
end
n = numel(fluxData.conds);
if ~(isnumeric(idx) && isscalar(idx) && idx == round(idx) && idx >= 1 && idx <= n)
    error('sensitivityTuning:condition', 'condition must be the index (1 to %d) of a condition of experimentData.fluxData.', n)
end
active = true(n, 1);
if isfield(fluxData, 'weight') && ~isempty(fluxData.weight)
    active = fluxData.weight(:) ~= 0;
end
if ~active(idx)
    error('sensitivityTuning:condition', 'Condition %d of experimentData.fluxData has weight 0.', idx)
end
[found, col] = ismember(fluxData.conds(:), fluxData.exchMets);
if ~found(idx)
    error('sensitivityTuning:condition', 'The carbon source "%s" of condition %d matches no exchange metabolite of the flux data.', fluxData.conds{idx}, idx)
end
carbonCol = col(idx);
carbonRxn = fluxData.exchRxnIDs{carbonCol};
measured = fluxData.exchFluxes(idx, :);
if isnan(measured(carbonCol))
    error('sensitivityTuning:condition', 'Condition %d has no measured flux of its carbon source %s.', idx, carbonRxn)
end
sources = unique(fluxData.exchRxnIDs(col(active & found)));
m.lb(findReactions(m, sources, 'sensitivityTuning:missingReaction')) = 0;
carbonIdx = findReactions(m, {carbonRxn}, 'sensitivityTuning:missingReaction');
m.lb(carbonIdx) = measured(carbonCol);
o2Col = find(strcmp(fluxData.exchMets, 'oxygen'), 1);
if ~isempty(o2Col) && measured(o2Col) == 0
    if isa(modelAdapter, 'TomlAdapter') && ~(isfield(modelAdapter.params, 'matlab') && ...
            isfield(modelAdapter.params.matlab, 'makeModelAnaerobic') && ~isempty(modelAdapter.params.matlab.makeModelAnaerobic))
        warning('sensitivityTuning:noAnaerobicHook', ['The oxygen flux of condition %d (%s) is 0, but make_model_anaerobic is not set ' ...
            'in [matlab] of the model adapter: the condition is simulated with oxygen.'], idx, fluxData.conds{idx})
    elseif ~definesOwnMethod(modelAdapter, 'makeModelAnaerobic')
        warning('sensitivityTuning:noAnaerobicHook', ['The oxygen flux of condition %d (%s) is 0, but the model adapter class does not ' ...
            'define makeModelAnaerobic: the condition is simulated with oxygen.'], idx, fluxData.conds{idx})
    end
    m = modelAdapter.makeModelAnaerobic(m);
end
if ~(isnan(fluxData.Ptot(idx)) || fluxData.Ptot(idx) == 0)
    m = modelAdapter.changeProteinBiomass(m, fluxData.Ptot(idx));
end
limited = find(~isnan(measured) & measured >= 0 & measured < 1000 & (1:numel(measured)) ~= carbonCol);
for j = limited
    rxnIdx = find(strcmp(m.rxns, fluxData.exchRxnIDs{j}));
    if isempty(rxnIdx)
        error('sensitivityTuning:missingReaction', 'The reaction %s is not in the model.', fluxData.exchRxnIDs{j})
    end
    m.ub(rxnIdx) = min(m.ub(rxnIdx), measured(j) * (1 + boundTolerance));
end
growth = fluxData.grRate(idx);
end

function ids = idList(value, optionName)
% The identifiers of an option that takes a cell array of identifiers: one
% identifier may be given as char or string, and an empty value means none.
if isempty(value)
    ids = {};
    return
end
if ischar(value)
    ids = cellstr(value);
    return
end
if isstring(value)
    ids = cellstr(value(:));
    return
end
if iscellstr(value) %#ok<ISCLSTR>
    ids = value(:);
    return
end
error('sensitivityTuning:idList', ...
    '%s must be a cell array of identifiers, or one identifier as char or string.', optionName)
end

function idx = findReactions(m, ids, errorId)
% Indices of the reactions with the given identifiers and of the reactions
% that the ecModel made from them (_REV, _EXP_<n>).
ids = ids(:);
idx = [];
for i = 1:numel(ids)
    hit = find(~cellfun(@isempty, regexp(m.rxns, ['^' regexptranslate('escape', ids{i}) '(_REV)?(_EXP_\d+)?$'], 'once')));
    if isempty(hit)
        error(errorId, 'The reaction %s is not in the model.', ids{i})
    end
    idx = [idx; hit(:)]; %#ok<AGROW>
end
idx = unique(idx);
end

function reportFlags(flags, foldAbove)
% Print the tuned kcats that are far above every known kcat.
flagged = flags(flags.flagged, :);
if isempty(flagged)
    return
end
printOrange(sprintf(['%d of %d tuned kcats are more than %g times the highest kcat of any source or of the ' ...
    'BRENDA measurements of their EC number, and need a closer look:\n'], height(flagged), height(flags), foldAbove));
for i = 1:min(height(flagged), 10)
    printOrange(['  ' escapeFormat(flagged.ecRxn{i}) sprintf(': tuned %.3g, highest known %.3g (%.3g-fold)\n', ...
        flagged.kcat(i), flagged.reference(i), flagged.fold(i))]);
end
if height(flagged) > 10
    printOrange(sprintf('  and %d more; see tunedKcats.flags.\n', height(flagged) - 10));
end
end

function m = markTuned(m,rows)
% Add the tuning method sensitivity to the source of the ec rows, with the
% kcat before the first tuning as prior. Called before the kcat changes.
for i = find(rows(:))'
    info = parseKcatSource(m.ec.source{i});
    origin = info.origin;
    if isempty(origin)
        origin = 'unknown';
    end
    tuned = info.tuned;
    if ~any(strcmp(tuned,'sensitivity'))
        tuned{end+1} = 'sensitivity';
    end
    prior = info.prior;
    if isnan(prior)
        prior = m.ec.kcat(i);
    end
    m.ec.source{i} = formatKcatSource(origin,info.detail,tuned,prior);
end
end

function text = escapeFormat(text)
% Escape a text for printOrange, which formats its input.
text = strrep(strrep(text, '\', '\\'), '%', '%%');
end

function yes = definesOwnMethod(modelAdapter, name)
% Whether the class of the adapter has its own version of a method of ModelAdapter.
info = metaclass(modelAdapter);
method = info.MethodList(strcmp({info.MethodList.Name}, name));
yes = ~isempty(method) && ~strcmp(method(1).DefiningClass.Name, 'ModelAdapter');
end
