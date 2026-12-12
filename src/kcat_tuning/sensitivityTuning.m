function [model, tunedKcats] = sensitivityTuning(model, varargin)
% sensitivityTuning  Relax the most limiting kcats to reach a growth rate.
%
% Iteratively increases the kcat of whichever enzyme currently limits growth
% the most, until the model reaches the desired growth rate, updating the
% tuned values in model.ec.kcat. The loop also stops, with a warning, when an
% iteration raises growth by less than 1e-9. When two enzymes, or two
% reactions of an enzyme, tie (fluxes equal within a relative 1e-9), the one
% that is first in model.rxns is selected.
%
% This is the standard kcat tuning: it needs one maximum growth rate.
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
%     experimental growth rate gr_exp from the model adapter).
% modelAdapter : ModelAdapter
%     a loaded model adapter (default: the current default model adapter).
% foldChange : double
%     kcat values will be increased by this fold-change (default 10).
% protToIgnore : cell
%     vector of protein ids to be ignored in tuned kcats, e.g. {'P38122',
%     'Q99271'} (default []).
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
%     structure with information on tuned kcat values.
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

p = parseRAVENargs(varargin, { ...
    'desiredGrowthRate', []; ...
    'modelAdapter',      []; ...
    'foldChange',        10; ...
    'protToIgnore',      {}; ...
    'verbose',           true; ...
    'evidence',          false; ...
    'flag',              true; ...
    'flagFold',          10});
desiredGrowthRate = p.desiredGrowthRate;
modelAdapter      = p.modelAdapter;
foldChange        = p.foldChange;
protToIgnore      = p.protToIgnore;
verbose           = p.verbose;

if isempty(modelAdapter)
    modelAdapter = ModelAdapterManager.getDefault();
    if isempty(modelAdapter)
        error('Either send in a modelAdapter or set the default model adapter in the ModelAdapterManager.')
    end
end
params = modelAdapter.params;
if isempty(desiredGrowthRate)
    if ~isfield(params, 'gR_exp') || isempty(params.gR_exp)
        error('GECKO:grExpNotSet', 'gr_exp is not set in model_adapter.toml')
    end
    desiredGrowthRate = params.gR_exp;
end

kcatList = [];
m = model;
m.c = double(strcmp(m.rxns, params.bioRxn));% Make sure that growth is maximized

[res,hs] = solveLP(m);
if isempty(res.x)
    error('FBA of input model gives no valid result. Reduce protein pool constraint with setProtPoolSize and/or check if exchange constraints are correctly defined.')
end
% The loop stops when growth rises by less than growthStallTol over the
% previous iteration (the first iteration has nothing to compare with).
lastGrowth = NaN;
growthStallTol = 1e-9;
tieTol = 1e-9;
if ~m.ec.geckoLight
    %for the full model, we first find the draw reaction with the most flux
    drawRxns = startsWith(m.rxns, 'usage_prot_');
    idxToIgnore = cellfun(@(x) find(strcmpi(model.rxns, ['usage_prot_' x])), protToIgnore);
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
    idxToIgnore = cellfun(@(x) find(m.ec.rxnEnzMat(:, strcmpi(m.ec.enzymes, x))), protToIgnore, 'UniformOutput', false);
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
        targetSubRxns   = strcmp(origRxns, rxn);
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
    [~, rxnIdx]     = ismember(tunedKcats.rxns,origRxns);
end
tunedKcats.enzymes  = cell(numel(kcatList),1);
for i=1:numel(rxnIdx)
    [~, metIdx]     = find(m.ec.rxnEnzMat(rxnIdx(i),:));
    tunedKcats.enzymes{i}   = strjoin(m.ec.enzymes(metIdx),';');
end
tunedKcats.oldKcat  = model.ec.kcat(rxnIdx);
tunedKcats.newKcat  = m.ec.kcat(rxnIdx);
tunedKcats.source   = model.ec.source(rxnIdx);

model = m;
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
