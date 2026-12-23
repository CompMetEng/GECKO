function [minFlux, maxFlux] = ecFVA(ecModel, model, varargin)
% ecFVA  Run flux variability analysis on an ecModel.
%
% Flux variability analysis is performed on the ecModel, and isozymic
% reactions are combined to construct output minFlux and maxFlux vectors,
% which follow the same order of model.rxns. The range of a reaction that can
% only carry negative flux in model (lb < 0 and ub <= 0), and is stored
% turned round in the ecModel, is given in the direction of model (see
% mapRxnsToConv). The output from this function
% does not include enzyme usage reactions; to observe these, one could
% consider running flux variability directly on the ecModel.
%
% Parameters
% ----------
% ecModel : struct
%     an ecModel (with ecModel.ec structure).
% model : struct
%     non-ecModel variant of the ecModel, to which the minFlux and maxFlux
%     will be mapped.
%
% Name-Value Arguments
% --------------------
% runParallel : logical
%     speed up calculations by parallel processing. Requires the MATLAB
%     Parallel Computing Toolbox. If this is not installed, the
%     calculations will not be parallelized, regardless of what is
%     indicated as runParallel (default true).
%
% Returns
% -------
% minFlux : double
%     vector of minimum flux rates, corresponding to model.rxns.
% maxFlux : double
%     vector of maximum flux rates, corresponding to model.rxns.
%
% Examples
% --------
%     [minFlux, maxFlux] = ecFVA(ecModel, model);
%
% See also
% --------
% mapRxnsToConv, plotEcFVA

warnOnGlpk('ecFVA');
p = parseRAVENargs(varargin, { ...
    'runParallel', true});
runParallel = p.runParallel;

rxnIDs = regexprep(ecModel.rxns,'(_REV)?(_EXP_\d+)?$','');
[rxnIDmap, convRxnID] = findgroups(rxnIDs);

N = numel(convRxnID);

% The reactions of model are mapped before the solves, so that a model that
% the ecModel is not derived from stops the function here and not after the
% whole flux variability analysis
[mapCheck, origIdx] = ismember(model.rxns, convRxnID);
if ~all(mapCheck)
    error('ecFVA:notDerived', ['Not all reactions from model.rxns can be found in the ecModel. ' ...
        'Are you sure that ecModel is derived from model?'])
end

% Only the reactions of model are reported, so the enzyme usage reactions and
% the protein pool exchange are not solved
todo = find(ismember(convRxnID, model.rxns));
maxFluxByTodo = nan(numel(todo),1);
minFluxByTodo = nan(numel(todo),1);

% nW == 0 forces parfor to run as a plain for loop (no pool required or
% created); nW == Inf lets Parallel Computing Toolbox manage the pool.
% Falls back to serial automatically when the toolbox isn't installed,
% rather than erroring the way an unconditional gcp/parpool call would.
nW = parallelWorkersRAVEN(runParallel);

PB = progressReport(numel(todo), 'Running ecFVA');

parfor (k=1:numel(todo), nW)
    i = todo(k);
    tmpModel = ecModel;
    tmpModel.c = zeros(numel(tmpModel.rxns),1);

    rxnsToOptim = find(rxnIDmap == i);
    rxnsOptIDs  = ecModel.rxns(rxnsToOptim);
    rxnsToMin = endsWith(rxnsOptIDs,'_REV') | contains(rxnsOptIDs,'_REV_EXP_');
    rxnsToMax = rxnsToOptim(~rxnsToMin);
    rxnsToMin = rxnsToOptim(rxnsToMin);

    tmpModel.c(rxnsToMax) = 1;
    tmpModel.c(rxnsToMin) = -1;
    solMax=solveLP(tmpModel);
    if ~isempty(solMax.x)
        % Exact bound for this canonical reaction, read directly off this
        % group's own solve (the "diagonal"): forward minus reverse
        % variants from the one LP that jointly optimised them, not the
        % best value each variant happened to reach in whichever group's
        % solve maximised it -- an "envelope" that can combine values from
        % different, not necessarily jointly feasible, flux distributions.
        maxFluxByTodo(k) = sum(solMax.x(rxnsToMax)) - sum(solMax.x(rxnsToMin));
    end
    tmpModel.c(rxnsToMax) = -1;
    tmpModel.c(rxnsToMin) = 1;
    solMin=solveLP(tmpModel);
    if ~isempty(solMin.x)
        minFluxByTodo(k) = sum(solMin.x(rxnsToMax)) - sum(solMin.x(rxnsToMin));
    end
    count(PB);
end
PB.done;
maxFluxByGroup = nan(N,1);
minFluxByGroup = nan(N,1);
maxFluxByGroup(todo) = maxFluxByTodo;
minFluxByGroup(todo) = minFluxByTodo;

% Reorder from canonical-id order to model.rxns order. No min/max swap
% correction is needed here (unlike a row-reduced envelope): both bounds
% come from the same group's LP over the same feasible region with only
% the objective direction flipped, so minFluxByGroup(i) <= maxFluxByGroup(i)
% always holds whenever both solves succeeded.
minFlux = minFluxByGroup(origIdx);
maxFlux = maxFluxByGroup(origIdx);

% Turn back the range of reactions that are stored with negated stoichiometry
% in the ecModel
[~,~,~,flippedRxns] = mapRxnsToConv(ecModel, model, zeros(numel(ecModel.rxns),1));
[minFlux(flippedRxns), maxFlux(flippedRxns)] = deal(-maxFlux(flippedRxns), -minFlux(flippedRxns));

end
