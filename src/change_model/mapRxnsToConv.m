function [mappedFlux, enzUsageFlux, usageEnz, flippedRxns] = mapRxnsToConv(ecModel, model, fluxVect)
% mapRxnsToConv  Map ecModel fluxes back to the conventional starting model.
%
% A vector (or matrix) of fluxes is mapped to the reactions in the
% conventional starting model that was used to construct the ecModel. It is
% essential that the provided conventional model is indeed the model that
% was used to initiate ecModel reconstruction.
%
% A reaction of the conventional model that can only carry negative flux
% (lb < 0 and ub <= 0) is stored in the ecModel with negated stoichiometry and
% bounds [-ub, -lb]. Its flux is turned back to the direction of the
% conventional model. Such a reaction is recognised by its stoichiometry: the
% reaction in the ecModel has the opposite sign of the one in model for the
% metabolites of model.
%
% Parameters
% ----------
% ecModel : struct
%     an ecModel (with ecModel.ec structure), that was
%     used to obtain fluxVect.
% model : struct
%     the starting model for ecModel, to which the reactions should be
%     mapped.
% fluxVect : double
%     vector or matrix of flux values, matching ecModel.rxns.
%
% Returns
% -------
% mappedFlux : double
%     vector or matrix of flux values, matching model.rxns.
% enzUsageFlux : double
%     vector or matrix of flux values from enzyme usage reactions, as these
%     are absent from mappedFlux.
% usageEnz : cell
%     cell array with protein IDs, matching enzUsageFlux.
% flippedRxns : logical
%     vector matching model.rxns, true for the reactions that are stored with
%     negated stoichiometry in the ecModel, and whose flux was negated in
%     mappedFlux.
%
% Examples
% --------
%     [mappedFlux, enzUsageFlux, usageEnz] = mapRxnsToConv(ecModel, model, fluxVect);
%
% See also
% --------
% ecFVA

if isempty(fluxVect)
    error('No or empty flux vector provided')
end

fluxes = fluxVect;
rxnIDs = ecModel.rxns;

% Invert flux of _REV reactions
% The suffixes are added in the order _REV, _EXP_n, so strip _EXP_n first and
% then _REV, each only at the end of the id (an id like R_REVX is left intact).
rxnIDs = regexprep(rxnIDs,'_EXP_\d+$','');
revRxns = endsWith(rxnIDs,'_REV');
fluxes(revRxns,:) = -fluxes(revRxns,:);
rxnIDs(revRxns) = regexprep(rxnIDs(revRxns),'_REV$','');

% Find the reactions that makeEcModel stored with negated stoichiometry: the
% ecModel reaction has the opposite sign to model for the metabolites of model
flippedRxns = false(numel(model.rxns),1);
fwdIDs = rxnIDs;
fwdIDs(revRxns) = {''};
[inEc,ecRow] = ismember(model.rxns,fwdIDs);
[inMet,metRow] = ismember(model.mets,ecModel.mets);
ecS = ecModel.S(metRow(inMet),ecRow(inEc));
convS = model.S(inMet,inEc);
flippedRxns(inEc) = full(sum(ecS.*convS,1))' < 0;

% Map and sum fluxes to converted reaction IDs
[rxnIDmap, convRxnID] = findgroups(rxnIDs);
newVect = splitapply(@(x){sum(x,1)}, fluxes, rxnIDmap);
newVect = cell2mat(newVect);

% Place in same order as in original model
[mapCheck,origIdx] = ismember(model.rxns,convRxnID);
if ~all(mapCheck)
    error('Not all reactions from model.rxns can be found in the ecModel. Are you sure that ecModel is derived from model?')
end
mappedFlux=newVect(origIdx,:);
mappedFlux(flippedRxns,:) = -mappedFlux(flippedRxns,:);

% Separately report enzyme usages
usageEnz = startsWith(ecModel.rxns,{'usage_prot_','prot_pool_exchange'});
enzUsageFlux = fluxVect(usageEnz,:);
usageEnz = regexprep(ecModel.rxns(usageEnz),'usage_prot_','');
usageEnz = regexprep(usageEnz,'prot_pool_exchange','pool');
end
