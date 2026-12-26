function isozymes = getLightIsozymes(model,rxnIdx)
% getLightIsozymes  Genes of the isozymes in the rows of a light ecModel.
%
% A row of model.ec of a light ecModel is one isozyme (AND-clause) of the gene
% rule of its reaction. The number in the row identifier (001_) is the position
% of the isozyme in the rule that the reaction had in makeEcModel; it differs
% from the position in the present rule when isozymes were removed. The rows
% of a reaction are therefore matched to the clauses with the same enzymes, in
% the order of the rule.
%
% Parameters
% ----------
% model : struct
%     a light ecModel.
% rxnIdx : double
%     indices in model.rxns of the reactions whose rows are matched.
%
% Returns
% -------
% isozymes : cell
%     one cell for each entry of model.ec.rxns, with the gene ids of the
%     isozyme; empty for a row of another reaction and for a row without a
%     matching clause.
%
% Examples
% --------
%     isozymes = getLightIsozymes(ecModel,1:numel(ecModel.rxns));
%
% See also
% --------
% gprToDnf, getSubsetEcModel, mergeSharedEnzymes

isozymes    = repmat({cell(1,0)},numel(model.ec.rxns),1);
[~,ecToRxn] = ismember(extractAfter(model.ec.rxns(:),4),model.rxns);
rows        = find(ismember(ecToRxn,rxnIdx) & ecToRxn > 0);
if isempty(rows)
    return
end
% Sorted by reaction, and by the number of the isozyme within a reaction
[~,order] = sortrows([ecToRxn(rows), str2double(extractBefore(model.ec.rxns(rows),4))]);
rows      = rows(order);
[ecGenes,genesEnz] = splitEcGenes(model.ec.genes);
last  = [find(diff(ecToRxn(rows))); numel(rows)];
first = [1; last(1:end-1)+1];
for i = 1:numel(first)
    rxnRows = rows(first(i):last(i));
    clauses = gprToDnf(model.grRules{ecToRxn(rxnRows(1))});
    enzymes = cell(1,numel(clauses));
    for k = 1:numel(clauses)
        [~,loc] = ismember(clauses{k},ecGenes);
        enzymes{k} = sprintf('%d,',unique(genesEnz(loc(loc > 0))));
    end
    isFree = true(1,numel(clauses));
    for r = rxnRows.'
        k = find(isFree & strcmp(enzymes,sprintf('%d,',find(model.ec.rxnEnzMat(r,:)))),1);
        if ~isempty(k)
            isozymes{r} = clauses{k};
            isFree(k)   = false;
        end
    end
end
end
