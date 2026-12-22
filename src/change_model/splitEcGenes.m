function [genes, enzIdx] = splitEcGenes(ecGenes)
% splitEcGenes  Split the entries of model.ec.genes into single gene ids.
%
% An entry of model.ec.genes holds all the model genes of one enzyme,
% sorted and joined with ';' (for example 'G1;G2'); an enzyme with one gene
% has the gene id as entry.
%
% Parameters
% ----------
% ecGenes : cell
%     the entries of model.ec.genes.
%
% Returns
% -------
% genes : cell
%     column cell array with one gene id per row, in the order of ecGenes
%     and, within an entry, in the order of the entry.
% enzIdx : double
%     column vector with the position in ecGenes (the index of the enzyme)
%     of each gene.
%
% Examples
% --------
%     [genes, enzIdx] = splitEcGenes({'G1;G2'; 'G3'});
%     % genes = {'G1'; 'G2'; 'G3'}, enzIdx = [1; 1; 2]
%
% See also
% --------
% makeEcModel, mergeSharedEnzymes

ecGenes = ecGenes(:);
n = numel(ecGenes);
joined = find(contains(ecGenes,';'));
if isempty(joined)
    genes  = ecGenes;
    enzIdx = (1:n).';
    return
end
parts = cellfun(@(g) strsplit(g,';'), ecGenes(joined), 'UniformOutput', false);
counts = ones(n,1);
counts(joined) = cellfun(@numel, parts);
first  = cumsum([1; counts(1:end-1)]);
genes  = cell(sum(counts),1);
single = true(n,1);
single(joined) = false;
genes(first(single)) = ecGenes(single);
for k = 1:numel(joined)
    genes(first(joined(k)) + (0:counts(joined(k))-1)) = parts{k}(:);
end
enzIdx = reshape(repelem((1:n).',counts),[],1); % repelem gives a row for one entry
end
