function model = mergeSharedEnzymes(model)
% mergeSharedEnzymes  Merge the repeated UniProt accessions of an ecModel.
%
% An ecModel has one enzyme per UniProt accession: model.ec.enzymes holds
% each accession once, and the entry of model.ec.genes holds all the model
% genes of the accession, sorted and joined with ';' (for example 'G1;G2').
% A model can have one enzyme per gene, with the accession repeated (a file
% that lists the accession more than once, or a model that was assembled by
% hand). This function merges the repeated entries of such a model. A model
% without repeated accessions is returned unchanged, without a message.
%
% loadEcModel, upgradeEcModel and saveEcModel call this function. A model that
% is read with readYAMLmodel should be passed through it.
%
% Parameters
% ----------
% model : struct
%     an ecModel (with ecModel.ec structure).
%
% Returns
% -------
% model : struct
%     the ecModel with one enzyme per accession, in the order of the first
%     entry of each accession.
%
% Notes
% -----
% - genes : the genes of the entries are joined and sorted.
% - mw and sequence : those of the first of the entries that has a value. A
%   relative difference of the molecular weights above 1e-3 gives the warning
%   mergeSharedEnzymes:mw, which names the accession.
% - concs : the finite value. When several finite values differ, the highest
%   is used, with the warning mergeSharedEnzymes:concs, which names the
%   accession.
% - rxnEnzMat : the columns of the entries are added.
% - The number of copies of the accession in a reaction is corrected, because
%   a reader of YAML files keeps one of several equal keys. For a reaction of
%   a full model with a kcat above 0 and a coefficient of prot_<accession> in
%   S, the number of copies is -S*kcat*3600/mw, rounded to an integer when it
%   is within 1e-3 of it. For any other reaction that uses the accession, the
%   number of genes of the accession in the gene rule of the reaction is used
%   when it is larger than the value read. For a row of a light model it is
%   the number of genes in the isozyme of the row, in the same way.
% - The rule of the protein usage reaction becomes the genes of the entry
%   joined with ' or ', and rxnGeneMat follows it.
% - S and the bounds of the model do not change.
%
% One warning, mergeSharedEnzymes:merged, gives the number of accessions
% that were merged.
%
% Examples
% --------
%     ecModel = mergeSharedEnzymes(readYAMLmodel('ecModel.yml'));
%
% See also
% --------
% splitEcGenes, getLightIsozymes, makeEcModel, loadEcModel

if ~isfield(model,'ec') || ~isfield(model.ec,'enzymes') || isempty(model.ec.enzymes)
    return
end
ec = model.ec;
[~,firstIdx,entryToEnz] = unique(ec.enzymes(:),'stable');
if numel(firstIdx) == numel(ec.enzymes)
    return
end

nOld     = numel(entryToEnz);
nNew     = numel(firstIdx);
count    = accumarray(entryToEnz,1,[nNew 1]);
shared   = find(count > 1).';
oldGenes = ec.genes(:);

newEnzymes = ec.enzymes(firstIdx);
newEnzymes = newEnzymes(:);
newGenes   = oldGenes(firstIdx);
newMW      = ec.mw(:);
newMW      = newMW(firstIdx);
newSeq     = ec.sequence(:);
newSeq     = newSeq(firstIdx);
hasConcs   = isfield(ec,'concs') && numel(ec.concs) == nOld;
if hasConcs
    oldConcs = ec.concs(:);
    newConcs = oldConcs(firstIdx);
end
for j = shared
    rows = find(entryToEnz == j);
    newGenes{j} = strjoin(unique(splitEcGenes(oldGenes(rows))).',';');
    mwRows = ec.mw(rows);
    mwRows = mwRows(isfinite(mwRows));
    if ~isempty(mwRows)
        newMW(j) = mwRows(1);
    end
    hasSeq = find(~cellfun(@isempty,ec.sequence(rows)),1);
    if ~isempty(hasSeq)
        newSeq(j) = ec.sequence(rows(hasSeq));
    end
    if ~isempty(mwRows) && any(abs(mwRows - mwRows(1)) > 1e-3 * abs(mwRows(1)))
        warning('mergeSharedEnzymes:mw', ['The molecular weights of the entries of %s differ by more ' ...
            'than 0.1%%; the first (%g) is used.'], newEnzymes{j}, mwRows(1))
    end
    if hasConcs
        finiteConcs = oldConcs(rows);
        finiteConcs = finiteConcs(isfinite(finiteConcs));
        if isempty(finiteConcs)
            newConcs(j) = NaN;
        else
            newConcs(j) = max(finiteConcs);
            if any(finiteConcs ~= finiteConcs(1))
                warning('mergeSharedEnzymes:concs', ['The concentrations of the entries of %s differ; ' ...
                    'the highest (%g) is used.'], newEnzymes{j}, newConcs(j))
            end
        end
    end
end

% The columns of the entries of one accession are added
isSparse  = issparse(ec.rxnEnzMat);
toNew     = sparse(1:nOld,entryToEnz,1,nOld,nNew);
newMat    = ec.rxnEnzMat * toNew;
if ~isSparse
    newMat = full(newMat);
end

% The copies of the merged accessions
if isfield(ec,'geckoLight') && ec.geckoLight
    newMat = correctLightCopies(model,newMat,newGenes,shared);
else
    newMat = correctCopies(model,ec,newMat,newEnzymes,newGenes,newMW,shared);
end

% The rule of the protein usage reaction
for j = shared
    usageIdx = find(strcmp(model.rxns,['usage_prot_' newEnzymes{j}]));
    if isempty(usageIdx)
        continue
    end
    [~,geneIdx] = ismember(splitEcGenes(newGenes(j)),model.genes);
    geneIdx = geneIdx(geneIdx > 0);
    if isempty(geneIdx)
        continue
    end
    model.grRules{usageIdx} = strjoin(model.genes(geneIdx).',' or ');
    if isfield(model,'rxnGeneMat')
        model.rxnGeneMat(usageIdx,:)       = 0;
        model.rxnGeneMat(usageIdx,geneIdx) = 1;
    end
end

ec.genes     = newGenes;
ec.enzymes   = newEnzymes;
ec.mw        = newMW;
ec.sequence  = newSeq;
if hasConcs
    ec.concs = newConcs;
end
ec.rxnEnzMat = newMat;
model.ec     = ec;
warning('mergeSharedEnzymes:merged', ['%d UniProt accession(s) of model.ec occurred more than once and were ' ...
    'merged into one enzyme each (%d enzymes before, %d after).'], numel(shared), nOld, nNew)
end

function newMat = correctCopies(model,ec,newMat,newEnzymes,newGenes,newMW,shared)
% Number of copies of the merged accessions in the rows of a full model.
[hasRxn,rxnIdx] = ismember(ec.rxns,model.rxns);
for j = shared
    metIdx = find(strcmp(model.mets,['prot_' newEnzymes{j}]));
    accGenes = splitEcGenes(newGenes(j));
    for r = find(newMat(:,j) ~= 0).'
        if ~hasRxn(r)
            continue
        end
        coeff  = 0;
        if ~isempty(metIdx)
            coeff = full(model.S(metIdx,rxnIdx(r)));
        end
        copies = [];
        if ec.kcat(r) > 0 && coeff < 0 && newMW(j) > 0
            copies = -coeff * ec.kcat(r) * 3600 / newMW(j);
            if abs(copies - round(copies)) <= 1e-3
                copies = round(copies);
            end
        elseif isfield(model,'grRules')
            nGenes = max([0, cellfun(@(c) numel(intersect(c,accGenes)),gprToDnf(model.grRules{rxnIdx(r)}))]);
            if nGenes > newMat(r,j)
                copies = nGenes;
            end
        end
        if ~isempty(copies) && copies > 0
            newMat(r,j) = copies;
        end
    end
end
end

function newMat = correctLightCopies(model,newMat,newGenes,shared)
% Number of copies of the merged accessions in the rows of a light model: the
% number of genes of the accession in the isozyme of the row, when that is
% larger than the value read.
rows = find(any(newMat(:,shared),2)).';
model.ec.genes     = newGenes;
model.ec.rxnEnzMat = newMat;
[~,rxnIdx] = ismember(extractAfter(model.ec.rxns(rows),4),model.rxns);
isozymes   = getLightIsozymes(model,unique(rxnIdx(rxnIdx > 0)));
for j = shared
    accGenes = splitEcGenes(newGenes(j));
    for r = rows
        if newMat(r,j) ~= 0
            newMat(r,j) = max(newMat(r,j),numel(intersect(isozymes{r},accGenes)));
        end
    end
end
end
