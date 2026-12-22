function [model, rxnsAdded, enzAdded] = addNewRxnsToEC(model, newRxns, varargin)
% addNewRxnsToEC  Add new reactions to an enzyme-constrained model.
%
% Adds new reactions to an enzyme-constrained model. This function is
% useful to simulate metabolic manipulations done to an organism such as
% integration of new genes that add a new reaction/pathway.
%
% Parameters
% ----------
% model : struct
%     an ecModel (with ecModel.ec structure).
% newRxns : struct
%     structure with the new reaction information (see Notes for fields).
%
% Name-Value Arguments
% --------------------
% newEnzymes : struct
%     structure with the new enzymes information (see Notes for fields).
% modelAdapter : ModelAdapter
%     a loaded model adapter (default: the current default model adapter).
%
% Returns
% -------
% model : struct
%     ecModel with new reactions.
% rxnsAdded : cell
%     cell array with the reactions added.
% enzAdded : cell
%     cell array with the enzymes added.
%
% Notes
% -----
% The newRxns structure has the following fields:
%
% - rxns : cell array with unique strings that identifies each reaction.
% - rxnNames : cell array with the names of each reaction.
% - equations : cell array with equation strings. Decimal coefficients are expressed as "1.2". Reversibility is indicated by "<=>" or "=>".
% - grRules : cell array with the gene-reaction relationship for each reaction. For example "(A and B) or (C)" means that the reaction could be catalyzed by a complex between A & B or by C on its own. A rule with brackets is split into its isozymes in disjunctive normal form, so "A and (B or C)" is the two isozymes "A and B" and "A and C". All the genes have to be present in model.genes and have an enzyme in model.ec.genes (or its entry, which can join several genes), or be given in newEnzymes; otherwise the function stops with an error that lists them, before the model is changed. Add genes with addGenesRaven before calling this function if needed (opt, default '', a reaction without a rule is not coupled to any enzyme).
%
% The newEnzymes structure has the following fields:
%
% - enzymes : cell array with uniprot id.
% - genes : cell array with the respective gene. A gene id must not contain ';'.
% - mw : numeric vector with the molecular weight of each enzyme in Da (g/mol), as in model.ec.mw.
%
% The model has one enzyme per UniProt accession. New genes with the same
% accession are one new enzyme, with the molecular weight of the first of
% them. A new gene with an accession that model.ec.enzymes has already joins
% that enzyme: the gene is added to its entry in model.ec.genes and to the rule
% of its usage reaction, and no enzyme, metabolite or usage reaction is added.
% The molecular weight of the model is kept; a given value that differs from it
% by more than 1e-3 (relative) gives the warning addNewRxnsToEC:mw. The
% reactions of the new gene are coupled to the enzyme, with one copy for each
% gene of the enzyme in the rule of the reaction. enzAdded lists the new
% enzymes only.
%
% Additional usage notes:
%
% 1. Write equations as follows:
%        'xylitol[c] + NAD[c] => D-xylulose[c] + NADH[c] + H+[c]'
%    Note that the reversibility defined in the equation will be used to
%    split to construct irreversible reactions (add _REV) and the rules
%    defined will be used to expand the model (add _EXP_n).
% 2. When all the genes of the new reactions already have enzymes, no
%    newEnzymes are needed.
% 3. After adding the new reactions, setKcatForReactions should be run to
%    add the kcat to the reactions, and subsequently applyKcatConstraints.
%    Alternatively, rows for the new reactions in data/kcats/custom.tsv are
%    used by assignKcats.
%
% Examples
% --------
%     % optional arguments may be given positionally or as name-value pairs:
%     [model, rxnsAdded, enzAdded] = addNewRxnsToEC(model, newRxns, newEnzymes, modelAdapter);
%     [model, rxnsAdded, enzAdded] = addNewRxnsToEC(model, newRxns, 'newEnzymes', newEnzymes);
%
% See also
% --------
% applyKcatConstraints, setKcatForReactions, assignKcats

p = parseRAVENargs(varargin, { ...
    'newEnzymes',   []; ...
    'modelAdapter', []});
newEnzymes   = p.newEnzymes;
modelAdapter = p.modelAdapter;

if isempty(modelAdapter)
    modelAdapter = ModelAdapterManager.getDefault();
    if isempty(modelAdapter)
        error('Either send in a modelAdapter or set the default model adapter in the ModelAdapterManager.')
    end
end
params = modelAdapter.getParameters();

enzAdded = {};
if isempty(newEnzymes)
    newEnzymes = struct('enzymes', {{}}, 'genes', {{}}, 'mw', []);
end

% Validate if GECKO version 3
if ~isfield(model, 'ec')
    error('Input model is not an ecModel (with ecModel.ec structure)')
end

if model.ec.geckoLight
    error('addNewRxnsToEC only works on non-light ecModels')
else
    % One enzyme per accession: new genes with the same accession are one new
    % enzyme, and new genes with an accession that the model has already join
    % that enzyme (no new enzyme, metabolite or usage reaction).
    newGeneIds = newEnzymes.genes(:);
    if any(contains(newGeneIds,';'))
        error('addNewRxnsToEC:geneIdWithSemicolon', ['A gene id in newEnzymes contains '';'': %s. ' ...
            'model.ec.genes joins the genes of one enzyme with '';'', so rename the gene.'], ...
            strjoin(newGeneIds(contains(newGeneIds,';')),', '))
    end
    if ~isempty(newEnzymes.enzymes)
        newEnzymes = groupNewEnzymes(newEnzymes);
        onModel    = ismember(newEnzymes.enzymes, model.ec.enzymes);
    else
        onModel    = false(0,1);
    end
    newOnly = ~onModel;

    % The rules are checked before the model is changed.
    % The grRules field is optional: a reaction without it has no gene rule.
    if ~isfield(newRxns,'grRules')
        newRxns.grRules = repmat({''},numel(newRxns.rxns),1);
    end

    % The operators of a gene rule are case insensitive: write them in lower
    % case, as the rest of the function and RAVEN's addRxns expect. Gene ids
    % that contain the letters (Sand1, andA, ORF1) are left as they are.
    newRxns.grRules = regexprep(convertCharArray(newRxns.grRules), ...
        '(?<![^\s()])(and|or)(?![^\s()])', '${lower($0)}', 'ignorecase');

    % Validate that all the genes in grRules are present in the model or
    % given as newEnzymes, and that every gene has an enzyme.
    genesInRules = strjoin(newRxns.grRules);
    genesInRules = regexp(genesInRules,'[^\s()]+','match'); % Gene ids and the words 'and' and 'or', without spaces and brackets
    genesInRules = genesInRules(~ismember(lower(genesInRules),{'and','or'}));  % Only the gene ids
    genesInRules = unique(genesInRules);

    % If there is any gene which is not present, it has to be passed as
    % newEnzymes input
    missingGenes = setdiff(genesInRules,[model.genes(:); newGeneIds]);
    if ~isempty(missingGenes)
        errorText = 'The following genes from grRules are not present in the model, add them as newEnzymes input:';
        error('%s', ravenList(errorText,missingGenes,false))
    end

    % A gene that is in the model but has no enzyme (for example because it
    % has no UniProt entry) cannot be coupled to the protein pool
    noEnzyme = setdiff(genesInRules,[splitEcGenes(model.ec.genes); newGeneIds]);
    if ~isempty(noEnzyme)
        errorText = 'The following genes from grRules have no enzyme in model.ec, add them as newEnzymes input:';
        error('%s', ravenList(errorText,noEnzyme,false))
    end

    % 1. Add new genes
    genesToAdd.genes = newGeneIds(~ismember(newGeneIds,model.genes));
    if ~isempty(genesToAdd.genes)
        genesToAdd.geneShortNames = genesToAdd.genes;
        model = addGenesRaven(model, genesToAdd);
    end

    if any(newOnly)
        % 2. Add new Enzyme-usage pseudometabolite

        % Validate compartment to add protein pseudoreactions
        compartmentID = strcmp(model.compNames,params.enzyme_comp);
        if ~any(compartmentID)
            error(['Compartment ' params.enzyme_comp ' (specified in params.enzyme_comp) '...
                'cannot be found in model.compNames'])
        end
        compartmentID = model.comps(compartmentID);

        proteinMets.mets         = strcat('prot_', newEnzymes.enzymes(newOnly));
        proteinMets.metNames     = proteinMets.mets;
        proteinMets.compartments = compartmentID;
        if isfield(model,'metMiriams')
            proteinMets.metMiriams = repmat({struct('name',{{'sbo'}},'value',{{'SBO:0000252'}})},numel(proteinMets.mets),1);
        end
        if isfield(model,'metCharges')
            proteinMets.metCharges = zeros(numel(proteinMets.mets),1);
        end
        proteinMets.metNotes = repmat({'Enzyme-usage pseudometabolite'},numel(proteinMets.mets),1);
        model = addMets(model,proteinMets);
        enzAdded = newEnzymes.enzymes(newOnly);
    end

    % 3. Add new reactions

    % Get reversible reactions to split
    toIrrev = find(cellfun(@(x) contains(x,'<=>'),newRxns.equations));
    if ~isempty(toIrrev)
        for i=1:numel(toIrrev)
            idx = toIrrev(i);
            newEquation = split(newRxns.equations(idx),'<=>');
            % Remove directionality
            newRxns.equations(idx) = erase(newRxns.equations(idx), '<');

            % Add a new reaction to the list to be added
            newRxns.rxns{end+1} = [newRxns.rxns{idx} '_REV'];
            newRxns.rxnNames{end+1} = [newRxns.rxnNames{idx} ' (reversible)'];
            newRxns.equations{end+1} = [strtrim(newEquation{2, 1}) ' => ' strtrim(newEquation{1, 1})];
            newRxns.grRules{end+1} = newRxns.grRules{idx};
        end
    end

    % Get reactions to separate isozymes
    isozymes = cellfun(@gprToDnf, newRxns.grRules, 'UniformOutput', false);
    toSplit = find(cellfun(@numel,isozymes) > 1);
    if ~isempty(toSplit)
        splitRxns = {}; splitRxnNames = {}; splitEquations = {}; splitGrRules = {};
        for i=1:numel(toSplit)
            idx = toSplit(i);
            % One reaction per AND-clause of the gene rule in disjunctive normal form
            newRules = cellfun(@(x) strjoin(x,' and '), isozymes{idx}, 'UniformOutput', false);

            for j=1:numel(newRules)
                splitRxns{end+1} = [newRxns.rxns{idx} '_EXP_' num2str(j)];
                splitRxnNames(end+1) = newRxns.rxnNames(idx);
                splitEquations(end+1) = newRxns.equations(idx);
                splitGrRules(end+1) = newRules(j);
            end
        end

        % Remove every original that was split, in one indexed operation, then append
        % the replacements. Removing (or appending) one at a time while iterating a list
        % of indices computed up front lets each removal shift the indices of everything
        % after it, so a second (or later) original silently gets read from the wrong
        % position once more than one reaction needs splitting in the same call.
        newRxns.rxns(toSplit) = [];
        newRxns.rxnNames(toSplit) = [];
        newRxns.equations(toSplit) = [];
        newRxns.grRules(toSplit) = [];

        newRxns.rxns = [newRxns.rxns(:); splitRxns(:)];
        newRxns.rxnNames = [newRxns.rxnNames(:); splitRxnNames(:)];
        newRxns.equations = [newRxns.equations(:); splitEquations(:)];
        newRxns.grRules = [newRxns.grRules(:); splitGrRules(:)];
    end

    newRxns.lb = zeros(length(newRxns.rxns),1);
    newRxns.ub = zeros(length(newRxns.rxns),1) + 1000;

    model = addRxns(model, newRxns, 3, '', true, true);

    % 4. Add protein usage reactions.
    if any(newOnly)
        usageRxns.rxns            = strcat('usage_',proteinMets.mets);
        usageRxns.rxnNames        = usageRxns.rxns;
        usageRxns.mets            = cell(numel(usageRxns.rxns),1);
        usageRxns.stoichCoeffs    = cell(numel(usageRxns.rxns),1);
        for i=1:numel(usageRxns.mets)
            usageRxns.mets{i}         = {proteinMets.mets{i}, 'prot_pool'};
            usageRxns.stoichCoeffs{i} = [1,-1];
        end
        usageRxns.lb              = zeros(numel(usageRxns.rxns),1);
        usageRxns.ub              = zeros(numel(usageRxns.rxns),1) + 1000;
        usageRxns.rev             = ones(numel(usageRxns.rxns),1);
        usageRxns.grRules         = strrep(newEnzymes.genes(newOnly),';',' or ');
        model = addRxns(model,usageRxns);
    end

    % 5. Update .ec field with enzyme data
    % The new genes of an enzyme that the model has already join its entry and
    % the rule of its usage reaction. A different molecular weight is not used.
    for k = find(onModel).'
        j = find(strcmp(model.ec.enzymes,newEnzymes.enzymes{k}),1);
        if abs(newEnzymes.mw(k) - model.ec.mw(j)) > 1e-3 * abs(model.ec.mw(j))
            warning('addNewRxnsToEC:mw', ['The molecular weight %g of the new genes of %s differs from ' ...
                'the %g of the enzyme in the model; the one of the model is kept.'], ...
                newEnzymes.mw(k), newEnzymes.enzymes{k}, model.ec.mw(j))
        end
        entryGenes = unique([splitEcGenes(model.ec.genes(j)); strsplit(newEnzymes.genes{k},';').']);
        model.ec.genes{j} = strjoin(entryGenes.',';');
        usageIdx = find(strcmp(model.rxns,['usage_prot_' newEnzymes.enzymes{k}]));
        [~,geneIdx] = ismember(entryGenes,model.genes);
        geneIdx = geneIdx(geneIdx > 0);
        if ~isempty(usageIdx) && ~isempty(geneIdx)
            model.grRules{usageIdx} = strjoin(model.genes(geneIdx).',' or ');
            model.rxnGeneMat(usageIdx,:)       = 0;
            model.rxnGeneMat(usageIdx,geneIdx) = 1;
        end
    end
    nNew = sum(newOnly);
    model.ec.enzymes    = [model.ec.enzymes; newEnzymes.enzymes(newOnly)];
    model.ec.genes      = [model.ec.genes; newEnzymes.genes(newOnly)];
    model.ec.mw         = [model.ec.mw; newEnzymes.mw(newOnly)];
    model.ec.sequence   = [model.ec.sequence; repmat({''},nNew,1)]; 
    if isfield(model.ec,'concs')
        model.ec.concs  = [model.ec.concs; NaN(nNew,1)];
    end

    % 6. Expand the enzyme rxns matrix
    rxnWithRule = find(~cellfun('isempty',newRxns.grRules));

    model.ec.rxnEnzMat =  [model.ec.rxnEnzMat, zeros(length(model.ec.rxns), nNew)]; % add n new enzymes
    model.ec.rxnEnzMat =  [model.ec.rxnEnzMat; zeros(length(rxnWithRule), length(model.ec.enzymes))]; % add n new rxns

    % 7. Update .ec field with rxn data

    % Get reactions to add 
    numRxns = length(model.ec.rxns);
    [ecGenes,ecGenesEnz] = splitEcGenes(model.ec.genes);
    for i = 1:numel(rxnWithRule)
        rxnIdx = rxnWithRule(i);

        model.ec.rxns(end+1)    = newRxns.rxns(rxnIdx);
        model.ec.kcat(end+1)    = 0;
        model.ec.source(end+1)  = {''};
        model.ec.notes(end+1)   = {''};
        model.ec.eccodes(end+1) = {''};

        % Get rules
        genes = regexp(newRxns.grRules{rxnIdx},'[^\s()]+','match'); % Gene ids and the word 'and', without spaces and brackets
        genes = unique(genes(~ismember(lower(genes),{'and','or'})));
        [~,geneLoc] = ismember(genes, ecGenes);
        enzIdx = ecGenesEnz(geneLoc(geneLoc > 0));

        % Update the enzyme rxns matrix: one copy for each gene, so genes of
        % one enzyme are copies of the same subunit
        for k = enzIdx(:).'
            model.ec.rxnEnzMat(numRxns+i, k) = model.ec.rxnEnzMat(numRxns+i, k) + 1;
        end
    end
    
    rxnsAdded = newRxns.rxns(:);
end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Function that gives one entry per accession: the genes of an accession are
%sorted and joined with ';', and the molecular weight is the one of the first
%entry. A molecular weight that differs by more than 1e-3 (relative) from
%the first gives a warning.
function newEnzymes = groupNewEnzymes(newEnzymes)
accessions = newEnzymes.enzymes(:);
genes      = newEnzymes.genes(:);
mw         = newEnzymes.mw(:);
[uniqueAcc,firstIdx,group] = unique(accessions,'stable');
grouped.enzymes = uniqueAcc;
grouped.genes   = genes(firstIdx);
grouped.mw      = mw(firstIdx);
for k = find(accumarray(group,1,[numel(firstIdx) 1]) > 1).'
    rows = find(group == k);
    grouped.genes{k} = strjoin(unique(genes(rows)).',';');
    if any(abs(mw(rows) - mw(rows(1))) > 1e-3 * abs(mw(rows(1))))
        warning('addNewRxnsToEC:mw', ['The molecular weights of the new genes of %s differ; ' ...
            'the first (%g) is used.'], uniqueAcc{k}, mw(rows(1)))
    end
end
newEnzymes = grouped;
end
