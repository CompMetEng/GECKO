function [model, noUniprot] = makeEcModel(model, varargin)
% makeEcModel  Expand a conventional GEM into a basic ecModel.
%
% Expands a conventional genome-scale model (in RAVEN format) with enzyme
% information and prepares the reactions for integration of enzyme usage
% coefficients. This function contains all the steps that need to be done to
% get a basic ecModel, without incorporating any kcat values or constraints
% yet. This function should only have to be run once for a model.
%
% Parameters
% ----------
% model : struct
%     a model in RAVEN format.
%
% Name-Value Arguments
% --------------------
% geckoLight : logical
%     true if a simplified GECKO light model should be generated (default
%     false).
% modelAdapter : ModelAdapter
%     a loaded model adapter (default: the current default model adapter).
%
% Returns
% -------
% model : struct
%     an ecModel, with a model.ec structure where enzyme
%     and kcat information are stored. Protein pseudometabolites and their
%     draw reactions are added to the model, but their usage is not yet
%     implemented (due to absent kcat values at this stage).
% noUniprot : cell
%     genes for which no information could be found in either the Uniprot
%     or, as fallback, the KEGG database.
%
% Notes
% -----
% The function goes through the following steps:
%
% 1.  Remove gene associations from pseudoreactions.
% 2.  Invert irreversible backwards reactions.
% 3.  Correct 'rev' vector to match lb and ub vectors.
% 4.  Convert to irreversible model (splits reversible reactions).
% 5.  [Skipped with geckoLight:] Expand model to split reactions with 'OR'
%     in grRules (each reaction is then catalyzed by one enzyme (complex)).
% 6.  Make empty model.ec structure, that will contain enzyme and kcat
%     information. One entry per reaction, where isozymes have multiple
%     entries. This model.ec structure will later be populated with kcat
%     values. For geckoLight the structure is different, where each reaction
%     can have multiple isozymes.
% 7.  Add enzyme information fields to model.ec structure: MW, sequence.
%     Data is gathered from UniProt, with KEGG used as a fallback for genes
%     that UniProt does not match.
% 8.  Populate model.ec structure with information from each reaction.
% 9.  [Skipped with geckoLight:] Add proteins as pseudometabolites.
% 10. Add prot_pool pseudometabolite.
% 11. [Skipped with geckoLight:] Add usage reactions for the protein
%     pseudometabolites, replenishing from the protein pool (default, can be
%     changed to consider proteomics data at later stage).
% 12. Add protein pool reaction, without upper bound.
%
% Note that while protein pseudometabolites, draw & pool reactions might be
% added to the model, the enzyme usage is not yet incorporated in each
% metabolic reaction, so enzymes will not be used. applyKcatConstraints
% incorporates protein pseudometabolites in reactions as enzyme usages by
% applying the specified kcats as constraints.
%
% The model.ec structure has the following fields:
%
% - geckoLight : 0 if full model, 1 if light.
% - rxns : reaction identifiers that correspond to model.rxns.
% - kcat : kcat values - not set here.
% - source : specifies where the kcats come from - not set here.
% - notes : notes that can be set by downstream functions - not set here.
% - eccodes : enzyme codes for each enzyme - not set here.
% - genes : the genes involved in the kcats - not necessarily the same as model.genes, since some genes may not be found in databases etc. An entry holds all the model genes of one enzyme, sorted and joined with ';' without blanks (for example 'G1;G2'); an enzyme with one gene has the gene id as entry. splitEcGenes splits the entries.
% - enzymes : Uniprot protein identifiers for the genes; for a gene that
%   was only matched via the KEGG fallback and has no UniProt accession on
%   its KEGG entry, the bare KEGG gene identifier is used instead. An
%   accession occurs once, also when several genes have it.
% - mw : molecular weights of the enzymes. When the genes of one accession
%   have different values, the value of an entry from UniProt is used before
%   that of an entry from KEGG, and then the value of the first gene.
% - sequence : sequence of the enzymes, taken from the same gene as mw.
% - concs : concentrations of the enzymes - not set here.
% - rxnEnzMat : matrix of enzymes and rxns. A value is the number of copies
%   of the enzyme in the reaction: a reaction with the rule 'G1 and G2' of
%   one accession has 2, and a reaction with the rule 'G1 or G2' of one
%   accession has 1 in two rows (full model) or in two isozymes (light model).
%
% The full model is split on all ORs in the GPRs, meaning that the reactions
% will be duplicated for each isozyme. Only the rxns with genes are added.
% The fields rxns, eccodes, kcat, source and notes will therefore have one
% entry per reaction. The fields genes, enzymes, mw, sequence and concs will
% have one entry per enzyme (UniProt accession). The rxnEnzMat is a matrix
% with reactions and enzymes, mapping which enzymes are connected to which
% reaction (where isozymes have different reactions). The protein usage
% reaction of an enzyme with several genes has the rule 'G1 or G2'. A model
% gene id that has an enzyme and contains ';' stops the function with the
% error makeEcModel:geneIdWithSemicolon.
%
% The light model works a bit differently. The model keeps the rxns of the
% original model, with reversible reactions split in two directions, and
% gets one extra reaction: prot_pool_exchange. The ec
% fields rxns, eccodes, kcat, source and notes are duplicated for each
% isozyme, sorted the same way as model.rxns. So, in model.ec.rxns, the same
% reaction will appear several times after one another, one entry per
% izozyme, with corresponding values for that isozyme. These fields
% therefore have the same length as for the full model. The fields genes,
% enzymes, mw, sequence and concs are the same here as in the full model.
% The rxnEnzMat maps the model.ec.rxns entries to enzymes and is therefore of
% the same size as for the full model.
%
% Examples
% --------
%     % optional arguments may be given positionally or as name-value pairs:
%     [model, noUniprot] = makeEcModel(model);
%     [model, noUniprot] = makeEcModel(model, 'geckoLight', true);
%
% See also
% --------
% applyKcatConstraints, applyComplexData

p = parseRAVENargs(varargin, { ...
    'geckoLight',   false; ...
    'modelAdapter', []});
geckoLight   = p.geckoLight;
modelAdapter = p.modelAdapter;

if ~islogical(geckoLight) && ~(geckoLight == 0) && ~(geckoLight == 1)
    error('geckoLight should be either true or false')
end

if isempty(modelAdapter)
    modelAdapter = ModelAdapterManager.getDefault();
    if isempty(modelAdapter)
        error('Either send in a modelAdapter or set the default model adapter in the ModelAdapterManager.')
    end
end
params = modelAdapter.getParameters();
compartmentID = strcmp(model.compNames,params.enzyme_comp);
if ~any(compartmentID)
    error(['Compartment ' params.enzyme_comp ' (specified in params.enzyme_comp) '...
           'cannot be found in model.compNames'])
end
compartmentID = model.comps(compartmentID);

if geckoLight
    ec.geckoLight=true;
else
    ec.geckoLight=false;
end

%Check if model is in RAVEN format
if any(isfield(model,{'rules','modelID'}))
    error(['The model is likely loaded using COBRA Toolbox readCbModel(). Instead, use ' ...
           'RAVEN Toolbox importModel(). Alternatively, you can also convert the ', ...
           'model in MATLAB using ravenCobraWrapper().'])
end

%Check for conflicting reaction and metabolite identifiers
conflictId = startsWith(model.mets,'prot_');
if any(conflictId)
    error('The identifiers in model.mets are not allowed to start with ''prot_''.')
end
conflictId = startsWith(model.rxns,{'usage_prot_','prot_pool'}) | ...
             endsWith(model.rxns,'_REV') | ...
             ~cellfun(@isempty,regexp(model.rxns,'_EXP_\d+$'));
if any(conflictId)
    error(['The identifiers in model.rxns are not allowed to start with ''usage_prot'' ' ...
           'or ''prot_pool'', or end with ''_REV'' or ''_EXP_[digit]''.'])
end

databases = loadDatabases('both', modelAdapter);
uniprotDB = databases.uniprot;
keggDB    = databases.kegg;

%1: Remove gene rules from pseudoreactions (if any):
if exist(fullfile(params.path,'data','pseudoRxns.tsv'),'file')
    fID        = fopen(fullfile(params.path,'data','pseudoRxns.tsv'));
    fileData   = textscan(fID,'%s %s','delimiter','\t');
    fclose(fID);
    pseudoRxns = fileData{1};
    pseudoRxns = ismember(model.rxns,pseudoRxns);
else
    pseudoRxns = false(numel(model.rxns),1);
end
pseudoRxns = find(pseudoRxns | contains(model.rxnNames,'pseudoreaction'));
model.grRules(pseudoRxns)       = {''};
model.rxnGeneMat(pseudoRxns,:)  = zeros(numel(pseudoRxns), numel(model.genes));

%2: Swap direction of reactions that are defined to only carry negative flux
to_swap=model.lb < 0 & model.ub <= 0;
model.S(:,to_swap)=-model.S(:,to_swap);
new_lb=0-model.ub(to_swap); % 0-0 is 0, while -0 is written as "-0"
model.ub(to_swap)=-model.lb(to_swap);
model.lb(to_swap)=new_lb;

%3: Correct rev vector: 1 if LB < 0 & UB > 0, or it is an exchange reaction:
model.rev = zeros(size(model.rxns)); % double, as the RAVEN model structure defines it
for i = 1:length(model.rxns)
    if (model.lb(i) < 0 && model.ub(i) > 0) || sum(model.S(:,i) ~= 0) == 1
        model.rev(i) = 1;
    end
end

%4: Make irreversible model (appends _REV to reaction IDs to indicate reverse
%reactions)
[~,exchRxns] = getExchangeRxns(model);
nonExchRxns = model.rxns;
nonExchRxns(exchRxns) = [];
model=convertToIrrev(model, nonExchRxns);

%5: Expand model, to separate isozymes (appends _EXP_* to reaction IDs to
%indicate duplication)
if ~geckoLight
    model=expandModel(model);
end
% Sort reactions, so that reversible and isozymic reactions are kept near
if ~geckoLight
    model=sortIdentifiers(model);
end

%6: Make ec-extension structure, one for gene-associated reaction.
%   The structure is different for light and full models
rxnWithGene  = find(sum(model.rxnGeneMat,2));
if ~geckoLight
    ec.rxns      = model.rxns(rxnWithGene);
    emptyCell    = cell(numel(rxnWithGene),1);
    emptyCell(:) = {''};
    emptyVect    = zeros(numel(rxnWithGene),1);
    
    ec.kcat      = emptyVect;
    ec.source    = emptyCell; % Strings, like 'dlkcat', 'manual', 'brenda', etc.
    ec.notes     = emptyCell; % Additional comments
    ec.eccodes   = emptyCell;
    ec.concs     = emptyVect;
else
    %Different strategy for GECKO light: Each reaction can exist multiple times in 
    %ec.rxns and similar fields - one time per isozyme. The number of copies is
    %the number of AND-clauses of the GPR in disjunctive normal form, so
    %'G1 and (G2 or G3)' gives the isozymes {G1,G2} and {G1,G3}.
    isozymes = cellfun(@gprToDnf, model.grRules(rxnWithGene), 'UniformOutput', false);
    % A reaction with gene entries but an empty rule keeps one isozyme without enzymes
    isozymes(cellfun(@isempty,isozymes)) = {{cell(1,0)}};
    cpys = cellfun(@numel, isozymes);
    prevNumRxns = numel(isozymes);
    cpyIndices = repelem(rxnWithGene, cpys).'; %.' only matter when number of rxns is 1
    %loop through and add a prefix with an isozyme index to the rxns
    %we just give a fixed-length number as prefix, and assume that 999 is enough
    tmpRxns = model.rxns(cpyIndices); %now they have no prefix
    newRxns = tmpRxns;
    
    %add the prefix
    nextIndex = 1;
    for i = 1:numel(model.rxns)
        localRxnIndex = 1;
        if nextIndex <= length(tmpRxns) && strcmp(model.rxns(i), tmpRxns(nextIndex))
            while true
                tmp = compose('%03d_',localRxnIndex);
                newRxns{nextIndex} = [tmp{1} tmpRxns{nextIndex}];
                localRxnIndex = localRxnIndex + 1;
                if (localRxnIndex >= 1000)
                    error('Increase index size to 10000 - error in the code.'); %this should never happen, we don't have > 999 isozymes
                end
                nextIndex = nextIndex + 1;
                if  nextIndex > length(tmpRxns) || ~strcmp(model.rxns(i), tmpRxns(nextIndex))
                    break;
                end
            end
        end
    end

    ec.rxns      = newRxns;
    
    emptyCell    = cell(numel(ec.rxns),1);
    emptyCell(:) = {''};
    emptyVect    = zeros(numel(ec.rxns),1);

    ec.kcat      = emptyVect;
    ec.source    = emptyCell; % Strings, like 'dlkcat', 'manual', 'brenda', etc.
    ec.notes     = emptyCell; % Additional comments
    ec.eccodes   = emptyCell;
    ec.concs     = emptyVect;
end
    
%7: Gather enzyme information via UniprotDB (with optional KEGG fallback)
uniprotCompatibleGenes = modelAdapter.getUniprotCompatibleGenes(model.genes);
[Lia,Locb] = ismember(uniprotCompatibleGenes,uniprotDB.genes);

uniprot = modelAdapter.getUniprotIDsFromTable(uniprotCompatibleGenes);
if ~isequal(uniprot,uniprotCompatibleGenes)
    uniprot(cellfun(@isempty,uniprot)) = {''};
    [Lia,Locb] = ismember(uniprot,uniprotDB.ID);
end

%KEGG fallback for genes UniProt could not match.
keggMatched = false(numel(model.genes),1);
keggIdx     = zeros(numel(model.genes),1);
if ~isempty(keggDB) && any(~Lia)
    notLia              = find(~Lia);
    keggCompatibleGenes = modelAdapter.getKeggCompatibleGenes(model.genes(notLia));
    [keggHit, kLocb]    = ismember(keggCompatibleGenes,keggDB.genes);
    keggMatched(notLia(keggHit)) = true;
    keggIdx(notLia(keggHit))     = kLocb(keggHit);
end

%noUniprot is now: gene unmatched in both UniProt and KEGG.
noUniprot = uniprotCompatibleGenes(~Lia & ~keggMatched);
if all(~Lia & ~keggMatched)
    error('None of the proteins in uniprot.tsv or kegg.tsv match the genes in the model. Changes to the obj.params.uniprot / obj.params.kegg parameters, or a data/uniprotConversion.tsv file are likely required.')
elseif ~isempty(noUniprot)
    printOrange(['WARNING: The ' num2str(numel(noUniprot)) ' gene(s) reported '...
        'in "noUniprot" cannot be found in data/uniprot.tsv or data/kegg.tsv, these will ' ...
        'not be enzyme-constrained. If you intend to use different Uniprot '...
        'data (e.g. from a different proteome, make sure you first delete '...
        'the existing data/uniprot.tsv file.\n']);
end

%Build the per-gene enzyme/MW/sequence arrays in two passes: (a)
%UniProt-matched, (b) KEGG-fallback-matched. Then concatenate, sort the genes
%alphabetically so that ec.genes has a stable order across runs, and
%collect the genes of one accession in one enzyme.
ecGenesUni  = model.genes(Lia); %Will often be duplicate of model.genes, but is done here to prevent issues when it is not.
LocbUni     = Locb(Lia);
enzUni      = uniprotDB.ID(LocbUni);
mwUni       = uniprotDB.MW(LocbUni);
seqUni      = uniprotDB.seq(LocbUni);

ecGenesKegg = model.genes(keggMatched);
LocbKegg    = keggIdx(keggMatched);
if isempty(LocbKegg)
    enzKegg = {};
    mwKegg  = [];
    seqKegg = {};
else
    %ec.enzymes gets the UniProt accession stored on the KEGG row; if
    %that is empty, fall back to the bare KEGG gene id.
    enzKegg = keggDB.uniprot(LocbKegg);
    keggFallback = cellfun(@isempty,enzKegg);
    enzKegg(keggFallback) = keggDB.keggGene(LocbKegg(keggFallback));
    mwKegg  = keggDB.MW(LocbKegg);
    seqKegg = keggDB.seq(LocbKegg);
    if any(keggFallback)
        fallbackGenes = ecGenesKegg(keggFallback);
        fallbackIDs   = enzKegg(keggFallback);
        previewN = min(numel(fallbackGenes),10);
        previewParts = cell(1,previewN);
        for ii = 1:previewN
            previewParts{ii} = [fallbackGenes{ii} '->' fallbackIDs{ii}];
        end
        more = '';
        if numel(fallbackGenes) > 10
            more = [' (and ' num2str(numel(fallbackGenes)-10) ' more)'];
        end
        printOrange(['WARNING: ' num2str(numel(fallbackGenes)) ...
            ' KEGG-resolved gene(s) had no UniProt accession on the KEGG '...
            'row; the bare KEGG gene id is used in ec.enzymes instead: '...
            strjoin(previewParts,', ') more '\n']);
    end
end

allGenes   = [ecGenesUni; ecGenesKegg];
allEnzymes = [enzUni; enzKegg];
allMW      = [mwUni; mwKegg];
allSeq     = [seqUni; seqKegg];
fromKegg   = [false(numel(ecGenesUni),1); true(numel(ecGenesKegg),1)];

if any(contains(allGenes,';'))
    error('makeEcModel:geneIdWithSemicolon', ['A gene id that has an enzyme contains '';'': %s. ' ...
        'ec.genes joins the genes of one enzyme with '';'', so rename the gene.'], ...
        strjoin(allGenes(contains(allGenes,';')),', '))
end

[sortedGenes,sIdx] = sort(allGenes);
sortedEnzymes   = allEnzymes(sIdx);
sortedMW        = allMW(sIdx);
sortedSeq       = allSeq(sIdx);
sortedFromKegg  = fromKegg(sIdx);

%One enzyme per accession, in the order of its first gene. The molecular
%weight and sequence come from the genes that UniProt matched before those
%that KEGG matched, and then from the first gene.
[ec.enzymes,firstIdx,geneToEnz] = unique(sortedEnzymes,'stable');
ec.genes    = sortedGenes(firstIdx);
ec.mw       = sortedMW(firstIdx);
ec.sequence = sortedSeq(firstIdx);
shared = find(accumarray(geneToEnz,1,[numel(firstIdx) 1]) > 1).';
for j = shared
    rows = find(geneToEnz == j);
    ec.genes{j} = strjoin(sortedGenes(rows),';');
    [~,best] = min(sortedFromKegg(rows)); %first row that is not from KEGG, else the first row
    ec.mw(j)       = sortedMW(rows(best));
    ec.sequence(j) = sortedSeq(rows(best));
end
%Additional info
ec.concs        = nan(numel(ec.genes),1); % To be filled with proteomics data when available

%8: Only parse rxns associated to genes
if ~geckoLight
    ec.rxnEnzMat = zeros(numel(rxnWithGene),numel(ec.genes)); % Non-zeros will indicate the number of subunits
    for r=1:numel(rxnWithGene)
        rxnGenes   = model.genes(find(model.rxnGeneMat(rxnWithGene(r),:)));
        [~,locGene] = ismember(rxnGenes,sortedGenes); % Could also parse directly from rxnGeneMat, but some genes might be missing from Uniprot DB
        locEnz = geneToEnz(locGene(locGene ~= 0)); % Subunits missing from the databases are left out; the others still couple the reaction
        for k = locEnz(:).'
            ec.rxnEnzMat(r,k) = ec.rxnEnzMat(r,k) + 1; %One copy per gene: genes of one accession are copies of the same subunit
        end
    end
else
    %For light models, we need to split up all GPRs
    ec.rxnEnzMat = zeros(numel(ec.rxns),numel(ec.genes)); % Non-zeros will indicate the number of subunits
    nextIndex = 1;
    for i=1:prevNumRxns
        %Each isozyme is one AND-clause of the GPR and gets its own row of
        %ec.rxnEnzMat, in the order of the copies of the reaction in ec.rxns.
        for j = 1:numel(isozymes{i})
            [~,locGene] = ismember(unique(isozymes{i}{j}),sortedGenes);
            locEnz = geneToEnz(locGene(locGene ~= 0));
            for k = locEnz(:).'
                ec.rxnEnzMat(nextIndex,k) = ec.rxnEnzMat(nextIndex,k) + 1;%should be subunit stoichoimetry
            end
            nextIndex = nextIndex + 1;
        end
    end
end

%9: Add proteins as pseudometabolites
if ~geckoLight
    [proteinMets.mets, uniprotSortId] = unique(ec.enzymes);
    proteinMets.mets         = strcat('prot_',proteinMets.mets);
    proteinMets.metNames     = proteinMets.mets;
    proteinMets.compartments = compartmentID;
    if isfield(model,'metMiriams')
        proteinMets.metMiriams   = repmat({struct('name',{{'sbo'}},'value',{{'SBO:0000252'}})},numel(proteinMets.mets),1);
    end
    if isfield(model,'metCharges')
        proteinMets.metCharges   = zeros(numel(proteinMets.mets),1);
    end
    proteinMets.metNotes     = repmat({'Enzyme-usage pseudometabolite'},numel(proteinMets.mets),1);
    model = addMets(model,proteinMets);
end

%10: Add protein pool pseudometabolite
pool.mets         = 'prot_pool';
pool.metNames     = pool.mets;
pool.compartments = compartmentID;
pool.metNotes     = 'Enzyme-usage protein pool';
model = addMets(model,pool);

%11: Add protein usage reactions.
% Match the model's own subSystems convention (a cell array of chars, or a
% cell array of cell arrays of chars -- RAVEN's checkModelStruct requires
% the whole field to be consistently one or the other) rather than always
% assuming one shape: mixing the two here is what left new ecModels unable
% to be saved once RAVEN's own reconciliation in addRxns stopped papering
% over the mismatch.
if isfield(model,'subSystems') && ~isempty(model.subSystems) && ...
        ~any(cellfun(@iscell,model.subSystems))
    protUsageSubSystem = {'Protein usage'};
else
    protUsageSubSystem = {{'Protein usage'}};
end
if ~geckoLight
    rxnNum                    = numel(proteinMets.mets);
    usageRxns.rxns            = strcat('usage_',proteinMets.mets);
    usageRxns.rxnNames        = usageRxns.rxns;
    usageRxns.mets            = cell(rxnNum,1);
    usageRxns.stoichCoeffs    = cell(rxnNum,1);
    for i=1:numel(usageRxns.mets)
        usageRxns.mets{i}         = {proteinMets.mets{i}, 'prot_pool'};
        usageRxns.stoichCoeffs{i} = [1,-1];
    end
    usageRxns.lb              = zeros(rxnNum,1);
    usageRxns.ub              = zeros(rxnNum,1) + 1000;
    usageRxns.rev             = ones(rxnNum,1);
    usageRxns.grRules         = strrep(ec.genes(uniprotSortId),';',' or ');
    if isfield(model,'subSystems')
        usageRxns.subSystems  = repmat(protUsageSubSystem, rxnNum, 1);
    end
    model = addRxns(model,usageRxns);
end

%12: Add protein pool reaction (forward: -> prot_pool; UB set by setProtPoolSize)
poolRxn.rxns            = 'prot_pool_exchange';
poolRxn.rxnNames        = poolRxn.rxns;
poolRxn.mets            = {'prot_pool'};
poolRxn.stoichCoeffs    = {1};
poolRxn.lb              = 0;
poolRxn.ub              = 1000;
poolRxn.rev             = 1;
if isfield(model,'subSystems')
    poolRxn.subSystems  = protUsageSubSystem;
end
model = addRxns(model,poolRxn);

model.ec=ec;
end
