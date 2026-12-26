function model = getECfromDatabase(model, varargin)
% getECfromDatabase  Populate model.ec.eccodes from UniProt and KEGG databases.
%
% Populates the model.ec.eccodes field with enzyme codes that are extracted
% from UniProt and KEGG databases, as assigned to the proteins that catalyze
% the specific reactions.
%
% Parameters
% ----------
% model : struct
%     an ecModel (with ecModel.ec structure).
%
% Name-Value Arguments
% --------------------
% ecRxns : logical
%     of length model.ec.rxns that specifies which model.ec.eccodes entries
%     should be queried. Existing values in model.ec.eccodes will be wiped.
%     Entries that are indicated by false will be kept and not modified by
%     this function, and are not searched for multiplicities. An empty
%     logical array selects no entry, and the model is returned unchanged.
%     When ecRxns is omitted or [], all model.ec.eccodes entries are
%     populated by this function.
% action : char
%     response action if multiple proteins with different EC numbers are
%     found for a given gene in a metabolic reaction (default 'display'):
%
%     - 'display' gives a warning that lists all found multiplicities and
%       uses the protein with the lowest index in the database.
%     - 'ignore' ignores multiplicities and uses the protein with the
%       lowest index in the database.
%
%     Any other action raises getECfromDatabase:unsupportedAction.
% modelAdapter : ModelAdapter
%     a loaded model adapter (default: the current default model adapter).
% Returns
% -------
% model : struct
%     ecModel with populated model.ec.eccodes.
%
% Notes
% -----
% The EC numbers of an enzyme are looked up with all the genes of its entry in
% model.ec.genes (for example 'G1;G2'), and every distinct EC number is
% listed once.
%
% Examples
% --------
%     % optional arguments may be given positionally or as name-value pairs:
%     model = getECfromDatabase(model, ecRxns, action, modelAdapter);
%     model = getECfromDatabase(model, 'action', 'ignore');
%
% See also
% --------
% getECfromGEM, findECInDB, loadDatabases

p = parseRAVENargs(varargin, { ...
    'ecRxns',       []; ...
    'action',       'display'; ...
    'modelAdapter', []});
ecRxns       = p.ecRxns;
action       = p.action;
modelAdapter = p.modelAdapter;

if ~(ischar(action) && any(strcmpi(action,{'display','ignore'})))
    error('getECfromDatabase:unsupportedAction', ...
        'action must be ''display'' or ''ignore''.')
end

if isempty(modelAdapter)
    modelAdapter = ModelAdapterManager.getDefault();
    if isempty(modelAdapter)
        error('Either send in a modelAdapter or set the default model adapter in the ModelAdapterManager.')
    end
end
params = modelAdapter.getParameters();

if islogical(ecRxns) && isempty(ecRxns)
    return
end

rxnEnzMat = model.ec.rxnEnzMat;
% An enzyme with several genes (an entry such as 'G1;G2') is looked up with
% all of its genes
[ecGenes,ecGenesEnz] = splitEcGenes(model.ec.genes);
genes = modelAdapter.getUniprotCompatibleGenes(ecGenes);
keggGenes = modelAdapter.getKeggCompatibleGenes(ecGenes);
genesOfEnz = accumarray(ecGenesEnz,(1:numel(ecGenesEnz)).',[numel(model.ec.genes) 1],@(x) {x});

data    = loadDatabases('both', modelAdapter);
uniprot = data.uniprot;
kegg    = data.kegg;

modelGenes = modelAdapter.getUniprotIDsFromTable(model.genes);
DBgenesUniprot  = data.uniprot.genes;
if ~isequal(modelGenes,model.genes)
    % Each kept entry is named by all the model genes that the table maps
    % to it, one per column, so that several genes can share one entry.
    [Lia,Locb] = ismember(modelGenes,uniprot.ID);
    keepEntry = unique(Locb(Lia));
    [~,keptRow] = ismember(Locb(Lia),keepEntry);
    mappedGenes = model.genes(Lia);
    namesPerEntry = repmat({''},numel(keepEntry),1);
    nameCount = zeros(numel(keepEntry),1);
    for k = 1:numel(mappedGenes)
        nameCount(keptRow(k)) = nameCount(keptRow(k)) + 1;
        namesPerEntry{keptRow(k),nameCount(keptRow(k))} = mappedGenes{k};
    end
    DBgenesUniprot = [namesPerEntry, DBgenesUniprot(keepEntry,2:end)];
else
    keepEntry = true(numel(DBgenesUniprot),1);
end
DBecNumUniprot  = data.uniprot.eccodes(keepEntry);
DBMWUniprot     = data.uniprot.MW(keepEntry);
%Build an index from gene to prot for faster processing later
[geneIndexUniprot,geneHashMapUniprot] = hashGeneToProt(DBgenesUniprot);

if ~isempty(kegg)
    DBgenesKEGG     = data.kegg.genes;
    DBecNumKEGG     = data.kegg.eccodes;
    DBMWKEGG        = data.kegg.MW;
    [geneIndexKEGG,geneHashMapKEGG]       = hashGeneToProt(DBgenesKEGG);
end
n = size(rxnEnzMat,1);

eccodes   = cell(n,1);
eccodes(:)= {''};
conflicts = cell(1,4);

rxnEnzMat = logical(rxnEnzMat);
if isempty(ecRxns)
    selectedIdx = (1:n).';
else
    selectedIdx = find(logical(ecRxns(:)));
end
PB = progressReport(numel(selectedIdx), 'Assigning EC numbers from database');
for i = selectedIdx.'
    PB.count;
    geneRows = vertcat(genesOfEnz{find(rxnEnzMat(i,:))});
    gns = genes(geneRows);
    keggGns = keggGenes(geneRows);
    if ~isempty(gns)
        %Find match in Uniprot:
        [new_EC,multGenes] = findECInDB(gns,DBecNumUniprot,DBMWUniprot,geneIndexUniprot,geneHashMapUniprot);
        if ~isempty(new_EC)
            DBase    = 'uniprot';
            if ~isempty(multGenes{1})
                multGenes{3} = DBase;
            end
        end
        if ~isempty(kegg) && (isempty(new_EC) || endsWith(new_EC,'-'))
            %Find match in KEGG
            [new_EC_kegg,multGenesKEGG] = findECInDB(keggGns,DBecNumKEGG,DBMWKEGG,geneIndexKEGG,geneHashMapKEGG);
            if ~isempty(new_EC_kegg)
                DBase    = 'kegg';
                multGenes = multGenesKEGG;
                if ~isempty(multGenes{1})
                    multGenes{3} = DBase;
                end
                new_EC=new_EC_kegg;
            end
        end
        eccodes{i} = new_EC;

        if ~isempty(multGenes{1})
            %Rxn index
            conflicts{1} = [conflicts{1};i];
            %Gene IDs
            conflicts{2} = [conflicts{2};multGenes{1}];
            %Indexes in DB
            conflicts{3} = [conflicts{3};multGenes{2}];
            %DB name
            conflicts{4} = [conflicts{4};{multGenes{3}}];
        end
    end
end

%Display error message with the multiple gene-protein matches found
if strcmpi(action,'display') && ~isempty(conflicts{1})
    displayErrorMessage(conflicts,uniprot,kegg)
end

if isempty(ecRxns) || all(ecRxns)
    model.ec.eccodes = eccodes;
else
    if ~isfield(model.ec,'eccodes')
        model.ec.eccodes(1:numel(model.ec.rxns),1) = {''};
    end
    model.ec.eccodes(ecRxns) = eccodes(ecRxns);
end

function displayErrorMessage(conflicts,uniprot,kegg)
STR = ['\n ' num2str(length(conflicts{1})) ' genes with multiple associated proteins were found, please'];
STR = [STR, ' revise case by case in the uniprot and kegg files:\n\n'];
for i=1:length(conflicts{1})
    if strcmpi(conflicts{4}{i},'uniprot')
        DB = uniprot.ID;
    else
        DB = kegg.uniprot;
    end
    proteins = DB(conflicts{3}{i});
    STR = [STR, '- gene: ' conflicts{2}{i} '  Proteins: ' strjoin(proteins) '\n'];
end
STR = [STR, '\nIf a wrongly annotated case was found then call the '];
STR = [STR, 'getECfromDatabase.m function again with the option action'];
STR = [STR, ' = ignore\n\n'];
STR = [STR, 'The protein with the lowest index in the database was used for each of them.\n'];
warning('getECfromDatabase:conflicts', '%s', sprintf(STR))
end

function [geneIndex,geneHashMap]=hashGeneToProt(proteinDB)

[x,y] = size(proteinDB);
genesForIndex = reshape(proteinDB, x*y, 1);
genesForIndex = genesForIndex(~cellfun(@isempty, genesForIndex));
genesForIndex = unique(genesForIndex);
geneIndex = cell(length(genesForIndex),1);
geneHashMap = containers.Map(genesForIndex,1:length(genesForIndex));
protIndices = 1:length(proteinDB(:,1));
for i = 1:y
    tmp1 = proteinDB(:,i);
    sel = ~cellfun(@isempty, tmp1);
    indices = cell2mat(values(geneHashMap,tmp1(sel)));
    protIndicesSel = protIndices(sel);
    for j = 1:length(indices)
        geneIndex{indices(j)} = [geneIndex{indices(j)};protIndicesSel(j)];
    end
end
end
end
