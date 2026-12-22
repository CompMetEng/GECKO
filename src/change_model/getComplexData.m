function complexInfo = getComplexData(varargin)
% getComplexData  Download curated complex stochiometries from Complex Portal.
%
% Downloads curated complex stochiometries from the EMBL-EBI Complex Portal
% database. Writes data/ComplexPortal.json in the obj.params.path specified
% in the model adapter. Complexes whose information cannot be retrieved are
% left out, with the warning getComplexData:missingComplexes that lists them;
% a failing search request raises an error.
%
% Name-Value Arguments
% --------------------
% taxonomicID : double
%     taxonomic identifier for which complex data should be downloaded. Only
%     taxonomic identifiers allowed are those included on Complex Portal:
%     https://www.ebi.ac.uk/complexportal/complex/organisms. If empty, the
%     taxonomicID of the model adapter is used; if that is also empty, no
%     complex data is downloaded, the warning getComplexData:noTaxonomicID
%     is raised and complexInfo is empty. If 0 (zero), complex data from
%     all organisms in Complex Portal is downloaded.
% modelAdapter : ModelAdapter
%     a loaded model adapter (default: the current default model adapter).
%
% Returns
% -------
% complexInfo : struct
%     structure with data downloaded from Complex Portal (fields described
%     under Notes).
%
% Notes
% -----
% The complexInfo structure has the following fields:
%
% - complexID : id of the complex on Complex Portal.
% - name : name of the complex on Complex Portal.
% - species : organism containing the complex.
% - geneName : names of the genes in the complex.
% - protID : Uniprot IDs of the proteins in the complex.
% - stochiometry : the complex stochiometry given in the same order as the genes and proteins in geneName and protID.
% - defined : 0 if Complex Portal has no defined stochiometry, 1 if defined subunit stochiometry is given, 2 if complex consists of sub-complexes, whose subunit stochiometries are given.
%
% Examples
% --------
%     % optional arguments may be given positionally or as name-value pairs:
%     complexInfo = getComplexData(organism, modelAdapter);
%     complexInfo = getComplexData('taxonomicID', organism);
%
% See also
% --------
% applyComplexData, makeEcModel

p = parseRAVENargs(varargin, { ...
    'taxonomicID',  []; ...
    'modelAdapter', []});
taxonomicID  = p.taxonomicID;
modelAdapter = p.modelAdapter;

if isempty(modelAdapter)
    modelAdapter = ModelAdapterManager.getDefault();
    if isempty(modelAdapter)
        error('Either send in a modelAdapter or set the default model adapter in the ModelAdapterManager.')
    end
end

if isempty(taxonomicID)
    taxonomicID = modelAdapter.getParameters().complex.taxonomicID;
end

params = modelAdapter.params;
rowHeadings = {'complexID','name','species','geneName','protID','stochiometry','defined'};
if isempty(taxonomicID) % Can be empty when gathered from model adapter
    warning('getComplexData:noTaxonomicID', ...
        'No taxonomicID specified; no complex data is downloaded.')
    complexInfo = cell2struct(cell(0, numel(rowHeadings)), rowHeadings, 2);
    return
elseif taxonomicID == 0
    taxonomicID = [];
end

webOptions = weboptions('Timeout', 30);
try
    url1 = 'https://www.ebi.ac.uk/intact/complex-ws/search/*';
    if ~isempty(taxonomicID)
        url1 = [url1 '?facets=species&filters=species:("' num2str(taxonomicID) '")'];
    end
    data = webread(url1,webOptions);
catch ME
    if (strcmp(ME.identifier,'MATLAB:webservices:HTTP404StatusCodeError'))
        error('Cannot connect to the Complex Portal, perhaps the server is not responding');
    else
        rethrow(ME)
    end
end
if data.size == 0
    error('No data could be gathered from Complex Portal for the specified taxonomicID.')
end
complexData = cell(data.size,7);
failedIDs = {};

PB = progressReport(data.size, 'Retrieving information for complexes');
for i = 1:data.size
    PB.count;
    url2 = 'https://www.ebi.ac.uk/intact/complex-ws/complex/';
    complexID = data.elements(i,1).complexAC;
    try
        temp = webread([url2 complexID],webOptions);
    catch ME
        failedIDs{end+1,1} = complexID; %#ok<AGROW>
        temp = [];
    end

    if ~isempty(temp)
        complexData(i,1) = {temp.complexAc};
        complexData(i,2) = {temp.name};
        complexData(i,3) = {temp.species};

        idxIntType = find(strcmpi({temp.participants.interactorType}, 'protein'));

        % A complex with only ligands, nucleic acids or other participants
        % that are neither proteins nor complexes has nothing to use.
        if isempty(idxIntType) && ~any(contains(lower({temp.participants.interactorType}), 'complex'))
            complexData(i,4) = {cell(1,0)};
            complexData(i,5) = {cell(1,0)};
            complexData(i,6) = {zeros(1,0)};
            complexData(i,7) = {0};
            continue
        end

        % Some complex reported are 'stable complex', then, save the id
        % complex and but set the genes and protein to a empty string.
        if numel(idxIntType) > 0
            complexData(i,4) = {{temp.participants(idxIntType).name}};
            complexData(i,5) = {{temp.participants(idxIntType).identifier}};
        else
            complexData(i,4) = {{temp.participants.name}};
            complexData(i,5) = {{temp.participants.identifier}};
        end

        % Portal complex has two stochiometry values, a minimum and
        % maximum value. Only minimum will be store. In some cases,
        % some complex does not have stochiometry coefficient, then, it
        % will be fill with zeros
        if ~cellfun('isempty',{temp.participants.stochiometry})
            % For some reason, if there is only one protein in the complex
            % split function does nor return a cell nx2, instead is 2x1,
            % then assign an incorrect stochiometry
            switch numel(idxIntType)
                case 0 % Contains complexes
                    stochiometry = split({temp.participants.stochiometry}.', ',');
                    complexData(i,7) = {2};
                case 1 % Contains one protein
                    stochiometry = split({temp.participants(idxIntType).stochiometry}.', ',').';
                    complexData(i,7) = {1};
                otherwise
                    stochiometry = split({temp.participants(idxIntType).stochiometry}.', ',');
                    complexData(i,7) = {1};
            end
            values = str2double(erase(stochiometry(:,1),"minValue: ")).';
            complexData(i,6) = {values};
        else
            complexData(i,6) = {repelem(0,numel(complexData{i,4}))};
            complexData(i,7) = {0};
        end
    end
end
fprintf('\n');

% Complexes whose information could not be retrieved are left out
noData = cellfun(@isempty,complexData(:,1));
if any(noData)
    warning('getComplexData:missingComplexes', ...
        'The information of %d of %d complexes could not be retrieved, they are left out: %s', ...
        nnz(noData), numel(noData), strjoin(failedIDs,', '))
    complexData(noData,:) = [];
end

% Expand complexes of complexes
complexComplex = find([complexData{:,7}]==2);
if ~isempty(complexComplex)
    for i=1:numel(complexComplex)
        subComplex    = complexData{complexComplex(i),5};
        subComplexS   = complexData{complexComplex(i),6};
        % Take the sub-complexes in the order of the participants; a
        % sub-complex that is not in the data is left out.
        [inData,subComplexIdx] = ismember(subComplex,complexData(:,1));
        allGenes = {};
        allProts = {};
        allStoch = [];
        for j=find(inData(:)).'
            allGenes = [allGenes, complexData{subComplexIdx(j),4}]; %#ok<AGROW>
            allProts = [allProts, complexData{subComplexIdx(j),5}]; %#ok<AGROW>
            allStoch = [allStoch, complexData{subComplexIdx(j),6}(:).'*subComplexS(j)]; %#ok<AGROW>
        end
        if isempty(allGenes)
            allStoch = zeros(0,1);
        else
            [allGenes,ia,ic] = unique(allGenes,'stable');
            allProts = allProts(ia);
            allStoch = splitapply(@sum, allStoch', ic);
        end
        complexData{complexComplex(i),4} = allGenes;
        complexData{complexComplex(i),5} = allProts;
        complexData{complexComplex(i),6} = allStoch;
    end
end

complexInfo = cell2struct(complexData, rowHeadings, 2);

% Convert to a JSON file
jsontxt = jsonencode(cell2table(complexData, 'VariableNames', rowHeadings));
% Write to a JSON file
fid = fopen(fullfile(params.path,'data','ComplexPortal.json'), 'w');
fprintf(fid, '%s', jsontxt);
fclose(fid);
fprintf('Model-specific ComplexPortal database stored at %s\n',fullfile(params.path,'data','ComplexPortal.json'));
end
