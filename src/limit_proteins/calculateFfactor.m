function f = calculateFfactor(model, varargin)
% calculateFfactor  Compute the f factor for an ecModel.
%
% Computes the f factor, as a proxy to the mass fraction of proteins
% accounted for in an ecModel out of the total protein content in cells.
%
% Parameters
% ----------
% model : struct
%     an ecModel (with ecModel.ec structure).
%
% Name-Value Arguments
% --------------------
% protData : struct
%     structure with proteome data, from loadProtData (by default it instead
%     attempts to load data/paxDB.tsv). With several samples, the abundance
%     of a protein is averaged over the samples in which it is measured. A
%     row of paxDB.tsv with fewer than three columns, or with a level that is
%     not a number and not empty, NA, na or NaN, raises
%     calculateFfactor:invalidRow.
% enzymes : cell
%     list of enzymes (default model.ec.enzymes). An empty cell array {}
%     means no enzymes (f is 0); [] means the default.
% modelAdapter : ModelAdapter
%     a loaded model adapter (default: the current default model adapter).
%
% Returns
% -------
% f : double
%     f-factor.
%
% Examples
% --------
%     % optional arguments may be given positionally or as name-value pairs:
%     f = calculateFfactor(model);
%     f = calculateFfactor(model, 'enzymes', enzymes);
%
% See also
% --------
% loadProtData, fillEnzConcs

p = parseRAVENargs(varargin, { ...
    'protData',     []; ...
    'enzymes',      []; ...
    'modelAdapter', []});
protData     = p.protData;
enzymes      = p.enzymes;
modelAdapter = p.modelAdapter;

if isempty(modelAdapter)
    modelAdapter = ModelAdapterManager.getDefault();
    if isempty(modelAdapter)
        error('Either send in a modelAdapter or set the default model adapter in the ModelAdapterManager.')
    end
end
params = modelAdapter.getParameters();

if isnumeric(enzymes) && isempty(enzymes)
    enzymes = model.ec.enzymes;
end

% Gather proteome data in protData structure
if isempty(protData)
    if exist(fullfile(params.path,'data','paxDB.tsv'),'file')
        protData = fullfile(params.path,'data','paxDB.tsv');
    else
        printOrange('WARNING: No proteomics data is provided or can be found. Default f value of 0.5 is returned.\n');
        f = 0.5;
        return
    end
end

if ischar(protData) && endsWith(protData,'paxDB.tsv')
    % Gather Uniprot database for finding MW. Only needed here, to map paxDB.tsv's gene
    % identifiers onto UniProt IDs and molecular weights --- a protData struct supplied by
    % the caller already has UniProt IDs and needs no lookup, so this stays inside the
    % branch that actually uses it rather than running (and potentially downloading or
    % reading UniProt data) on every call.
    uniprotDB = loadDatabases('uniprot', modelAdapter);
    uniprotDB = uniprotDB.uniprot;

    [genes, level] = readPaxDB(protData);
    %Remove internal geneIDs modifiers
    genes       = regexprep(genes,'^\d+\.','');
    [a,b]       = ismember(genes,uniprotDB.genes);
    uniprot     = uniprotDB.ID(b(a));
    level(~a)   = [];
    clear protData
    protData.uniprotIDs = uniprot;
    protData.level   = level;
    % Get MW and abundance (unit does not matter, f is fraction)
    [~,idx] = ismember(protData.uniprotIDs,uniprotDB.ID);
    protData.MW = uniprotDB.MW(idx);
    protData.abundances = protData.level .* protData.MW;
end

avgAbundances = mean(protData.abundances,2,'omitnan');
totalProt = sum(avgAbundances,'omitnan');

% Get enzymes in model
enzymesInModel = ismember(protData.uniprotIDs,enzymes);
totalEnz = sum(avgAbundances(enzymesInModel),'omitnan');

f = totalEnz/totalProt;
end

function [genes, level] = readPaxDB(file)
% Second and third column of a paxDB file, without its header lines (#)
text = regexprep(fileread(file), ['^' char(65279)], ''); % byte order mark
lines = regexp(text, '\r\n|\n|\r', 'split')';
lineNr = find(~cellfun(@(x) isempty(strtrim(x)), lines) & ~startsWith(lines, {'#', '"#'}));
genes = cell(numel(lineNr), 1);
level = nan(numel(lineNr), 1);
for i = 1:numel(lineNr)
    cells = strtrim(strsplit(lines{lineNr(i)}, '\t', 'CollapseDelimiters', false));
    valid = numel(cells) >= 3;
    if valid
        genes{i} = cells{2};
        level(i) = str2double(cells{3});
        valid = ~contains(cells{3}, ',') && isreal(level(i)) && ...
            (~isnan(level(i)) || any(strcmpi(cells{3}, {'', 'NA', 'NaN'})));
    end
    if ~valid
        error('calculateFfactor:invalidRow', ['Line %d of %s, ''%s'', does not have three ' ...
            'columns with a number in the third. A decimal comma is not accepted.'], ...
            lineNr(i), file, lines{lineNr(i)})
    end
end
end
