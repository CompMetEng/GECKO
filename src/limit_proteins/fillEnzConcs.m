function model = fillEnzConcs(model, protData, varargin)
% fillEnzConcs  Populate model.ec.concs from proteome data.
%
% Uses the protein concentrations from protData to fill model.ec.concs.
% Protein levels should be provided in mg/gDCW. If no data is provided for a
% particular protein, its level is NaN. Existing entries in model.ec.concs
% are overwritten.
%
% Parameters
% ----------
% model : struct
%     an ecModel (with ecModel.ec structure).
% protData : struct
%     structure with proteome data, from loadProtData, with the fields:
%
%     - uniprotIDs : cell array with Uniprot IDs matching protData.abundances.
%     - abundances : matrix of proteomics data.
%
% Name-Value Arguments
% --------------------
% dataCol : double
%     number indicating the column in protData.abundances that contains the
%     relevant protein concentrations. protData may contain data from
%     multiple conditions/samples/experiments, each with their own column in
%     protData.abundances (default 1).
%
% Returns
% -------
% model : struct
%     an ecModel where model.ec.concs is populated with protein
%     concentrations.
%
% Notes
% -----
% A negative abundance of a protein that is an enzyme of the model is
% contradictory data and raises the error fillEnzConcs:negativeAbundance.
%
% A Uniprot ID that occurs in several rows of protData takes the value of
% the last row that has a value: a NaN never replaces a measured value. When
% the measured values of one ID differ, the warning fillEnzConcs:differentValues
% names the ID.
%
% The warning fillEnzConcs:noMatch is given when no protein with a value in
% protData is an enzyme of the model, for example because its IDs have an
% isoform suffix (P12345-2) or are gene names. All of model.ec.concs is then NaN.
%
% A NaN entry in model.ec.concs means that the protein was not measured, and
% the usage of the enzyme draws from the protein pool. An entry of 0 means
% that the protein was measured as absent, and constrainEnzConcs limits the
% usage of the enzyme to 0. loadProtData returns a measured 0 only with the
% option zerosAsMeasured.
%
% To also constrain the model with the content of model.ec.concs, you should
% run constrainEnzConcs.
%
% Examples
% --------
%     % optional arguments may be given positionally or as name-value pairs:
%     model = fillEnzConcs(model, protData);
%     model = fillEnzConcs(model, protData, 'dataCol', 2);
%
% See also
% --------
% constrainEnzConcs, loadProtData

p = parseRAVENargs(varargin, { ...
    'dataCol', 1});
dataCol = p.dataCol;
if isempty(dataCol); dataCol = 1; end

uniprotIDs = protData.uniprotIDs;
abundances = protData.abundances(:,dataCol);

%Redefine an empty model.ec.concs vector
model.ec.concs=nan(numel(model.ec.enzymes),1);

[a,b] = ismember(uniprotIDs, model.ec.enzymes);
if any(abundances(a) < 0)
    error('fillEnzConcs:negativeAbundance', ...
        'protData has a negative abundance for %s.', ...
        strjoin(uniprotIDs(a & abundances < 0), ', '))
end
% A row without a value never replaces a measured one
rows = find(a & ~isnan(abundances));
if isempty(rows) && ~isempty(uniprotIDs)
    warning('fillEnzConcs:noMatch', ['None of the %d proteins in protData is an enzyme of the ' ...
        'model with a measured value, so all of model.ec.concs is NaN. The protein IDs ' ...
        '(first: %s) must be those in model.ec.enzymes (first: %s).'], numel(uniprotIDs), ...
        uniprotIDs{1}, strjoin(model.ec.enzymes(1:min(1,end)), ''))
elseif ~isempty(rows)
    [~, ~, group] = unique(b(rows));
    lowest  = accumarray(group, abundances(rows), [], @min);
    highest = accumarray(group, abundances(rows), [], @max);
    if any(lowest ~= highest)
        [~, first] = unique(group);
        differs = uniprotIDs(rows(first(lowest ~= highest)));
        warning('fillEnzConcs:differentValues', ['protData has different measured values for %s; ' ...
            'the last row of each is used.'], strjoin(differs, ', '))
    end
end
model.ec.concs(b(rows)) = abundances(rows);
end
