function flags = flagTunedKcats(model, tunedKcats, varargin)
% flagTunedKcats  Flag tuned kcats that lie far above all the kcats known for the reaction.
%
% Compares the tuned kcat of each reaction with two references: the highest
% kcat that any source file of the project gives for the reaction (see
% kcatEvidence), and the highest BRENDA measurement of the reaction's EC
% number (see ecTreeMeasurements). The measurements of the full EC number
% are used when there are at least minMeasurements of them, and otherwise
% those of its 3-digit class. The larger of the two references is the
% reference kcat. A tuned kcat that is more than foldAbove times the
% reference kcat is flagged: no source and no measurement of the enzyme's
% EC number supports a value that high, which makes the reaction a candidate
% for a closer look, for example of its EC number, substrate or enzyme
% assignment. A kcat that sensitivityTuning raised once, by the default
% fold change of 10, from the highest known kcat is exactly foldAbove times
% the reference and is not flagged; a second step is. Without a BRENDA
% measurement table, the reference is the highest source kcat. A source file
% that holds the tuned kcat itself raises the reference to it; leave such a
% file out with sources.
%
% Parameters
% ----------
% model : struct
%     the ecModel that sensitivityTuning returned; its current kcats are the
%     tuned kcats.
% tunedKcats : struct
%     the tuned kcats that sensitivityTuning returned.
%
% Name-Value Arguments
% --------------------
% foldAbove : double
%     flag a tuned kcat that is more than this many times the reference kcat
%     (default 10).
% minMeasurements : double
%     the least number of measurements of the full EC number that are used
%     as the reference; fewer fall back to the 3-digit class (default 5).
% sources : cell
%     names of the source files in data/kcats that give the source reference
%     (default: all files, see kcatEvidence).
% measurements : struct
%     BRENDA measurement table (default: loadBrendaMeasurements; without the
%     file, only the sources give the reference).
% modelAdapter : ModelAdapter
%     a loaded model adapter (default: the current default model adapter).
%
% Returns
% -------
% flags : table
%     one row per model.ec row of the tuned reactions, with the variables ecRxn, kcat (tuned),
%     prior (the kcat before tuning), maxSource (the highest kcat of any
%     source file, NaN without one), maxMeasured (the highest BRENDA
%     measurement used), measuredLevel (4 for the full EC number, 3 for its
%     class, 0 without measurements), nMeasured (their number), reference
%     (the larger of maxSource and maxMeasured, NaN without evidence), fold
%     (kcat divided by reference) and flagged (fold > foldAbove). The rows
%     are sorted by decreasing fold; reactions without evidence come last.
%
% Examples
% --------
%     [model, tunedKcats] = sensitivityTuning(model);
%     flags = flagTunedKcats(model, tunedKcats);
%     flags(flags.flagged, :)
%
% See also
% --------
% sensitivityTuning, kcatEvidence, ecTreeMeasurements

checkOptions(varargin, {'foldAbove','minMeasurements','sources','measurements','modelAdapter'}, 'flagTunedKcats');
p = parseRAVENargs(varargin, { ...
    'foldAbove',       10; ...
    'minMeasurements', 5; ...
    'sources',         []; ...
    'measurements',    []; ...
    'modelAdapter',    []});
modelAdapter = p.modelAdapter;
if isempty(modelAdapter)
    modelAdapter = ModelAdapterManager.getDefault();
    if isempty(modelAdapter)
        error('Either send in a modelAdapter or set the default model adapter in the ModelAdapterManager.')
    end
end
if ~(isnumeric(p.foldAbove) && isscalar(p.foldAbove) && p.foldAbove > 0)
    error('flagTunedKcats:foldAbove', 'foldAbove must be a positive number.')
end

evidenceArgs = {'tunedKcats', tunedKcats, 'modelAdapter', modelAdapter};
if ~isempty(p.sources) || iscell(p.sources)
    evidenceArgs = [evidenceArgs, {'sources', p.sources}];
end
[evidence, summary, rows] = kcatEvidence(model, evidenceArgs{:});
nRows = numel(rows);
maxSource = nan(nRows, 1);
if ~isempty(evidence)
    [inRows, at] = ismember(evidence.ecRxn, summary.ecRxn);
    maxSource = accumarray(at(inRows), evidence.kcat(inRows), [nRows 1], @max, NaN);
end

m = p.measurements;
if isempty(m) && ~isempty(rows)
    try
        m = loadBrendaMeasurements('modelAdapter', modelAdapter);
    catch err
        if ~strcmp(err.identifier, 'loadBrendaMeasurements:missing')
            rethrow(err)
        end
        printOrange('No BRENDA measurement table; the tuned kcats are compared with the source kcats only.\n');
        m = struct('ec', {cell(0, 1)}, 'kcat', zeros(0, 1), 'log10kcat', zeros(0, 1));
    end
end
dist = ecTreeMeasurements(model, 'rxns', rows, 'measurements', m, 'modelAdapter', modelAdapter);
useFull = dist.n4 >= p.minMeasurements;
useClass = ~useFull & dist.n3 > 0;
maxMeasured = nan(nRows, 1);
maxMeasured(useFull) = dist.max4(useFull);
maxMeasured(useClass) = dist.max3(useClass);
measuredLevel = zeros(nRows, 1);
measuredLevel(useFull) = 4;
measuredLevel(useClass) = 3;
nMeasured = zeros(nRows, 1);
nMeasured(useFull) = dist.n4(useFull);
nMeasured(useClass) = dist.n3(useClass);

reference = max([maxSource, maxMeasured], [], 2, 'omitnan');
reference(isnan(maxSource) & isnan(maxMeasured)) = NaN;
fold = summary.kcat ./ reference;
flagged = fold > p.foldAbove * (1 + 1e-9);
flags = table(summary.ecRxn, summary.kcat, summary.prior, maxSource, maxMeasured, measuredLevel, ...
    nMeasured, reference, fold, flagged, 'VariableNames', {'ecRxn', 'kcat', 'prior', 'maxSource', ...
    'maxMeasured', 'measuredLevel', 'nMeasured', 'reference', 'fold', 'flagged'});
[~, order] = sort(fold, 'descend', 'MissingPlacement', 'last');
flags = flags(order, :);
end

function checkOptions(args, names, functionName)
% Options are name-value pairs with known names, so a misspelled option is
% an error instead of being taken as a positional argument.
id = [functionName ':arguments'];
given = args(1:2:end);
if mod(numel(args), 2) ~= 0 || ~all(cellfun(@(x) ischar(x) || (isstring(x) && isscalar(x)), given))
    error(id, 'Options of %s are name-value pairs. Options: %s.', functionName, strjoin(names, ', '))
end
unknown = setdiff(cellfun(@char, given, 'UniformOutput', false), names);
if ~isempty(unknown)
    error(id, 'Unknown option of %s: %s. Options: %s.', functionName, strjoin(unknown, ', '), ...
        strjoin(names, ', '))
end
end
