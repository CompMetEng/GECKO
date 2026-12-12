function flags = flagTunedKcats(model, tunedKcats, varargin)
% flagTunedKcats  Flag tuned kcats that lie far above all the kcats known for the reaction.
%
% Compares the tuned kcat of each reaction with two references: the highest
% kcat that any source file of the project gives for the reaction (see
% kcatEvidence), and the highest BRENDA measurement of the reaction's EC
% number (see ecTreeMeasurements). The measurements of the full EC number
% are used when there are at least minMeasurements of them, and otherwise
% those of its 3-digit class. The larger of the two references is the
% reference kcat. A tuned kcat that is at least foldAbove times the
% reference kcat is flagged: no source and no measurement of the enzyme's
% EC number supports a value that high, which makes the reaction a candidate
% for a closer look, for example of its EC number, substrate or enzyme
% assignment. Tuned kcats below the reference are not flagged.
%
% Parameters
% ----------
% model : struct
%     the ecModel that sensitivityTuning returned.
% tunedKcats : struct
%     the tuned kcats that sensitivityTuning returned.
%
% Name-Value Arguments
% --------------------
% foldAbove : double
%     flag a tuned kcat that is at least this many times the reference kcat
%     (default 10).
% minMeasurements : double
%     the least number of measurements of the full EC number that are used
%     as the reference; fewer fall back to the 3-digit class (default 5).
% measurements : struct
%     BRENDA measurement table (default: loadBrendaMeasurements).
% modelAdapter : ModelAdapter
%     a loaded model adapter (default: the current default model adapter).
%
% Returns
% -------
% flags : table
%     one row per tuned reaction, with the variables ecRxn, kcat (tuned),
%     prior (the kcat before tuning), maxSource (the highest kcat of any
%     source file, NaN without one), maxMeasured (the highest BRENDA
%     measurement used), measuredLevel (4 for the full EC number, 3 for its
%     class, 0 without measurements), nMeasured (their number), reference
%     (the larger of maxSource and maxMeasured, NaN without evidence), fold
%     (kcat divided by reference) and flagged (fold >= foldAbove). The rows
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

checkOptions(varargin, {'foldAbove','minMeasurements','measurements','modelAdapter'}, 'flagTunedKcats');
p = parseRAVENargs(varargin, { ...
    'foldAbove',       10; ...
    'minMeasurements', 5; ...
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

[evidence, summary, rows] = kcatEvidence(model, 'tunedKcats', tunedKcats, 'modelAdapter', modelAdapter);
nRows = numel(rows);
maxSource = nan(nRows, 1);
if ~isempty(evidence)
    [inRows, at] = ismember(evidence.ecRxn, summary.ecRxn);
    maxSource = accumarray(at(inRows), evidence.kcat(inRows), [nRows 1], @max, NaN);
end

dist = ecTreeMeasurements(model, 'rxns', rows, 'measurements', p.measurements, 'modelAdapter', modelAdapter);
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
flagged = fold >= p.foldAbove;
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
