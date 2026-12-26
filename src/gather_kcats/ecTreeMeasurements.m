function [summary, measurements] = ecTreeMeasurements(model, varargin)
% ecTreeMeasurements  Show the BRENDA measurements behind the EC-tree estimate of reactions.
%
% For each selected model.ec reaction, takes the EC number that the EC-tree
% estimate uses (the one with most measurements; see ecTreeEstimate) and
% collects the wild-type BRENDA measurements at three levels: the full EC
% number (level 4), its 3-digit class (level 3) and its 2-digit class
% (level 2). Each class level contains the measurements of the deeper levels.
% The selected BRENDA kcat of the reaction is placed in each of these
% distributions. It is the highest value of the brenda source rows of the
% reaction with origin 1 and no EC wildcards (the organism's own value on
% the reaction's substrate, see kcatsFromBrenda), read from data/kcats. It
% can differ from the kcat in the model when a preset aggregates by the
% median or another source takes precedence. A reaction without such a row,
% or a project without the brenda source file, has no selected BRENDA kcat
% and its brenda variables are NaN.
%
% To judge how representative the selected BRENDA kcat is, the summary also
% gives the EC code it was found under, the substrates of the reaction in the
% model, and the measurements of the measurement table with the same EC
% number and one of the same substrates (names compared without case): their
% number, organisms, median and maximum, and whether the selected kcat equals
% the median or the maximum. The measurements come from all organisms, while
% a selected BRENDA kcat is the value of the model organism, and it is divided
% by the stoichiometric coefficient of its substrate, so the selected kcat
% need not equal any of them. A BRENDA row with several substrates or EC
% codes (separated by ';') is matched on each of them. The substrate names of
% the measurement table and of the BRENDA source file are compared as text, so
% a synonym is not matched and gives no supporting measurements.
%
% Without a reaction selection, the summary covers all model.ec reactions,
% which gives a model-wide report; an empty rxns selects no reaction. The
% rows follow the order of model.ec.rxns, and a reaction named more than once
% gives one row. The long table of measurements is only built when it is
% requested as the second output; for a whole model it has one row per
% measurement and level for every reaction.
%
% Parameters
% ----------
% model : struct
%     an ecModel (with ecModel.ec structure), with EC numbers
%     (getECfromDatabase or getECfromGEM).
%
% Name-Value Arguments
% --------------------
% rxns : cell, char, double or logical
%     reactions to include: names of model.ec.rxns or conventional reaction
%     names (see getEcRxnKeys), or indices or a logical vector over
%     model.ec.rxns (default: all). A conventional name selects every
%     isozyme row of the reaction.
% k : double
%     shrinkage constant of the EC-tree estimate (default: [kcat_sources.ec_tree]
%     k of the model adapter, or 5).
% measurements : struct
%     BRENDA measurement table with the fields ec and log10kcat, and
%     optionally kcat, substrate, organism and uniprot (default:
%     loadBrendaMeasurements).
% brendaSource : char
%     name of the BRENDA source file in data/kcats (default 'brenda'). When
%     the file does not exist, the brenda variables are NaN.
% saveAs : char
%     path to write summary to as a tab-separated file (default: none).
% modelAdapter : ModelAdapter
%     a loaded model adapter (default: the current default model adapter).
%
% Returns
% -------
% summary : table
%     one row per selected reaction, with the variables ecRxn, ec (the EC
%     number used), depth (the deepest EC level with measurements), estimate
%     (the EC-tree kcat), brenda (the selected BRENDA kcat), brendaSubstrate,
%     rxnSubstrates (the substrates of the reaction in the model without the
%     protein metabolites, separated by '; '), brendaEc (the EC code of the selected BRENDA row), brendaSupportN
%     (number of measurements with that EC and substrate),
%     brendaSupportOrganisms (their organisms, separated by '; '),
%     brendaSupportMedian, brendaSupportMax (their kcats), brendaAggregate
%     ('median', 'max', 'median and max' or '' for which of these the selected
%     BRENDA kcat equals) and, for each level L in 4, 3 and 2: nL (number of measurements), minL,
%     q25L, medianL, q75L, maxL (kcats in 1/s) and brendaPercentileL (the
%     percentage of the level's measurements below the selected BRENDA kcat,
%     with ties counted half).
% measurements : table
%     one row per measurement and level, with the variables ecRxn, level,
%     ec, kcat, log10kcat, supportsSelected (true for a measurement counted in
%     brendaSupportN) and, when the measurement table has them, substrate,
%     organism and uniprot.
%
% Examples
% --------
%     summary = ecTreeMeasurements(ecModel, 'rxns', {'MAR03905'});
%     [summary, measurements] = ecTreeMeasurements(ecModel, 'rxns', {'MAR03905'});
%     ecTreeMeasurements(ecModel, 'saveAs', 'output/ecTreeDistribution.tsv');
%
% See also
% --------
% ecTreeEstimate, kcatsFromECTree, kcatEvidence, plotKcatDistribution

checkOptions(varargin, {'rxns','k','measurements','brendaSource','saveAs','modelAdapter'}, 'ecTreeMeasurements');
p = parseRAVENargs(varargin, { ...
    'rxns',         []; ...
    'k',            []; ...
    'measurements', []; ...
    'brendaSource', 'brenda'; ...
    'saveAs',       ''; ...
    'modelAdapter', []});
modelAdapter = p.modelAdapter;
if isempty(modelAdapter)
    modelAdapter = ModelAdapterManager.getDefault();
    if isempty(modelAdapter)
        error('Either send in a modelAdapter or set the default model adapter in the ModelAdapterManager.')
    end
end
if ~isfield(model.ec, 'eccodes')
    error('No EC codes defined in model.ec.eccodes. First run getECfromGEM() and/or getECfromDatabase().')
end
k = p.k;
if isempty(k)
    k = 5;
    config = kcatAssignmentConfig(modelAdapter.params);
    if isfield(config.sources, 'ec_tree') && isfield(config.sources.ec_tree, 'k')
        k = double(config.sources.ec_tree.k);
    end
end

rows = selectRows(model, p.rxns, any(strcmp(cellfun(@char, varargin(1:2:end), 'UniformOutput', false), 'rxns')));
nRows = numel(rows);
m = p.measurements;
if isempty(m)
    if nRows > 0
        m = loadBrendaMeasurements('modelAdapter', modelAdapter);
    else
        m = struct('ec', {cell(0, 1)}, 'kcat', zeros(0, 1), 'log10kcat', zeros(0, 1));
    end
end
if ~isfield(m, 'kcat')
    m.kcat = 10 .^ m.log10kcat;
end
eccodes = model.ec.eccodes(rows);
eccodes(cellfun(@(e) ~ischar(e) && ~isstring(e), eccodes)) = {''};
[values, ~, depth, ecUsed] = ecTreeEstimate(eccodes(:), m, k);
estimate = 10 .^ values;
estimate(depth == 0) = NaN;

[brenda, brendaSubstrate, brendaEc] = selectedBrenda(model, rows, p.brendaSource, modelAdapter);
[support, supportN, supportOrganisms, supportMedian, supportMax, aggregate] = ...
    supportingMeasurements(m, brenda, brendaSubstrate, brendaEc);

levels = [4 3 2];
summary = table(reshape(model.ec.rxns(rows), [], 1), ecUsed(:), depth, estimate, brenda, ...
    brendaSubstrate, reactionSubstrates(model, model.ec.rxns(rows)), brendaEc, supportN, supportOrganisms, ...
    supportMedian, supportMax, aggregate, 'VariableNames', {'ecRxn', 'ec', 'depth', 'estimate', 'brenda', ...
    'brendaSubstrate', 'rxnSubstrates', 'brendaEc', 'brendaSupportN', 'brendaSupportOrganisms', ...
    'brendaSupportMedian', 'brendaSupportMax', 'brendaAggregate'});
needTable = nargout > 1;
members = cell(nRows, numel(levels));
for l = 1:numel(levels)
    d = levels(l);
    stats = nan(nRows, 7);
    stats(:, 1) = 0;
    [uniqueKeys, ~, g] = unique(measurementKeys(m.ec, d));
    groups = accumarray(g, (1:numel(g))', [], @(x) {x});
    hasEc = ~cellfun(@isempty, ecUsed);
    rowKeys = repmat({''}, nRows, 1);
    rowKeys(hasEc) = measurementKeys(ecUsed(hasEc), d);
    [found, at] = ismember(rowKeys, uniqueKeys);
    found = found & hasEc;
    for u = reshape(unique(at(found)), 1, [])
        idx = groups{u};
        sharing = find(found & at == u);
        v = sort(m.kcat(idx));
        n = numel(v);
        base = [n, v(1), quantile_(v, 0.25), median(v), quantile_(v, 0.75), v(n)];
        stats(sharing, 1:6) = repmat(base, numel(sharing), 1);
        for i = reshape(sharing, 1, [])
            stats(i, 7) = percentile_(v, brenda(i));
        end
        if needTable
            members(sharing, l) = {idx};
        end
    end
    L = num2str(d);
    summary.(['n' L]) = stats(:, 1);
    summary.(['min' L]) = stats(:, 2);
    summary.(['q25' L]) = stats(:, 3);
    summary.(['median' L]) = stats(:, 4);
    summary.(['q75' L]) = stats(:, 5);
    summary.(['max' L]) = stats(:, 6);
    summary.(['brendaPercentile' L]) = stats(:, 7);
end

if needTable
    counts = cellfun(@numel, members);
    longIdx = vertcat(members{:});
    longRxn = repelem(repmat(model.ec.rxns(rows), numel(levels), 1), reshape(counts, [], 1));
    longLevel = repelem(repelem(levels(:), nRows), reshape(counts, [], 1));
    supports = false(numel(longIdx), 1);
    rowOfLong = repelem(repmat((1:nRows)', numel(levels), 1), reshape(counts, [], 1));
    for i = find(supportN(:)' > 0)
        at = rowOfLong == i;
        supports(at) = ismember(longIdx(at), support{i});
    end
    measurements = table(longRxn, longLevel, m.ec(longIdx), m.kcat(longIdx), m.log10kcat(longIdx), supports, ...
        'VariableNames', {'ecRxn', 'level', 'ec', 'kcat', 'log10kcat', 'supportsSelected'});
    for f = {'substrate', 'organism', 'uniprot'}
        if isfield(m, f{1})
            measurements.(f{1}) = m.(f{1})(longIdx);
        end
    end
end
if ~isempty(p.saveAs)
    writetable(summary, char(p.saveAs), 'FileType', 'text', 'Delimiter', '\t');
end
end

function [brenda, substrate, ec] = selectedBrenda(model, rows, sourceName, modelAdapter)
% The highest origin 1 kcat without EC wildcards of the BRENDA source file
% for each of the rows.
n = numel(rows);
brenda = nan(n, 1);
substrate = repmat({''}, n, 1);
ec = repmat({''}, n, 1);
try
    kcatList = loadKcatSource(model, char(sourceName), 'modelAdapter', modelAdapter);
catch err
    if ~strcmp(err.identifier, 'loadKcatSource:missing')
        rethrow(err)
    end
    return
end
if ~isfield(kcatList, 'origin') || ~isfield(kcatList, 'wildcardLvl')
    return
end
[inRows, at] = ismember(kcatList.rxns, model.ec.rxns(rows));
use = inRows & kcatList.origin == 1 & kcatList.wildcardLvl == 0 & kcatList.kcats > 0;
idx = find(use);
hasSubstrate = isfield(kcatList, 'substrates');
hasEc = isfield(kcatList, 'eccodes');
for j = reshape(idx, 1, [])
    if isnan(brenda(at(j))) || kcatList.kcats(j) > brenda(at(j))
        brenda(at(j)) = kcatList.kcats(j);
        if hasEc
            ec{at(j)} = kcatList.eccodes{j};
        end
        if hasSubstrate
            substrate{at(j)} = kcatList.substrates{j};
        end
    end
end
end

function [support, n, organisms, med, mx, aggregate] = supportingMeasurements(m, brenda, substrate, ec)
% The measurements with the EC number and substrate of the selected BRENDA
% kcat of each row, and their summary.
nRows = numel(brenda);
support = cell(nRows, 1);
n = zeros(nRows, 1);
organisms = repmat({''}, nRows, 1);
med = nan(nRows, 1);
mx = nan(nRows, 1);
aggregate = repmat({''}, nRows, 1);
if ~isfield(m, 'substrate') || isempty(m.ec)
    return
end
measured = strcat(m.ec(:), '|', lower(strtrim(m.substrate(:))));
[keys, ~, g] = unique(measured);
groups = accumarray(g, (1:numel(g))', [], @(x) {x});
hasOrganism = isfield(m, 'organism');
for i = reshape(find(~isnan(brenda(:)) & ~cellfun(@isempty, substrate(:))), 1, [])
    subs = strtrim(strsplit(lower(substrate{i}), ';'));
    ecs = strtrim(strsplit(ec{i}, ';'));
    [s, e] = meshgrid(subs, ecs);
    [found, at] = ismember(strcat(e(:), '|', s(:)), keys);
    if ~any(found)
        continue
    end
    idx = sort(unique(vertcat(groups{at(found)})));
    support{i} = idx;
    v = m.kcat(idx);
    n(i) = numel(v);
    med(i) = median(v);
    mx(i) = max(v);
    isMedian = abs(brenda(i) - med(i)) <= 1e-6 * abs(med(i));
    isMax = abs(brenda(i) - mx(i)) <= 1e-6 * abs(mx(i));
    aggregate{i} = strjoin([repmat({'median'}, 1, isMedian), repmat({'max'}, 1, isMax)], ' and ');
    if hasOrganism
        organisms{i} = strjoin(unique(m.organism(idx))', '; ');
    end
end
end

function text = reactionSubstrates(model, ecRxns)
% The substrates of the model reactions of the model.ec reactions.
names = ecRxns(:);
if model.ec.geckoLight
    names = extractAfter(names, 4);
end
text = repmat({''}, numel(names), 1);
[found, at] = ismember(names, model.rxns);
for i = reshape(find(found), 1, [])
    substrates = model.S(:, at(i)) < 0 & ~startsWith(model.mets, 'prot_');
    text{i} = strjoin(model.metNames(substrates)', '; ');
end
end

function key = measurementKeys(ec, d)
% The EC number cut to its first d levels (the full number for d = 4).
if d == 4
    key = ec(:);
    return
end
[unique_, ~, j] = unique(ec(:));
cut = cellfun(@(e) cutEC(e, d), unique_, 'UniformOutput', false);
key = cut(j);
end

function c = cutEC(ec, d)
parts = strsplit(ec, '.');
c = strjoin(parts(1:min(d, numel(parts))), '.');
end

function q = quantile_(v, prob)
% Quantile by linear interpolation between the sorted values v.
pos = 1 + (numel(v) - 1) * prob;
lo = floor(pos);
hi = ceil(pos);
q = v(lo) + (pos - lo) * (v(hi) - v(lo));
end

function pct = percentile_(v, x)
% The percentage of the sorted values v below x, with ties counted half.
if isnan(x)
    pct = NaN;
    return
end
below = countBelow(v, x, false);
upTo = countBelow(v, x, true);
pct = 100 * (below + 0.5 * (upTo - below)) / numel(v);
end

function c = countBelow(v, x, inclusive)
% The number of elements of the sorted vector v below x (or up to x).
lo = 0;
hi = numel(v);
while lo < hi
    mid = floor((lo + hi) / 2) + 1;
    if v(mid) < x || (inclusive && v(mid) == x)
        lo = mid;
    else
        hi = mid - 1;
    end
end
c = lo;
end

function rows = selectRows(model, rxns, given)
nEc = numel(model.ec.rxns);
if ~given
    rows = (1:nEc)';
    return
end
if islogical(rxns)
    if numel(rxns) ~= nEc
        error('ecTreeMeasurements:rxns', 'A logical rxns needs %d entries, one per row of model.ec.rxns.', nEc)
    end
    rows = find(rxns(:));
elseif isnumeric(rxns)
    if any(rxns < 1 | rxns > nEc | rxns ~= round(rxns))
        error('ecTreeMeasurements:rxns', 'rxns has an index outside model.ec.rxns (%d rows).', nEc)
    end
    rows = unique(rxns(:));
else
    names = cellstr(rxns);
    names = names(:);
    baseRxns = getEcRxnKeys(model);
    missing = names(~ismember(names, model.ec.rxns) & ~ismember(names, baseRxns));
    if ~isempty(missing)
        error('ecTreeMeasurements:rxns', 'Not reactions of model.ec: %s.', strjoin(missing', ', '))
    end
    rows = find(ismember(model.ec.rxns(:), names) | ismember(baseRxns(:), names));
end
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
