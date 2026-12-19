function fig = plotKcatDistribution(model, rxn, varargin)
% plotKcatDistribution  Plot a reaction's kcats against its EC-tree measurements.
%
% Draws, for one model.ec reaction, the distribution of the BRENDA
% measurements of its EC number in three panels: the full EC number, its
% 3-digit class and its 2-digit class (see ecTreeMeasurements). The x axis
% is log10 kcat. Vertical lines mark the selected BRENDA kcat, the EC-tree
% estimate, the current kcat of the model and, for a tuned reaction, the kcat
% before tuning. Values of other source files can be added with sources.
% The measurements with the EC number and substrate of the selected BRENDA kcat
% are highlighted, and the title gives their organisms and the substrates of
% the reaction.
% A marker that has no value for the reaction is left out.
%
% Parameters
% ----------
% model : struct
%     an ecModel (with ecModel.ec structure), with EC numbers.
% rxn : char
%     a name of model.ec.rxns or a conventional reaction name that selects
%     one row of model.ec.rxns.
%
% Name-Value Arguments
% --------------------
% sources : cell
%     names of source files in data/kcats whose median kcat for the reaction
%     is marked too, for example {'dlkcat', 'okp_kinform_h'} (default {}).
% measurements : struct
%     BRENDA measurement table (default: loadBrendaMeasurements).
% k : double
%     shrinkage constant of the EC-tree estimate (see ecTreeMeasurements).
% brendaSource : char
%     name of the BRENDA source file (default 'brenda').
% saveAs : char
%     path of an image file to write the figure to, for example 'rxn.png'
%     or 'rxn.pdf' (default: none).
% visible : logical
%     show the figure (default true).
% modelAdapter : ModelAdapter
%     a loaded model adapter (default: the current default model adapter).
%
% Returns
% -------
% fig : matlab.ui.Figure
%     the figure.
%
% Examples
% --------
%     plotKcatDistribution(ecModel, 'MAR03905');
%     plotKcatDistribution(ecModel, 'MAR03905', 'sources', {'dlkcat'}, 'saveAs', 'MAR03905.png');
%
% See also
% --------
% ecTreeMeasurements, kcatEvidence, kcatsFromECTree

checkOptions(varargin, {'sources','measurements','k','brendaSource','saveAs','visible','modelAdapter'}, 'plotKcatDistribution');
p = parseRAVENargs(varargin, { ...
    'sources',      {}; ...
    'measurements', []; ...
    'k',            []; ...
    'brendaSource', 'brenda'; ...
    'saveAs',       ''; ...
    'visible',      true; ...
    'modelAdapter', []});
modelAdapter = p.modelAdapter;
if isempty(modelAdapter)
    modelAdapter = ModelAdapterManager.getDefault();
    if isempty(modelAdapter)
        error('Either send in a modelAdapter or set the default model adapter in the ModelAdapterManager.')
    end
end
if ~(ischar(rxn) || (isstring(rxn) && isscalar(rxn)))
    error('plotKcatDistribution:rxn', 'rxn is the name of one reaction.')
end
[summary, measurements] = ecTreeMeasurements(model, 'rxns', {char(rxn)}, 'k', p.k, ...
    'measurements', p.measurements, 'brendaSource', p.brendaSource, 'modelAdapter', modelAdapter);
if height(summary) ~= 1
    error('plotKcatDistribution:rxn', ['%s selects %d rows of model.ec.rxns; give the name of one row ' ...
        '(for example one isozyme of the reaction).'], char(rxn), height(summary))
end
if summary.depth == 0
    error('plotKcatDistribution:noMeasurements', 'No BRENDA measurements for the EC number of %s.', char(rxn))
end

row = find(strcmp(model.ec.rxns, summary.ecRxn));
if isfield(model.ec, 'source')
    info = parseKcatSource(model.ec.source(row));
else
    info = struct('prior', NaN);
end
markers = struct('name', {}, 'value', {}, 'color', {}, 'style', {});
markers(end+1) = struct('name', 'selected BRENDA', 'value', summary.brenda, 'color', [0.85 0.33 0.10], 'style', '-');
markers(end+1) = struct('name', 'EC-tree estimate', 'value', summary.estimate, 'color', [0 0.45 0.74], 'style', '--');
markers(end+1) = struct('name', 'current kcat', 'value', model.ec.kcat(row), 'color', [0 0 0], 'style', '-');
if ~isnan(info.prior)
    markers(end+1) = struct('name', 'before tuning', 'value', info.prior, 'color', [0.5 0.5 0.5], 'style', ':');
end
extra = lines(numel(p.sources) + 3);
for s = 1:numel(p.sources)
    list = loadKcatSource(model, char(p.sources{s}), 'modelAdapter', modelAdapter);
    value = median(list.kcats(strcmp(list.rxns, summary.ecRxn)));
    markers(end+1) = struct('name', char(p.sources{s}), 'value', value, 'color', extra(s + 3, :), 'style', '-.'); %#ok<AGROW>
end
markers = markers(~isnan([markers.value]) & [markers.value] > 0);

fig = figure('Visible', matlab.lang.OnOffSwitchState(logical(p.visible)), 'Color', 'w', ...
    'Position', [100 100 700 650]);
try
    levels = [4 3 2];
    names = {'full EC number', '3-digit class', '2-digit class'};
    tl = tiledlayout(fig, 3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    allValues = measurements.log10kcat;
    lo = floor(min([allValues; log10([markers.value]')]));
    hi = ceil(max([allValues; log10([markers.value]')]));
    if lo == hi
        lo = lo - 1;
        hi = hi + 1;
    end
    edges = linspace(lo, hi, 31);
    for i = 1:3
        ax = nexttile(tl);
        hold(ax, 'on')
        sel = measurements.level == levels(i);
        ecLabel = summary.ec{1};
        parts = strsplit(ecLabel, '.');
        if levels(i) < 4 && levels(i) <= numel(parts)
            ecLabel = [strjoin(parts(1:levels(i)), '.') '.-'];
        end
        histogram(ax, measurements.log10kcat(sel), edges, 'FaceColor', [0.7 0.7 0.7], 'EdgeColor', 'w', ...
            'DisplayName', 'BRENDA measurements');
        supporting = sel & measurements.supportsSelected;
        if any(supporting)
            histogram(ax, measurements.log10kcat(supporting), edges, 'FaceColor', [0.93 0.69 0.13], 'EdgeColor', 'w', ...
                'DisplayName', 'same EC and substrate as selected BRENDA');
        end
        for j = 1:numel(markers)
            xline(ax, log10(markers(j).value), markers(j).style, 'Color', markers(j).color, 'LineWidth', 1.8, ...
                'DisplayName', sprintf('%s (%.3g)', markers(j).name, markers(j).value));
        end
        ylabel(ax, 'measurements')
        title(ax, sprintf('%s: %s, n = %d', names{i}, ecLabel, summary.(['n' num2str(levels(i))])), 'FontWeight', 'normal')
        pct = summary.(['brendaPercentile' num2str(levels(i))]);
        if ~isnan(pct)
            text(ax, 0.01, 0.92, sprintf('selected BRENDA at percentile %.0f', pct), 'Units', 'normalized', ...
                'HorizontalAlignment', 'left', 'FontSize', 9);
        end
        xlim(ax, edges([1 end]))
        if i == 1
            legend(ax, 'Location', 'northeastoutside', 'Box', 'off', 'Interpreter', 'none')
        end
        hold(ax, 'off')
    end
    xlabel(tl, 'log_{10} kcat (1/s)')
    if isnan(summary.brenda)
        info = 'no selected BRENDA kcat';
    else
        info = sprintf('selected BRENDA: EC %s, substrate %s', summary.brendaEc{1}, summary.brendaSubstrate{1});
        if summary.brendaSupportN > 0
            info = sprintf('%s; %d measurements (%s); reaction substrates: %s', info, summary.brendaSupportN, ...
                summary.brendaSupportOrganisms{1}, summary.rxnSubstrates{1});
        end
    end
    title(tl, {strrep(char(summary.ecRxn), '_', '\_'), strrep(info, '_', '\_')}, 'FontSize', 9)
    if ~isempty(p.saveAs)
        exportgraphics(fig, char(p.saveAs), 'Resolution', 200);
    end
catch err
    close(fig)
    rethrow(err)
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
