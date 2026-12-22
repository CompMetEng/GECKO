%run this test case with the command
%results = runtests('ecTreeTests.m')

function tests = ecTreeTests
    tests = functiontests(localfunctions);
end

function testEcTreeWorkedExample_tc0084(testCase)
    % log10 kcats: global median 2; class 1.1 median 1 (5 values), 1.1.1
    % median 1.5 (4 values). geckopy's test_ec_tree_worked_example has the
    % same numbers.
    m = table_();
    [v, n, depth, ec] = ecTreeEstimate({'1.1.1.1'}, m, 5);
    % 1.1: 0.5*1 + 0.5*2 = 1.5; 1.1.1: 1.5; 1.1.1.1: 3/8*1 + 5/8*1.5.
    verifyEqual(testCase, v, 1.3125, 'AbsTol', 1e-12)
    verifyEqual(testCase, [n, depth], [3, 4])
    verifyEqual(testCase, ec, {'1.1.1.1'})
    [v, n, depth] = ecTreeEstimate({'1.1.1.9'; '1.1.1.-'}, m, 5);
    verifyEqual(testCase, v, [1.5; 1.5], 'AbsTol', 1e-12)
    verifyEqual(testCase, [n, depth], [0 3; 0 3])
    [~, ~, ~, ec] = ecTreeEstimate({'1.1.1.2; 1.1.1.1'; '1.1.1.9;1.1.1.8'}, m, 5);
    verifyEqual(testCase, ec, {'1.1.1.1'; '1.1.1.9'})
    [v, ~, depth] = ecTreeEstimate({'9.9.9.9'; ''}, m, 5);
    verifyEqual(testCase, depth, [0; 0])
    verifyEqual(testCase, v, [2; 2])
    verifyEqual(testCase, ecTreeEstimate({'1.1.1.1'}, m, 10), 403/273, 'AbsTol', 1e-12)
    verifyError(testCase, @() ecTreeEstimate({'1.1.1.1'}, m, 0), 'ecTreeEstimate:k')
end

function testBundledMeasurements_tc0085(testCase)
    m = loadBrendaMeasurements('folder', fetchBrendaAsset());
    verifyTrue(testCase, startsWith(m.release, 'BRENDA release '))
    verifyGreaterThan(testCase, numel(m.ec), 50000)
    verifyTrue(testCase, all(m.kcat > 0))
    verifyFalse(testCase, any(contains(m.ec, '-')))
    % A file that is not gzipped in the release, and a second call that
    % reuses the downloads.
    folder = fetchBrendaAsset({'kcatCombineParams.tsv'});
    verifyTrue(testCase, isfile(fullfile(folder, 'kcatCombineParams.tsv')))
    verifyEqual(testCase, fetchBrendaAsset(), folder)
    verifyError(testCase, @() fetchBrendaAsset({'other.tsv'}), 'fetchBrendaAsset:file')
end

function testKcatsFromECTreeWritesFile_tc0086(testCase)
    [model, adapter, project] = buildProject();
    m = measurementsFor(model);
    kcatList = kcatsFromECTree(model, 'measurements', m, 'modelAdapter', adapter);
    withEc = model.ec.rxns(~cellfun(@isempty, model.ec.eccodes));
    verifyNotEmpty(testCase, withEc)
    verifyEqual(testCase, sort(kcatList.rxns), sort(withEc))
    [~, i] = ismember(kcatList.rxns, model.ec.rxns);
    verifyEqual(testCase, log10(kcatList.kcats), ecTreeEstimate(model.ec.eccodes(i), m, 5), 'AbsTol', 1e-12)
    [~, loaded] = loadKcatSource(model, fullfile(project, 'data', 'kcats', 'ec_tree.tsv'));
    records = loaded.records;
    meta = loaded.header;
    verifyEqual(testCase, meta.parameters, '{"k":5}')
    verifyEqual(testCase, meta.data, 'BRENDA release test')
    verifyEqual(testCase, unique(records.source), {'ec_tree'})
    verifyTrue(testCase, all(~cellfun(@isempty, regexp(records.detail, '^n=\d+; depth=[234](; direction=reverse)?$', 'once'))))
    isReverse = endsWith(records.detail, 'direction=reverse');
    verifyEqual(testCase, isReverse, endsWith(records.rxn, '_REV'))
    verifyTrue(testCase, any(isReverse))
end

function testBrendaEcTreePreset_tc0087(testCase)
    % The default preset: custom.tsv, then BRENDA at origin 1, then the EC
    % tree; then the OKP predictions.
    [model, adapter, project] = buildProject();
    verifyFalse(testCase, isfield(adapter.params, 'kcat_assignment'))
    writeMeasurements(fullfile(project, 'data', 'measurements.tsv'), measurementsFor(model));
    report = updateKcatSources(model, 'dryRun', true, 'modelAdapter', adapter);
    verifyEqual(testCase, report.source(1:3)', {'custom','brenda','ec_tree'})
    verifyTrue(testCase, all(startsWith(report.source(4:end), 'okp_')))
    verifyEqual(testCase, report.status{3}, 'missing')
    fuzzy = kcatsFromBrenda(model, 'aggregation', 'median', 'modelAdapter', adapter);
    kcatsFromECTree(model, 'modelAdapter', adapter);
    convertCustomKcats(model, 'modelAdapter', adapter);
    [decisions, rep] = collectKcats(model, 'modelAdapter', adapter, 'writeReport', false);
    verifyEqual(testCase, rep.preset, 'brenda_ec_tree')
    origin1 = fuzzy.rxns(fuzzy.origin == 1 & fuzzy.wildcardLvl == 0);
    stage1 = strcmp(decisions.stage, '1');
    fromBrenda = stage1 & startsWith(decisions.source, 'brenda');
    verifyTrue(testCase, all(ismember(decisions.ecRxn(fromBrenda), origin1)))
    verifyTrue(testCase, all(ismember(decisions.source(stage1 & ~fromBrenda), {'custom','ec_tree'})))
    verifyTrue(testCase, any(strcmp(decisions.source, 'ec_tree')))
    % Made from the adapter's measurement table with k = 5, as the preset
    % asks: current. Another k makes it outdated.
    report = updateKcatSources(model, 'dryRun', true, 'modelAdapter', adapter);
    verifyEqual(testCase, report.status{3}, 'current')
    kcatsFromECTree(model, 'k', 2, 'modelAdapter', adapter);
    report = updateKcatSources(model, 'dryRun', true, 'modelAdapter', adapter);
    verifyEqual(testCase, report.status{3}, 'outdated')
end

function testEcTreeMeasurementsDistribution_tc0758(testCase)
    [model, adapter] = buildProject();
    i = find(cellfun(@(e) ischar(e) && ~isempty(e) && ~contains(e, ';'), model.ec.eccodes), 1);
    noEc = numel(model.ec.rxns);
    model.ec.eccodes{noEc} = '';
    verifyNotEmpty(testCase, i)
    verifyLessThan(testCase, i, noEc)
    ec = model.ec.eccodes{i};
    parts = strsplit(ec, '.');
    sibling = [strjoin(parts(1:3), '.') '.999'];
    cousin = [strjoin(parts(1:2), '.') '.999.1'];
    m = struct('ec', {[repmat({ec}, 5, 1); {sibling; sibling}; {cousin}]}, ...
        'log10kcat', [0; 1; 2; 3; 4; 5; 6; 7], 'release', 'BRENDA release test');
    m.kcat = 10 .^ m.log10kcat;
    m.organism = repmat({'org'}, 8, 1);
    % Origin 1 values: the highest counts; origin 2 and wildcard values do not.
    brenda = struct('rxns', {repmat(model.ec.rxns(i), 3, 1)}, 'kcats', [10^2.5; 10^1; 1e9], ...
        'origin', [1; 1; 2], 'wildcardLvl', [0; 0; 0]);
    saveKcatSource(model, brenda, 'brenda', 'modelAdapter', adapter);

    [summary, measurements] = ecTreeMeasurements(model, 'rxns', [i; noEc], 'measurements', m, 'modelAdapter', adapter);
    verifyEqual(testCase, summary.ecRxn, model.ec.rxns([i; noEc]))
    verifyEqual(testCase, summary.ec{1}, ec)
    verifyEqual(testCase, summary.depth, [4; 0])
    verifyEqual(testCase, summary.brenda, [10^2.5; NaN], 'RelTol', 1e-12)
    verifyEqual(testCase, summary.estimate(1), 10 .^ ecTreeEstimate({ec}, m, 5), 'RelTol', 1e-12)
    verifyTrue(testCase, isnan(summary.estimate(2)))
    verifyEqual(testCase, [summary.n4(1), summary.n3(1), summary.n2(1)], [5 7 8])
    verifyEqual(testCase, [summary.min4(1), summary.q254(1), summary.median4(1), summary.q754(1), summary.max4(1)], ...
        10 .^ (0:4), 'RelTol', 1e-12)
    verifyEqual(testCase, summary.median3(1), 10^3, 'RelTol', 1e-12)
    verifyEqual(testCase, summary.max2(1), 1e7, 'RelTol', 1e-12)
    verifyEqual(testCase, summary.brendaPercentile4(1), 60, 'AbsTol', 1e-9)
    verifyEqual(testCase, summary.brendaPercentile3(1), 100 * 3 / 7, 'AbsTol', 1e-9)
    verifyTrue(testCase, all(isnan(summary{2, {'median4', 'brendaPercentile4', 'brendaPercentile2'}})))
    verifyEqual(testCase, summary.n4(2), 0)
    verifyEqual(testCase, sum(measurements.level == 4), 5)
    verifyEqual(testCase, sum(measurements.level == 3), 7)
    verifyEqual(testCase, sum(measurements.level == 2), 8)
    verifyEqual(testCase, unique(measurements.ecRxn), model.ec.rxns(i))
    verifyEqual(testCase, unique(measurements.organism), {'org'})
    verifyEqual(testCase, measurements.kcat(measurements.level == 3), m.kcat(1:7))
    verifyEqual(testCase, summary.brendaSubstrate, {''; ''})
    % Several EC numbers: the one with most measurements is used, and a
    % class of fewer than four levels is cut to its own length.
    model.ec.eccodes{i} = [sibling ';' ec];
    two = ecTreeMeasurements(model, 'rxns', i, 'measurements', m, 'modelAdapter', adapter);
    verifyEqual(testCase, two.ec{1}, ec)
    verifyEqual(testCase, two.n4, 5)
    model.ec.eccodes{i} = strjoin(parts(1:3), '.');
    three = ecTreeMeasurements(model, 'rxns', i, 'measurements', m, 'modelAdapter', adapter);
    verifyEqual(testCase, [three.n4, three.n3, three.n2], [0 7 8])
    model.ec.eccodes{i} = ec;
    % An empty selection selects no reaction and reads no measurement table.
    verifyEqual(testCase, height(ecTreeMeasurements(model, 'rxns', {}, 'modelAdapter', adapter)), 0)
    verifyEqual(testCase, height(ecTreeMeasurements(model, 'rxns', {}, 'measurements', m, 'modelAdapter', adapter)), 0)
    verifyError(testCase, @() ecTreeMeasurements(model, 'rxns', {'nope'}, 'measurements', m, 'modelAdapter', adapter), ...
        'ecTreeMeasurements:rxns')

    % Without a BRENDA source file, the selected BRENDA kcat is empty.
    delete(fullfile(adapter.params.path, 'data', 'kcats', 'brenda.tsv'))
    summary = ecTreeMeasurements(model, 'rxns', i, 'measurements', m, 'modelAdapter', adapter);
    verifyTrue(testCase, isnan(summary.brenda) && isnan(summary.brendaPercentile4))
    verifyEqual(testCase, summary.n4, 5)
end

function testEcTreeMeasurementsWholeModel_tc0759(testCase)
    [model, adapter] = buildProject();
    model.ec.eccodes{end} = '';
    m = measurementsFor(model);
    file = [tempname '.tsv'];
    summary = ecTreeMeasurements(model, 'measurements', m, 'saveAs', file, 'modelAdapter', adapter);
    cleanup = onCleanup(@() delete(file)); %#ok<NASGU>
    verifyEqual(testCase, summary.ecRxn, model.ec.rxns(:))
    withEc = ~cellfun(@isempty, model.ec.eccodes);
    verifyEqual(testCase, summary.depth > 0, withEc(:))
    verifyFalse(testCase, withEc(end))
    verifyTrue(testCase, all(summary.n4(withEc) >= 2))
    saved = readtable(file, 'FileType', 'text', 'Delimiter', '\t');
    verifyEqual(testCase, height(saved), height(summary))
end

function testKcatEvidenceEcTreeDistribution_tc0760(testCase)
    [model, adapter] = buildProject();
    m = measurementsFor(model);
    rows = find(~cellfun(@isempty, model.ec.eccodes), 3);
    [~, summary] = kcatEvidence(model, 'rxns', rows, 'sources', {}, 'ecTreeDistribution', true, ...
        'measurements', m, 'modelAdapter', adapter);
    dist = ecTreeMeasurements(model, 'rxns', rows, 'measurements', m, 'modelAdapter', adapter);
    verifyEqual(testCase, summary.Properties.VariableNames(end-3:end), ...
        {'ectree_n', 'ectree_q25', 'ectree_q75', 'brenda_percentile'})
    verifyEqual(testCase, summary.ectree_n, dist.n4)
    verifyEqual(testCase, summary.ectree_q75, dist.q754)
    [~, summary] = kcatEvidence(model, 'rxns', rows, 'sources', {}, 'modelAdapter', adapter);
    verifyFalse(testCase, ismember('ectree_n', summary.Properties.VariableNames))
    [~, summary] = kcatEvidence(model, 'rxns', {}, 'sources', {}, 'ecTreeDistribution', true, ...
        'measurements', m, 'modelAdapter', adapter);
    verifyEqual(testCase, height(summary), 0)
    verifyTrue(testCase, ismember('brenda_percentile', summary.Properties.VariableNames))
end

function testEcTreeMeasurementsTiesAndAlignment_tc0762(testCase)
    [model, adapter] = buildProject();
    ecs = model.ec.eccodes;
    [~, firstOfEc] = unique(ecs, 'stable');
    verifyGreaterThan(testCase, numel(firstOfEc), 1)
    rows = find(ismember(ecs, ecs(firstOfEc(1:2))));
    a = ecs{firstOfEc(1)};
    b = ecs{firstOfEc(2)};
    % EC a: measurements 1, 10, 10, 100; EC b: a single measurement.
    m = struct('ec', {[repmat({a}, 4, 1); {b}]}, 'log10kcat', [0; 1; 1; 2; 3], 'release', 'x');
    m.kcat = 10 .^ m.log10kcat;
    ra = find(strcmp(ecs, a), 1);
    rb = find(strcmp(ecs, b), 1);
    saveKcatSource(model, struct('rxns', {model.ec.rxns([ra; rb])}, 'kcats', [10; 1000], ...
        'origin', [1; 1], 'wildcardLvl', [0; 0]), 'brenda', 'modelAdapter', adapter);
    [summary, measurements] = ecTreeMeasurements(model, 'rxns', [rb; ra], 'measurements', m, 'modelAdapter', adapter);
    verifyEqual(testCase, summary.ecRxn, model.ec.rxns(sort([ra; rb])))
    ia = strcmp(summary.ecRxn, model.ec.rxns{ra});
    ib = strcmp(summary.ecRxn, model.ec.rxns{rb});
    % Ties count half: values 1, 10, 10, 100 against 10 gives 1 below and 2 equal.
    verifyEqual(testCase, summary.brendaPercentile4(ia), 100 * (1 + 0.5 * 2) / 4, 'AbsTol', 1e-9)
    % One measurement, equal to the selected value 1000.
    verifyEqual(testCase, summary.n4(ib), 1)
    verifyEqual(testCase, [summary.min4(ib), summary.q254(ib), summary.max4(ib)], [1000 1000 1000], 'RelTol', 1e-12)
    verifyEqual(testCase, summary.brendaPercentile4(ib), 50, 'AbsTol', 1e-9)
    for r = [ra; rb]'
        for level = [4 3 2]
            got = sort(measurements.kcat(strcmp(measurements.ecRxn, model.ec.rxns{r}) & measurements.level == level));
            ecOfRow = ecs{r};
            parts = strsplit(ecOfRow, '.');
            prefix = strjoin(parts(1:min(level, numel(parts))), '.');
            want = sort(m.kcat(startsWith(m.ec, [prefix '.']) | strcmp(m.ec, ecOfRow)));
            if level == 4
                want = sort(m.kcat(strcmp(m.ec, ecOfRow)));
            end
            verifyEqual(testCase, got, want, 'RelTol', 1e-12)
        end
    end
end

function testSelectedBrendaProvenance_tc0763(testCase)
    [model, adapter] = buildProject();
    ec = model.ec.eccodes{1};
    parts = strsplit(ec, '.');
    other = [strjoin(parts(1:3), '.') '.999'];
    m = struct('ec', {[repmat({ec}, 4, 1); {other}]}, 'kcat', [1; 10; 100; 1000; 5], 'release', 'x');
    m.log10kcat = log10(m.kcat);
    m.substrate = {'Glucose'; 'glucose '; 'ATP'; 'Glucose'; 'Glucose'};
    m.organism = {'o1'; 'o2'; 'o1'; 'o3'; 'o9'};
    brenda = struct('rxns', {model.ec.rxns(1)}, 'kcats', 10, 'origin', 1, 'wildcardLvl', 0, ...
        'substrates', {{'GLUCOSE'}}, 'eccodes', {{ec}});
    saveKcatSource(model, brenda, 'brenda', 'modelAdapter', adapter);
    [summary, measurements] = ecTreeMeasurements(model, 'rxns', 1, 'measurements', m, 'modelAdapter', adapter);
    verifyEqual(testCase, summary.brendaSubstrate, {'GLUCOSE'})
    verifyEqual(testCase, summary.brendaEc, {ec})
    verifyEqual(testCase, summary.brendaSupportN, 3)
    verifyEqual(testCase, summary.brendaSupportOrganisms, {'o1; o2; o3'})
    verifyEqual(testCase, [summary.brendaSupportMedian, summary.brendaSupportMax], [10 1000])
    verifyEqual(testCase, summary.brendaAggregate, {'median'})
    original = find(strcmp(model.rxns, model.ec.rxns{1}), 1);
    verifyEqual(testCase, summary.rxnSubstrates{1}, strjoin(model.metNames(model.S(:, original) < 0)', '; '))
    % Protein metabolites are not substrates of the reaction.
    model.mets{end+1} = 'prot_TEST';
    model.metNames{end+1} = 'prot_TEST';
    model.S(end+1, :) = 0;
    model.S(end, original) = -1;
    withProtein = ecTreeMeasurements(model, 'rxns', 1, 'measurements', m, 'modelAdapter', adapter);
    verifyEqual(testCase, withProtein.rxnSubstrates{1}, summary.rxnSubstrates{1})
    % Several substrates and EC codes: each of them is matched.
    brenda.substrates = {{'unknown; Glucose'}};
    brenda.eccodes = {{['1.9.9.9;' ec]}};
    saveKcatSource(model, brenda, 'brenda', 'modelAdapter', adapter);
    several = ecTreeMeasurements(model, 'rxns', 1, 'measurements', m, 'modelAdapter', adapter);
    verifyEqual(testCase, several.brendaSupportN, 3)
    brenda.substrates = {{'GLUCOSE'}};
    brenda.eccodes = {{ec}};
    saveKcatSource(model, brenda, 'brenda', 'modelAdapter', adapter);
    % Level 4 holds the four measurements of the EC; the three of the substrate are flagged.
    level4 = measurements(measurements.level == 4, :);
    verifyEqual(testCase, level4.supportsSelected, [true; true; false; true])
    verifyFalse(testCase, any(measurements.supportsSelected(measurements.ec == string(other))))
    % A table without substrate or organism columns has no supporting measurements.
    plain = rmfield(m, {'substrate', 'organism'});
    summary = ecTreeMeasurements(model, 'rxns', 1, 'measurements', plain, 'modelAdapter', adapter);
    verifyEqual(testCase, summary.brendaSupportN, 0)
    verifyTrue(testCase, isnan(summary.brendaSupportMedian) && isempty(summary.brendaAggregate{1}))
    % A substrate that no measurement has.
    brenda.substrates = {{'unknown'}};
    saveKcatSource(model, brenda, 'brenda', 'modelAdapter', adapter);
    summary = ecTreeMeasurements(model, 'rxns', 1, 'measurements', m, 'modelAdapter', adapter);
    verifyEqual(testCase, summary.brendaSupportN, 0)
end

function testPlotKcatDistribution_tc0761(testCase)
    [model, adapter] = buildProject();
    m = measurementsFor(model);
    i = find(cellfun(@(e) ischar(e) && ~isempty(e), model.ec.eccodes), 1);
    saveKcatSource(model, struct('rxns', {model.ec.rxns(i)}, 'kcats', 5, 'origin', 1, 'wildcardLvl', 0), ...
        'brenda', 'modelAdapter', adapter);
    model.ec.kcat(i) = 7;
    model.ec.source{i} = 'brenda | tuned=cmaes (prior=3)';
    file = [tempname '.png'];
    fig = plotKcatDistribution(model, model.ec.rxns{i}, 'measurements', m, 'visible', false, ...
        'saveAs', file, 'sources', {'brenda'}, 'modelAdapter', adapter);
    cleanup = onCleanup(@() cleanupPlot(fig, file)); %#ok<NASGU>
    verifyTrue(testCase, isfile(file))
    verifyEqual(testCase, numel(findobj(fig, 'Type', 'histogram')), 3)
    lines = findobj(fig, 'Type', 'ConstantLine');
    verifyEqual(testCase, numel(lines), 5 * 3)
    names = get(lines, 'DisplayName');
    verifyTrue(testCase, any(startsWith(names, 'current kcat (7)')))
    verifyTrue(testCase, any(startsWith(names, 'before tuning (3)')))
    verifyTrue(testCase, any(startsWith(names, 'selected BRENDA (5)')))
    % All values on one integer log10 give a plot with a widened range.
    one = struct('ec', {{model.ec.eccodes{i}}}, 'log10kcat', 1, 'kcat', 10, 'release', 'x');
    saveKcatSource(model, struct('rxns', {model.ec.rxns(i)}, 'kcats', 10, 'origin', 1, 'wildcardLvl', 0), ...
        'brenda', 'modelAdapter', adapter);
    fig2 = plotKcatDistribution(model, model.ec.rxns{i}, 'measurements', one, 'visible', false, 'modelAdapter', adapter);
    close(fig2)
    verifyError(testCase, @() plotKcatDistribution(model, 'nope', 'measurements', m, 'visible', false, ...
        'modelAdapter', adapter), 'ecTreeMeasurements:rxns')
    model.ec.eccodes{end} = '';
    noEc = model.ec.rxns{end};
    verifyError(testCase, @() plotKcatDistribution(model, noEc, 'measurements', m, 'visible', false, ...
        'modelAdapter', adapter), 'plotKcatDistribution:noMeasurements')
end

function cleanupPlot(fig, file)
    close(fig)
    if isfile(file)
        delete(file)
    end
end

function writeMeasurements(file, m)
    fid = fopen(file, 'w');
    fprintf(fid, '# %s\nec\tkcat\n', m.release);
    for i = 1:numel(m.ec)
        fprintf(fid, '%s\t%.17g\n', m.ec{i}, m.kcat(i));
    end
    fclose(fid);
end

function m = table_()
    ec = {'1.1.1.1'; '1.1.1.1'; '1.1.1.1'; '1.1.1.2'; '1.1.2.1'; '2.7.1.1'; '2.7.1.1'};
    m = struct('ec', {ec}, 'log10kcat', [0; 1; 2; 3; -1; 2; 2], 'release', 'BRENDA release test');
    m.kcat = 10 .^ m.log10kcat;
end

function m = measurementsFor(model)
    % Two measurements for each EC number of the model.
    ecs = unique(strtrim(split(strjoin(model.ec.eccodes(~cellfun(@isempty, model.ec.eccodes)), ';'), ';')));
    ecs = ecs(~cellfun(@isempty, ecs));
    v = repelem((1:numel(ecs))', 2);
    m = struct('ec', {repelem(ecs, 2)}, 'log10kcat', v, 'kcat', 10 .^ v, 'release', 'BRENDA release test');
end

function testSourceFileRecordsTheEcNumbersItWasMadeFrom_tc0871(testCase)
    % A source file records fingerprints of what it was computed from. When
    % an EC number of the model changes, updateKcatSources reports the file
    % as outdated; a file without the record is not compared.
    [model, adapter, project] = buildProject();
    writeMeasurements(fullfile(project, 'data', 'measurements.tsv'), measurementsFor(model));
    kcatsFromECTree(model, 'modelAdapter', adapter);
    file = fullfile(project, 'data', 'kcats', 'ec_tree.tsv');
    text = fileread(file);
    verifyNotEmpty(testCase, regexp(text, '# inputs: \{"ec":"[0-9a-f]{64}"\}', 'once'))
    changed = model;
    i = find(~cellfun(@isempty, model.ec.eccodes), 1);
    changed.ec.eccodes{i} = '9.9.9.9';
    report = updateKcatSources(model, 'dryRun', true, 'modelAdapter', adapter);
    row = strcmp(report.source, 'ec_tree');
    verifyEqual(testCase, report.status{row}, 'current')
    report = updateKcatSources(changed, 'dryRun', true, 'modelAdapter', adapter);
    verifyEqual(testCase, report.status{row}, 'outdated')
    verifySubstring(testCase, report.note{row}, 'EC numbers')
    fid = fopen(file, 'w');
    fprintf(fid, '%s', regexprep(text, '# inputs:[^\n]*\n', ''));
    fclose(fid);
    report = updateKcatSources(changed, 'dryRun', true, 'modelAdapter', adapter);
    verifyEqual(testCase, report.status{row}, 'current')
    verifySubstring(testCase, report.note{row}, 'no record of its inputs')
end

function testSourceInputsLeaveOutTheStandardEnzyme_tc0876(testCase)
    % The standard enzyme and a reaction that uses it, as getStandardKcat
    % adds them, do not change the fingerprints of the model.
    model = buildProject();
    kinds = {'ec', 'enzymes', 'sequences'};
    before = kcatSourceInputs(model, kinds);
    model.ec.enzymes{end+1} = 'standard';
    model.ec.sequence{end+1} = '';
    model.ec.rxnEnzMat(:, end+1) = 0;
    model.ec.rxns{end+1} = 'Rx';
    model.ec.eccodes{end+1} = '';
    model.ec.rxnEnzMat(end+1, end) = 1;
    verifyEqual(testCase, kcatSourceInputs(model, kinds), before)

    % Without SMILES, the fingerprint is the SHA-256 of an empty text
    if isfield(model, 'metSmiles'), model = rmfield(model, 'metSmiles'); end
    inputs = kcatSourceInputs(model, 'smiles');
    verifyEqual(testCase, inputs.smiles, ...
        'e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855')
end

function [base, adapter, project] = buildProject()
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM','TestGEMAdapter.m'));
    project = tempname;
    copyfile(fullfile(adapter.params.path, 'data'), fullfile(project, 'data'));
    adapter.params.path = project;
    model = getGeckoTestModel();
    base = makeEcModel(model, false, adapter);
    base = getECfromGEM(base);
end
