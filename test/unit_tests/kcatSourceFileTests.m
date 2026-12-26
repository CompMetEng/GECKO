%run this test case with the command
%results = runtests('kcatSourceFileTests.m')

function tests = kcatSourceFileTests
    tests = functiontests(localfunctions);
end

function testEcTreeEstimateUsesTheEcWithTheDeepestMeasuredClass_tc1050(testCase)
    % None of the EC numbers has measurements of its own: the one whose
    % deepest class with measurements is deepest is used, the first on a tie.
    m = struct('ec', {{'1.1.1.1'; '1.1.1.1'; '1.1.1.2'; '2.7.1.1'}}, 'log10kcat', [1; 2; 3; 0]);
    [v, n, depth, ec] = ecTreeEstimate({'9.9.9.9;1.1.1.9'; '2.7.9.9;1.1.1.9'; '1.1.1.8;1.1.1.9'; ...
        '1.1.1.9;2.7.1.1'}, m, 5);
    verifyEqual(testCase, ec, {'1.1.1.9'; '1.1.1.9'; '1.1.1.8'; '2.7.1.1'})
    verifyEqual(testCase, depth, [3; 3; 3; 4])
    verifyEqual(testCase, n, [0; 0; 0; 1])
    verifyEqual(testCase, v(1), ecTreeEstimate({'1.1.1.9'}, m, 5), 'AbsTol', 1e-12)
end

function testLoadBRENDAdataLeavesOutAKcatOfZero_tc1051(testCase)
    [~, adapter, project] = buildProject(testCase);
    writeLines(fullfile(project, 'data', 'kcat.tsv'), {'# BRENDA release test', ...
        sprintf('ec_code\tsubstrate\torganism\tkcat_max\tkcat_median\tn\treferences'), ...
        sprintf('1.1.1.1\tm1\to1\t10\t0\t2\t*'), sprintf('1.1.1.1\tm1\to2\t10\t5\t2\t*')});
    for filter = [true false]
        KCATcell = loadBRENDAdata('modelAdapter', adapter, 'kcatAggregation', 'median', ...
            'filterOutlierKcats', filter);
        verifyEqual(testCase, KCATcell{4}, 5)
        KCATcell = loadBRENDAdata('modelAdapter', adapter, 'kcatAggregation', 'max', ...
            'filterOutlierKcats', filter);
        verifyEqual(testCase, KCATcell{4}, [10; 10])
    end
end

function testMeasurementsWithoutARelease_tc1052(testCase)
    % A measurement table without the release line, and one given as a
    % structure without the field release.
    [model, adapter, project] = buildProject(testCase);
    file = fullfile(project, 'data', 'measurements.tsv');
    expected = loadBrendaMeasurements('modelAdapter', adapter);
    writeLines(file, {regexprep(fileread(file), {'^[^\n]*\n', '\n$'}, '')});
    m = loadBrendaMeasurements('modelAdapter', adapter);
    verifyEqual(testCase, m.kcat, expected.kcat)
    verifyEqual(testCase, m.ec, expected.ec)
    evalc('kcatsFromECTree(model, ''measurements'', rmfield(m, ''release''), ''modelAdapter'', adapter);');
    verifyTrue(testCase, isfile(fullfile(project, 'data', 'kcats', 'ec_tree.tsv')))
end

function testKcatsFromHomologsNeedsAWholeNumberK_tc1053(testCase)
    [model, adapter] = buildProject(testCase);
    for k = {0, -1, 1.5, NaN, Inf, [1 2]}
        verifyError(testCase, @() kcatsFromHomologs(model, 'k', k{1}, 'modelAdapter', adapter), ...
            'kcatsFromHomologs:k')
    end
end

function testUpdateKcatSourcesReadsTheReleaseOfACompressedTable_tc1054(testCase)
    [status, ~] = system('xz --version');
    assumeEqual(testCase, status, 0)
    [model, adapter, project] = buildProject(testCase);
    evalc('kcatsFromECTree(model, ''k'', 5, ''modelAdapter'', adapter);');
    file = fullfile(project, 'data', 'measurements.tsv');
    row = ecTreeRow(model, adapter);
    verifyEqual(testCase, row.status, {'current'})
    writeLines(file, {strrep(regexprep(fileread(file), '\n$', ''), 'BRENDA release test', 'BRENDA release test2')});
    verifyEqual(testCase, system(sprintf('xz -f "%s"', file)), 0)
    row = ecTreeRow(model, adapter);
    verifyEqual(testCase, row.status, {'outdated'})
    verifySubstring(testCase, row.note{1}, 'BRENDA release test2')
end

function testUpdateKcatSourcesFileOfASubsetIsOutdated_tc1055(testCase)
    [model, adapter] = buildProject(testCase);
    evalc('kcatsFromECTree(model, ''k'', 5, ''ecRxns'', [1 2], ''modelAdapter'', adapter);');
    row = ecTreeRow(model, adapter);
    verifyEqual(testCase, row.status, {'outdated'})
    verifyEqual(testCase, row.note, {sprintf('gathered for 2 of the %d reactions', numel(model.ec.rxns))})
    evalc('kcatsFromECTree(model, ''k'', 5, ''modelAdapter'', adapter);');
    row = ecTreeRow(model, adapter);
    verifyEqual(testCase, row.status, {'current'})
end

function testDLKcatRunRecordBelongsToItsOutput_tc1056(testCase)
    % DLKcat_run.txt holds the number of reactions of a Docker run and the
    % size of its output. It is used for that output, not for a DLKcat.tsv
    % that has replaced it.
    [model, adapter, project] = buildProject(testCase); %#ok<ASGLU>
    data = fullfile(project, 'data');
    writeLines(fullfile(data, 'DLKcat.tsv'), {sprintf('R2_EXP_1\tG1\tm1\tsmiles\tseq\t12.5')});
    output = dir(fullfile(data, 'DLKcat.tsv'));
    for bytes = [output.bytes, output.bytes + 1]
        writeLines(fullfile(data, 'DLKcat_run.txt'), {'ecRxns: 3', sprintf('bytes: %d', bytes)});
        evalc('kcatsFromDLKcat(model, ''via'', ''file'', ''modelAdapter'', adapter);');
        header = fileread(fullfile(data, 'kcats', 'dlkcat.tsv'));
        verifyEqual(testCase, contains(header, '"ec_rxns":3'), bytes == output.bytes)
    end
end

function testFailedOkpSubmissionKeepsTheStoredResult_tc1057(testCase)
    % Without an API key the new job cannot be submitted: the result of the
    % earlier job and its job file stay.
    [model, adapter, project] = buildProject(testCase);
    data = fullfile(project, 'data');
    withApiKey(testCase, '');
    writeLines(fullfile(data, 'OKP_job_dlkcat.txt'), {'jobId: old1', 'method: DLKcat', 'resultOf: old1'});
    writeLines(fullfile(data, 'OKP_output_dlkcat.csv'), {'earlier result'});
    failed = false;
    try
        kcatsFromOKP(model, 'method', 'DLKcat', 'resubmit', true, 'modelAdapter', adapter);
    catch
        failed = true;
    end
    verifyTrue(testCase, failed)
    verifyEqual(testCase, strtrim(fileread(fullfile(data, 'OKP_output_dlkcat.csv'))), 'earlier result')
    verifySubstring(testCase, fileread(fullfile(data, 'OKP_job_dlkcat.txt')), 'jobId: old1')
end

function testWaitingForAnOkpJobEnds_tc1058(testCase)
    % webread reports a job that never finishes, toc more than one hour, and
    % pause raises an error, as the call has to return without waiting.
    [model, adapter, project] = buildProject(testCase);
    withApiKey(testCase, 'ak_test');
    writeLines(fullfile(project, 'data', 'OKP_job_dlkcat.txt'), {'jobId: job1', 'method: DLKcat'});
    stubDir = tempname;
    mkdir(stubDir);
    writeLines(fullfile(stubDir, 'webread.m'), {'function out = webread(varargin)', ...
        'out = struct(''status'', ''running'');', 'end'});
    writeLines(fullfile(stubDir, 'toc.m'), {'function t = toc(varargin)', 't = 3601;', 'end'});
    writeLines(fullfile(stubDir, 'pause.m'), {'function pause(varargin)', ...
        'error(''test:pause'', ''pause was called'');', 'end'});
    addpath(stubDir, '-begin');
    cleanupStub = onCleanup(@() removeStub(stubDir));
    [~, kcatList, done] = evalc(['kcatsFromOKP(model, ''method'', ''DLKcat'', ''wait'', true, ' ...
        '''modelAdapter'', adapter)']);
    delete(cleanupStub)
    verifyFalse(testCase, done)
    verifyEmpty(testCase, kcatList)
end

function testDLKcatInputHasNoPairWithoutSequence_tc1059(testCase)
    % A script in place of Docker keeps the input file and gives each row a
    % kcat of 1.5.
    assumeTrue(testCase, isunix && ~ismac, 'The docker script needs Linux.')
    [model, adapter] = buildProject(testCase);
    model.metSmiles = repmat({'CC(=O)CC'}, numel(model.mets), 1);
    model.ec.sequence = repmat({'MKVLAAG'}, numel(model.ec.enzymes), 1);
    pairs = extractEnzymeSubstratePairs(model, 'modelAdapter', adapter);
    noSequence = pairs.protein(1);
    model.ec.sequence{noSequence} = '';
    binDir = tempname;
    mkdir(binDir);
    captured = fullfile(binDir, 'captured.tsv');
    writeLines(fullfile(binDir, 'docker'), {'#!/bin/bash', ...
        'if [ "$1" = "--version" ]; then echo "Docker version 0.0"; exit 0; fi', ...
        'while [ $# -gt 0 ]; do if [ "$1" = "-v" ]; then mount="${2%:/data}"; fi; shift; done', ...
        ['cp "$mount/tempDLKcat.tsv" "' captured '"'], ...
        'awk -F''\t'' -v OFS=''\t'' ''{ $NF = "1.5"; print }'' "$mount/tempDLKcat.tsv" > "$mount/tempDLKcatOutput.tsv"'});
    system(['chmod +x "' fullfile(binDir, 'docker') '"']);
    oldPath = getenv('PATH');
    testCase.addTeardown(@() rmdir(binDir, 's'))
    testCase.addTeardown(@() setenv('PATH', oldPath))
    setenv('PATH', [binDir ':' oldPath]);
    evalc('kcatsFromDLKcat(model, ''via'', ''docker'', ''save'', false, ''modelAdapter'', adapter);');
    rows = cellfun(@(l) strsplit(l, '\t', 'CollapseDelimiters', false), ...
        strsplit(strtrim(fileread(captured)), newline), 'UniformOutput', false);
    verifyEqual(testCase, numel(rows), sum(pairs.protein ~= noSequence))
    verifyEqual(testCase, unique(cellfun(@(r) r{5}, rows, 'UniformOutput', false)), {'MKVLAAG'})
end

function testFileOfASubsetOfAJobIsNotGatheredAgain_tc1068(testCase)
    % A dlkcat file that holds the prediction for some of the reactions stays
    % outdated with the call that gathers it for all of them, and is not
    % gathered again: gathering reads the same prediction.
    [model, adapter, project] = buildProject(testCase);
    adapter.params.kcat_assignment = struct('preset', 'gecko_median');
    data = fullfile(project, 'data');
    writeLines(fullfile(data, 'DLKcat.tsv'), {sprintf('R2_EXP_1\tG1\tm1\tsmiles\tseq\t12.5')});
    output = dir(fullfile(data, 'DLKcat.tsv'));
    writeLines(fullfile(data, 'DLKcat_run.txt'), {'ecRxns: 1', sprintf('bytes: %d', output.bytes)});
    evalc('kcatsFromDLKcat(model, ''via'', ''file'', ''modelAdapter'', adapter);');
    file = fullfile(data, 'kcats', 'dlkcat.tsv');
    before = fileread(file);
    withApiKey(testCase, ''); % gathering it again would need an API key
    [~, report] = evalc('updateKcatSources(model, ''modelAdapter'', adapter)');
    row = report(strcmp(report.source, 'dlkcat'), :);
    verifyEqual(testCase, row.status, {'outdated'})
    verifySubstring(testCase, row.note{1}, sprintf('gathered for 1 of the %d reactions', numel(model.ec.rxns)))
    verifySubstring(testCase, row.note{1}, 'run DLKcat for all reactions')
    verifyEqual(testCase, fileread(file), before)
end

function testKcatsFromECTreeChecksItsReactions_tc1069(testCase)
    % ecRxns takes names, and an index or a name the model does not have is
    % an error. The file records the number of reactions it was made for.
    [model, adapter, project] = buildProject(testCase);
    names = model.ec.rxns(1:2); %#ok<NASGU>
    evalc('kcatsFromECTree(model, ''ecRxns'', names, ''modelAdapter'', adapter);');
    verifySubstring(testCase, fileread(fullfile(project, 'data', 'kcats', 'ec_tree.tsv')), '"ec_rxns":2')
    verifyError(testCase, @() kcatsFromECTree(model, 'ecRxns', {'no_such_reaction'}, ...
        'modelAdapter', adapter), 'kcatsFromECTree:ecRxns')
    verifyError(testCase, @() kcatsFromECTree(model, 'ecRxns', numel(model.ec.rxns) + 1, ...
        'modelAdapter', adapter), 'kcatsFromECTree:ecRxns')
    verifyError(testCase, @() kcatsFromECTree(model, 'ecRxns', true(2, 1), ...
        'modelAdapter', adapter), 'kcatsFromECTree:ecRxns')
end

function testKcatsFromBrendaRecordsTheReactionsItWasMadeFor_tc1070(testCase)
    % An index that occurs twice is one reaction.
    [model, adapter, project] = buildProject(testCase);
    evalc(['kcatsFromBrenda(model, ''ecRxns'', [1 1], ''saveAs'', ''brenda_subset'', ' ...
        '''modelAdapter'', adapter);']);
    verifySubstring(testCase, fileread(fullfile(project, 'data', 'kcats', 'brenda_subset.tsv')), '"ec_rxns":1')
end

function testMeasurementsWithWindowsLineEnds_tc1071(testCase)
    % A measurement table written on Windows has the same columns and values
    % as one with Unix line ends.
    [~, adapter, project] = buildProject(testCase);
    file = fullfile(project, 'data', 'measurements.tsv');
    expected = loadBrendaMeasurements('modelAdapter', adapter);
    windows = strrep(regexprep(fileread(file), sprintf('\r'), ''), newline, sprintf('\r\n'));
    fid = fopen(file, 'w');
    fwrite(fid, windows);
    fclose(fid);
    m = loadBrendaMeasurements('modelAdapter', adapter);
    verifyEqual(testCase, fieldnames(m), fieldnames(expected))
    last = fieldnames(expected);
    last = last{end - 1}; % the last column, before the release field
    verifyEqual(testCase, m.(last), expected.(last))
end

function testDLKcatInputWithoutAnySequence_tc1072(testCase)
    % Without a sequence DLKcat has no input, which is said before it runs.
    assumeTrue(testCase, isunix && ~ismac, 'The docker script needs Linux.')
    [model, adapter] = buildProject(testCase);
    model.ec.sequence = repmat({''}, numel(model.ec.enzymes), 1);
    binDir = tempname;
    mkdir(binDir);
    writeLines(fullfile(binDir, 'docker'), {'#!/bin/bash', 'echo "Docker version 0.0"'});
    system(['chmod +x "' fullfile(binDir, 'docker') '"']);
    oldPath = getenv('PATH');
    testCase.addTeardown(@() rmdir(binDir, 's'))
    testCase.addTeardown(@() setenv('PATH', oldPath))
    setenv('PATH', [binDir ':' oldPath]);
    verifyError(testCase, @() kcatsFromDLKcat(model, 'via', 'docker', 'save', false, ...
        'modelAdapter', adapter), 'kcatsFromDLKcat:noSequence')
end

function row = ecTreeRow(model, adapter) %#ok<INUSD>
    [~, report] = evalc('updateKcatSources(model, ''dryRun'', true, ''modelAdapter'', adapter)');
    row = report(strcmp(report.source, 'ec_tree'), :);
end

function withApiKey(testCase, key)
    oldKey = getenv('OKP_API_KEY');
    testCase.addTeardown(@() setenv('OKP_API_KEY', oldKey))
    setenv('OKP_API_KEY', key);
end

function removeStub(stubDir)
    if isfolder(stubDir)
        rmpath(stubDir);
        clear webread toc pause
        rmdir(stubDir, 's');
    end
end

function writeLines(file, lines)
    fid = fopen(file, 'w');
    fprintf(fid, '%s\n', lines{:});
    fclose(fid);
end

function [model, adapter, project] = buildProject(testCase)
    % A copy of the test project with a measurement table
    unitTests = fullfile(findGECKOroot, 'test', 'unit_tests');
    adapter = ModelAdapterManager.getAdapter(fullfile(unitTests, 'ecTestGEM', 'TestGEMAdapter.m'));
    project = tempname;
    copyfile(fullfile(adapter.params.path, 'data'), fullfile(project, 'data'));
    testCase.addTeardown(@() rmdir(project, 's'))
    copyfile(fullfile(unitTests, 'ecTestGEM', 'data', 'homologFixture', 'measurements.tsv'), ...
        fullfile(project, 'data', 'measurements.tsv'));
    adapter.params.path = project;
    adapter.params.kcat_assignment = struct('preset', 'brenda_ec_tree');
    model = makeEcModel(getGeckoTestModel(), false, adapter);
    model = getECfromGEM(model);
end
