%run this test case with the command
%results = runtests('kcatReviewTests.m')

function tests = kcatReviewTests
    tests = functiontests(localfunctions);
end

function testReviewKcatAssignmentSkipsReactionsWithoutAKcat_tc1060(testCase)
    % Rows with a kcat of 0 or NaN have no assignment: they are neither
    % reported nor counted as a repeated value.
    ids = cellstr(strcat('r_', string(1:6)))';
    findings = reviewKcatAssignment(ids, [0;0;0;0;0;NaN], repmat({'brenda'}, 6, 1), ...
        repmat({'1.1.1.1'}, 6, 1), 'ecStats', statsFor('1.1.1.1'), 'repeatMin', 5);
    verifyEqual(testCase, height(findings), 0)
end

function testReviewKcatAssignmentEcWithoutDatabaseRows_tc1061(testCase)
    stats = statsFor('1.1.1.1');
    findings = reviewKcatAssignment({'r_1'}, 7, {'brenda'}, {'9.9.9.9'}, 'ecStats', stats);
    verifySubstring(testCase, findings.checks{1}, 'no-ec-evidence')
    % A partial EC number is no claim about a measured EC number.
    verifyEqual(testCase, height(reviewKcatAssignment({'r_1'}, 7, {'brenda'}, {'9.9.9.-'}, ...
        'ecStats', stats)), 0)
    % Without a database nothing is flagged.
    verifyEqual(testCase, height(reviewKcatAssignment({'r_1'}, 7, {'brenda'}, {'9.9.9.9'})), 0)
end

function testReviewKcatAssignmentUnknownInclude_tc1062(testCase)
    verifyError(testCase, @() reviewKcatAssignment({'r_1'}, 7, {'standard'}, {'1.1.1.1'}, ...
        'include', {'standard'}), 'reviewKcatAssignment:include')
    findings = reviewKcatAssignment({'r_1'}, 1e-5, {'standard'}, {'1.1.1.1'}, ...
        'include', 'standard-fallback');
    verifySubstring(testCase, findings.checks{1}, 'standard-fallback')
end

function testMergeKcatsAndCollectKcatsGroupTheRows_tc1063(testCase)
    % For every reaction mergeKcats keeps all rows of its best tier, also when
    % a reaction has several rows of that tier and when its rows sit in two
    % lists.
    brenda = struct('source', 'brenda', 'rxns', {{'r_1'; 'r_1'; 'r_2'; 'r_2'}}, ...
        'kcats', [10; 20; 30; 40], 'wildcardLvl', [0; 0; 0; 0], 'origin', [1; 5; 1; 2]);
    dlkcat = struct('source', 'dlkcat', 'rxns', {{'r_1'; 'r_2'; 'r_3'}}, 'kcats', [5; 6; 7]);
    tiers = {'database_top', 'dlkcat', 'database_bottom'};
    merged = mergeKcats({brenda, dlkcat}, tiers, 'topOriginLimit', 4);
    % r_1 keeps its one database_top row, r_2 both of them, r_3 its dlkcat row.
    verifyEqual(testCase, merged.rxns, {'r_1'; 'r_2'; 'r_2'; 'r_3'})
    verifyEqual(testCase, merged.kcats, [10; 30; 40; 7])
    % A row whose turnover number is not above zero is left out before the
    % grouping, so r_1 falls back to its dlkcat row. The kept rows keep the
    % order of the input lists.
    brenda.kcats = [0; 20; 30; 40];
    merged = mergeKcats({brenda, dlkcat}, tiers, 'topOriginLimit', 4);
    verifyEqual(testCase, merged.rxns, {'r_2'; 'r_2'; 'r_1'; 'r_3'})
    verifyEqual(testCase, merged.kcats, [30; 40; 5; 7])
end

function testCollectKcatsCountsCandidatesPerReaction_tc1064(testCase)
    % The candidate count and the spread of the decisions of collectKcats are
    % those of the merged list of the test project.
    geckoPath = findGECKOroot;
    addpath(fullfile(geckoPath, 'test', 'unit_tests'));
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath, 'test', 'unit_tests', ...
        'ecTestGEM', 'TestGEMAdapter.m'));
    project = tempname;
    copyfile(fullfile(adapter.params.path, 'data'), fullfile(project, 'data'));
    testCase.addTeardown(@() rmdir(project, 's'))
    adapter.params.path = project;
    adapter.params.kcat_assignment = struct('preset', 'gecko_median');
    % collectKcats does not read the GECKO 3 custom kcats file of the project.
    delete(fullfile(project, 'data', 'customKcats.tsv'))
    model = getECfromGEM(makeEcModel(getGeckoTestModel(), false, adapter));
    [~, fuzzy] = evalc('kcatsFromBrenda(model, ''aggregation'', ''median'', ''modelAdapter'', adapter)');
    [~, dlkcat] = evalc('kcatsFromDLKcat(model, ''via'', ''file'', ''modelAdapter'', adapter)');
    tiers = {'database_top', 'dlkcat', 'database_bottom'};
    merged = mergeKcats({fuzzy, dlkcat}, tiers, 'topOriginLimit', 4);
    [~, decisions] = evalc('collectKcats(model, ''modelAdapter'', adapter, ''writeReport'', false)');
    verifyTrue(testCase, any(decisions.candidates > 0))
    for i = find(decisions.candidates > 0)'
        values = merged.kcats(strcmp(merged.rxns, decisions.ecRxn{i}) & merged.kcats > 0);
        verifyEqual(testCase, decisions.candidates(i), numel(values))
        verifyEqual(testCase, decisions.spreadLog10(i), log10(max(values)) - log10(min(values)), ...
            'AbsTol', 1e-12)
    end
end

function stats = statsFor(ec)
    stats = containers.Map('KeyType', 'char', 'ValueType', 'any');
    stats(ec) = struct('nKcat', 5, 'kcatMax', 100, 'kcatMedian', 50, 'values', [50; 100], 'nSa', 0);
end
