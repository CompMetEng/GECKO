%run this test case with the command
%results = runtests('kcatContractTests.m')

function tests = kcatContractTests
    tests = functiontests(localfunctions);
end

function testCollectKcatsCountsEachSourceFileOnce_tc0300(testCase)
    % database_top and database_bottom both read brenda.tsv, which has an
    % empty log10_sd (NaN) column: the file is one list, so R3 has the two
    % values of the file as candidates, not four.
    [model, adapter, project] = kcatProject();
    adapter.params.kcat_assignment = struct('isozymes', false, 'standard', false, 'stage', ...
        struct('action', 'select', 'sources', {{'database_top', 'database_bottom'}}));
    [baseRxns, enz] = getEcRxnKeys(model);
    i = find(strcmp(model.ec.rxns, 'R3'));
    writeLines(fullfile(project, 'data', 'kcats', 'brenda.tsv'), {'# source: brenda', ...
        sprintf('rxn\tenzymes\tsubstrate\tkcat\tlog10_sd\tsource\tdetail'), ...
        sprintf('%s\t%s\tm1\t5\t\tbrenda\twc=0; origin=1', baseRxns{i}, enz{i}), ...
        sprintf('%s\t%s\tm1\t20\t\tbrenda\twc=0; origin=1', baseRxns{i}, enz{i})});
    decisions = collectKcats(model, 'modelAdapter', adapter, 'writeReport', false);
    row = strcmp(decisions.ecRxn, 'R3');
    verifyEqual(testCase, decisions.kcat(row), 20)
    verifyEqual(testCase, decisions.candidates(row), 2)
    verifyEqual(testCase, decisions.spreadLog10(row), log10(4), 'AbsTol', 1e-12)
end

function testMergeKcatsMatchesOkpTaggedSources_tc0301(testCase)
    % The OKP- tag is dropped for matching: OKP-BRENDA is an exact database
    % hit and OKP-CataPro matches the priority entry catapro; the rows keep
    % their labels and are kept over DLKcat.
    list = struct('source', 'x', 'rxns', {{'A'; 'A'; 'B'; 'B'}}, 'kcats', [3; 9; 4; 9], ...
        'kcatSource', {{'OKP-BRENDA'; 'DLKcat'; 'OKP-CataPro'; 'DLKcat'}});
    merged = mergeKcats({list}, {'database_exact', 'catapro', 'dlkcat'});
    verifyEqual(testCase, merged.rxns, {'A'; 'B'})
    verifyEqual(testCase, merged.kcats, [3; 4])
    verifyEqual(testCase, merged.kcatSource, {'OKP-BRENDA'; 'OKP-CataPro'})
end

function testLoadKcatSourceQuotedRows_tc0302(testCase)
    % A row of empty quoted fields is blank and a quoted comment is a
    % comment; a field that opens a quote and does not close it is an error.
    [model, ~, project] = kcatProject();
    file = fullfile(project, 'odd.tsv');
    writeLines(file, {'# source: odd', sprintf('rxn\tenzymes\tkcat\tsource'), ...
        sprintf('R3\tP4\t25\todd'), '"# a quoted comment"', sprintf('""\t""\t""\t""'), ...
        sprintf('R5\tP5\t30\todd')});
    [list, report] = loadKcatSource(model, file);
    verifyEqual(testCase, numel(report.records.kcat), 2)
    verifyEmpty(testCase, report.invalid)
    writeLines(file, {'# source: odd', sprintf('rxn\tenzymes\tkcat\tsource'), ...
        sprintf('R3\tP4\t25\todd'), '"# a comment that was quoted'});
    verifyError(testCase, @() loadKcatSource(model, file), 'loadKcatSource:quote')
    writeLines(file, {'# source: odd', sprintf('rxn\tenzymes\tkcat\tsource'), ...
        sprintf('"R3\tP4\t25\todd')});
    verifyError(testCase, @() loadKcatSource(model, file), 'loadKcatSource:quote')
end

function testKcatsFromDLKcatKcatFields_tc0303(testCase)
    % A kcat field that is not a finite number ('inf', '1.2.3', 'NA', 'None')
    % drops the row before the reactions are checked; a file without a
    % number raises.
    [model, adapter, project] = kcatProject();
    file = fullfile(project, 'data', 'DLKcat.tsv');
    head = sprintf('rxns\tgenes\tsubstrates\tsmiles\tsequence\tkcat');
    row = @(r, s, k) sprintf('%s\tG1\t%s\tsmiles\tseq\t%s', r, s, k);
    read = @() kcatsFromDLKcat(model, 'via', 'file', 'save', false, 'modelAdapter', adapter);

    writeLines(file, {head, row('R2_EXP_1', 'm1', '12.5'), row('R2_EXP_2', 'm1', 'inf'), ...
        row('R2_EXP_2', 'm1', '1.2.3')});
    kcatList = read();
    verifyEqual(testCase, kcatList.rxns, {'R2_EXP_1'})
    verifyEqual(testCase, kcatList.kcats, 12.5)

    writeLines(file, {head, row('R2_EXP_1', 'm1', 'None'), row('R2_EXP_2', 'm1', 'None')});
    verifyError(testCase, read, 'readDLKcatOutput:noKcats')

    writeLines(file, {head, row('R2_EXP_1', 'm1', '12.5'), row('NOTAREACTION_EXP_1', 'm1', 'NA')});
    kcatList = read();
    verifyEqual(testCase, kcatList.rxns, {'R2_EXP_1'})

    writeLines(file, {head, row('R2_EXP_1', 'm1', '12.5'), row('NOTAREACTION_EXP_1', 'm1', '7')});
    verifyError(testCase, read, 'readDLKcatOutput:unknownReaction')
end

function testKcatsFromDLKcatUnknownSubstrate_tc0304(testCase)
    % A row with a substrate that is not in the model is left out with a
    % warning.
    [model, adapter, project] = kcatProject();
    file = fullfile(project, 'data', 'DLKcat.tsv');
    writeLines(file, {sprintf('rxns\tgenes\tsubstrates\tsmiles\tsequence\tkcat'), ...
        sprintf('R2_EXP_1\tG1\tm1\tsmiles\tseq\t12.5'), sprintf('R2_EXP_2\tG1\tNOTAREALMETABOLITE\tsmiles\tseq\t7')});
    verifyWarning(testCase, @() kcatsFromDLKcat(model, 'via', 'file', 'save', false, 'modelAdapter', adapter), ...
        'readDLKcatOutput:unknownSubstrate')
    state = warning('off', 'readDLKcatOutput:unknownSubstrate');
    restore = onCleanup(@() warning(state));
    kcatList = kcatsFromDLKcat(model, 'via', 'file', 'save', false, 'modelAdapter', adapter);
    verifyEqual(testCase, kcatList.rxns, {'R2_EXP_1'})
end

function testKcatAssignmentConfigRejectsInvalidValues_tc0306(testCase)
    % An empty preset, a criteria that is not one of the lower case names
    % and a stage whose sources is not a list raise.
    config = @(a) kcatAssignmentConfig(struct('kcat_assignment', a));
    verifyError(testCase, @() config(struct('preset', '')), 'kcatAssignment:config')
    verifyError(testCase, @() config(struct('stage', struct('sources', 'custom'))), 'kcatAssignment:config')
    verifyError(testCase, @() config(struct('stage', struct('sources', {{'custom'}}, 'criteria', 'Median'))), ...
        'kcatAssignment:config')
    verifyError(testCase, @() config(struct('stage', struct('sources', {{'custom'}}, 'criteria', 'med'))), ...
        'kcatAssignment:config')
    c = config(struct('stage', struct('sources', {{'custom'}}, 'criteria', 'median')));
    verifyEqual(testCase, c.stages.criteria, 'median')
    verifyEqual(testCase, config(struct()).preset, 'brenda_ec_tree')
end

function testEcTreeEstimateRejectsNaNK_tc0307(testCase)
    m = struct('ec', {{'1.1.1.1'; '1.1.1.1'}}, 'log10kcat', [1; 2]);
    verifyError(testCase, @() ecTreeEstimate({'1.1.1.1'}, m, NaN), 'ecTreeEstimate:k')
end

function testKcatsFromECTreeSubset_tc0308(testCase)
    % An ecRxns that is given and selects no reaction is an error; a
    % reaction named twice gives one row.
    [model, adapter] = kcatProject();
    ecs = unique(strtrim(split(strjoin(model.ec.eccodes(~cellfun(@isempty, model.ec.eccodes)), ';'), ';')));
    ecs = ecs(~cellfun(@isempty, ecs));
    v = repelem((1:numel(ecs))', 2);
    m = struct('ec', {repelem(ecs, 2)}, 'log10kcat', v, 'kcat', 10 .^ v, 'release', 'BRENDA release test');
    withEc = find(~cellfun(@isempty, model.ec.eccodes));
    verifyGreaterThanOrEqual(testCase, numel(withEc), 2)
    everything = kcatsFromECTree(model, 'measurements', m, 'save', false, 'modelAdapter', adapter);
    verifyEqual(testCase, numel(everything.rxns), numel(withEc))
    verifyError(testCase, @() kcatsFromECTree(model, 'measurements', m, 'save', false, ...
        'modelAdapter', adapter, 'ecRxns', []), 'kcatsFromECTree:ecRxns')
    verifyError(testCase, @() kcatsFromECTree(model, 'measurements', m, 'save', false, ...
        'modelAdapter', adapter, 'ecRxns', false(numel(model.ec.rxns), 1)), 'kcatsFromECTree:ecRxns')
    twice = kcatsFromECTree(model, 'measurements', m, 'save', false, 'modelAdapter', adapter, ...
        'ecRxns', [withEc(1); withEc(2); withEc(2)]);
    verifyEqual(testCase, twice.rxns, model.ec.rxns(withEc(1:2)))
end

function testGetStandardKcatExchangeAndPseudoReactions_tc0309(testCase)
    % R7 consumes two metabolites and produces none: an exchange reaction,
    % without the standard enzyme. R8 is named like a pseudoreaction in
    % another letter case. R6 is an ordinary reaction without a GPR.
    adapter = ModelAdapterManager.getAdapter(fullfile(findGECKOroot, 'test', 'unit_tests', 'ecTestGEM', 'TestGEMAdapter.m'));
    model = loadConventionalGEM('modelAdapter', adapter);
    toAdd.rxns      = {'R6'; 'R7'; 'R8'};
    toAdd.rxnNames  = {'R6'; 'R7'; 'Biomass Pseudoreaction'};
    toAdd.equations = {'m1[c] => m2[c]'; 'm1[c] + m2[c] =>'; 'm1[c] => m2[c]'};
    toAdd.grRules   = {''; ''; ''};
    model = addRxns(model, toAdd, 3);
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);
    ecModel.ec.kcat(:) = 10;
    evalc('ecModel = getStandardKcat(ecModel, ''modelAdapter'', adapter);');
    verifyTrue(testCase, ismember('R6', ecModel.ec.rxns))
    verifyFalse(testCase, ismember('R7', ecModel.ec.rxns))
    verifyFalse(testCase, ismember('R8', ecModel.ec.rxns))
end

function testGetStandardKcatLightModelTwice_tc0310(testCase)
    % The standard pseudoenzyme of a light model is not added again, and the
    % second call gives the first call's result.
    adapter = ModelAdapterManager.getAdapter(fullfile(findGECKOroot, 'test', 'unit_tests', 'ecTestGEM', 'TestGEMAdapter.m'));
    model = loadConventionalGEM('modelAdapter', adapter);
    toAdd.rxns      = {'R6'};
    toAdd.equations = {'m1[c] => m2[c]'};
    toAdd.grRules   = {''};
    model = addRxns(model, toAdd, 3);
    ecModel = makeEcModel(model, true, adapter);
    ecModel = getECfromGEM(ecModel);
    ecModel.ec.kcat(:) = 10;
    evalc('first = getStandardKcat(ecModel, ''modelAdapter'', adapter);');
    evalc('second = getStandardKcat(first, ''modelAdapter'', adapter);');
    verifyEqual(testCase, sum(strcmp(second.ec.enzymes, 'standard')), 1)
    verifyEqual(testCase, sort(second.ec.rxns), sort(first.ec.rxns))
    verifyEqual(testCase, sort(second.ec.kcat), sort(first.ec.kcat))
end

function testAssignKcatValuesWritesSourceWithMatchDetail_tc0311(testCase)
    % ec.source is the source in lower case snake_case, followed by the
    % wildcard level and origin of a BRENDA match in brackets, as geckopy
    % writes it.
    [model, ~] = kcatProject();
    rxns = model.ec.rxns(1:4);
    kcatList = struct('source', 'x', 'rxns', {rxns}, 'kcats', [5; 6; 7; 8], ...
        'kcatSource', {{'BRENDA'; 'DLKcat'; 'OKP-CataPro'; 'brenda'}}, ...
        'wildcardLvl', [0; NaN; NaN; 2], 'origin', [1; NaN; 3; NaN]);
    model = assignKcatValues(model, kcatList);
    verifyEqual(testCase, model.ec.source(1:4), {'brenda (wc=0, origin=1)'; 'dlkcat'; 'okp_catapro'; 'brenda (wc=2)'})
end

function testResolveTunableContextMatchesSourceBeforeDetail_tc0312(testCase)
    % A source with a detail is in the group of its name: 'brenda (wc=0,
    % origin=1)' in brenda and 'combined (sd=0.10, n=2)' in combined, with
    % that group's width; a source that no group names keeps the default.
    [model, ~] = kcatProject();
    model.ec.kcat(1:4) = 10;
    model.ec.source(1:4) = {'brenda (wc=0, origin=1)'; 'combined (sd=0.10, n=2)'; 'DLKcat'; 'other (x)'};
    params = struct('kcatSources', {{'brenda', 'combined', 'dlkcat'}}, 'kcatGroups', {{'brenda', 'combined', 'dlkcat'}}, 'sigma0logSource', [0.2; 0.3; 0.4], ...
        'sigma0logDefault', 0.5, 'tieIsozymes', false);
    mask = false(numel(model.ec.rxns), 1);
    mask(1:4) = true;
    [~, ~, ~, groups, sigma0log] = resolveTunableContext(model, params, mask);
    verifyEqual(testCase, groups, {'brenda'; 'combined'; 'dlkcat'; 'unlabelled'})
    verifyEqual(testCase, sigma0log, [0.2; 0.3; 0.4; 0.5])
end

function testAssignKcatsTwiceGivesTheFirstModel_tc0900(testCase)
    % custom.tsv gives R3 a kcat of 10 and nothing else has a kcat, so the
    % standard kcat is 10, R1 and R1_REV (no GPR) get a row of the standard
    % enzyme, and the other rows of the model get 10 as well. The ec rows
    % are those of the conventional model plus these two after each call, in a full and in a light model, and the second call
    % gives the same ec, S and bounds as the first.
    for light = [false true]
        [model, adapter, project] = kcatProject(light);
        adapter.params.kcat_assignment = struct('isozymes', false, 'standard', true, 'stage', ...
            struct('action', 'select', 'sources', {{'custom'}}));
        [baseRxns, enz] = getEcRxnKeys(model);
        i = find(endsWith(model.ec.rxns, 'R3'));
        writeLines(fullfile(project, 'data', 'kcats', 'custom.tsv'), {'# source: custom', '# kind: curated', ...
            sprintf('rxn\tenzymes\tkcat\tsource'), sprintf('%s\t%s\t10\tcustom', baseRxns{i}, enz{i})});
        evalc('first = assignKcats(model, ''modelAdapter'', adapter, ''writeReport'', false);');
        evalc('second = assignKcats(first, ''modelAdapter'', adapter, ''writeReport'', false);');
        verifyEqual(testCase, numel(first.ec.rxns), numel(model.ec.rxns) + 2)
        verifyEqual(testCase, sum(strcmp(second.ec.enzymes, 'standard')), 1)
        verifyEqual(testCase, second.ec.rxns, first.ec.rxns)
        verifyEqual(testCase, second.ec.kcat, first.ec.kcat)
        verifyEqual(testCase, second.ec.source, first.ec.source)
        verifyEqual(testCase, second.ec.enzymes, first.ec.enzymes)
        verifyEqual(testCase, full(second.ec.rxnEnzMat), full(first.ec.rxnEnzMat))
        verifyEqual(testCase, second.rxns, first.rxns)
        verifyEqual(testCase, second.mets, first.mets)
        verifyEqual(testCase, full(second.S), full(first.S))
        verifyEqual(testCase, second.lb, first.lb)
        verifyEqual(testCase, second.ub, first.ub)
    end
end

function testGetStandardKcatSecondCallDoesNotCountItsOwnRows_tc0901(testCase)
    % R2_EXP_1 and R2_EXP_2 have kcat 1000 and R3 and R5 have kcat 1. R1,
    % R2 and the isozymes are in subSystem SubA, R3 and R5 in SubB. With the
    % threshold 3 SubA has 2 real kcats, so R1 gets the median of all four
    % kcats, (1 + 1000) / 2 = 500.5. In a second call the standard row of R1
    % is removed before the kcats are counted: SubA still has 2 and R1 keeps
    % 500.5 (counted, the row would make 3 and give the median 1000).
    adapter = ModelAdapterManager.getAdapter(fullfile(findGECKOroot, 'test', 'unit_tests', 'ecTestGEM', 'TestGEMAdapter.m'));
    ecModel = makeEcModel(getGeckoTestModel(), false, adapter);
    ecModel = getECfromGEM(ecModel);
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns, 'R2_EXP_1')) = 1000;
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns, 'R2_EXP_2')) = 1000;
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns, 'R3')) = 1;
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns, 'R5')) = 1;
    ecModel.ec.source(:) = {'manual'};
    ecModel.subSystems = repmat({{''}}, size(ecModel.rxns));
    ecModel.subSystems(ismember(ecModel.rxns, {'R1', 'R2_EXP_1', 'R2_EXP_2'})) = {{'SubA'}};
    ecModel.subSystems(ismember(ecModel.rxns, {'R3', 'R5'})) = {{'SubB'}};
    evalc('first = getStandardKcat(ecModel, ''modelAdapter'', adapter, ''threshold'', 3, ''fillZeroKcat'', false);');
    evalc('second = getStandardKcat(first, ''modelAdapter'', adapter, ''threshold'', 3, ''fillZeroKcat'', false);');
    verifyEqual(testCase, first.ec.kcat(strcmp(first.ec.rxns, 'R1')), 500.5)
    verifyEqual(testCase, second.ec.kcat(strcmp(second.ec.rxns, 'R1')), 500.5)
    verifyEqual(testCase, second.ec.rxns, first.ec.rxns)
    verifyEqual(testCase, second.ec.kcat, first.ec.kcat)
    verifyEqual(testCase, full(second.ec.rxnEnzMat), full(first.ec.rxnEnzMat))
    verifyEqual(testCase, full(second.S), full(first.S))
    verifyEqual(testCase, second.lb, first.lb)
    verifyEqual(testCase, second.ub, first.ub)
end

function testGetStandardKcatReactionAddedLaterGetsStandardKcat_tc0902(testCase)
    % NEW1 has a GPR (G4) and no ec row, and is added after the ec rows, so
    % its position among the reactions with a GPR differs from its position
    % in model.rxns. The reactions that get the standard enzyme are R1 and
    % R1_REV (no GPR) and NEW1; R4 is spontaneous, S1 and S2 are exchange reactions,
    % and the usage_prot_ reactions are not candidates.
    adapter = ModelAdapterManager.getAdapter(fullfile(findGECKOroot, 'test', 'unit_tests', 'ecTestGEM', 'TestGEMAdapter.m'));
    ecModel = makeEcModel(getGeckoTestModel(), false, adapter);
    ecModel = getECfromGEM(ecModel);
    ecModel.ec.kcat(:) = 10;
    ecModel.ec.source(:) = {'manual'};
    toAdd.rxns = {'NEW1'};
    toAdd.rxnNames = {'NEW1'};
    toAdd.equations = {'m1[c] => m2[c]'};
    toAdd.grRules = {'G4'};
    ecModel = addRxns(ecModel, toAdd, 3);
    evalc('[ecModel, rxnsMissingGPR] = getStandardKcat(ecModel, ''modelAdapter'', adapter);');
    verifyEqual(testCase, sort(rxnsMissingGPR), {'NEW1'; 'R1'; 'R1_REV'})
    verifyTrue(testCase, ismember('NEW1', ecModel.ec.rxns))
    verifyFalse(testCase, any(startsWith(ecModel.ec.rxns, 'usage_prot_')))
end

function testCollectKcatsCustomRowsAreCustomWhateverTheLabel_tc0903(testCase)
    % R3 has the custom kcat 777 labelled brenda and R5 has 55 labelled
    % Sabio-RK. Both rows are custom kcats and are used.
    [model, adapter, project] = kcatProject();
    adapter.params.kcat_assignment = struct('isozymes', false, 'standard', false, 'stage', ...
        struct('action', 'select', 'sources', {{'custom'}}));
    [baseRxns, enz] = getEcRxnKeys(model);
    i3 = find(strcmp(model.ec.rxns, 'R3'));
    i5 = find(strcmp(model.ec.rxns, 'R5'));
    writeLines(fullfile(project, 'data', 'kcats', 'custom.tsv'), {'# source: custom', '# kind: curated', ...
        sprintf('rxn\tenzymes\tkcat\tsource'), sprintf('%s\t%s\t777\tbrenda', baseRxns{i3}, enz{i3}), ...
        sprintf('%s\t%s\t55\tSabio-RK', baseRxns{i5}, enz{i5})});
    decisions = collectKcats(model, 'modelAdapter', adapter, 'writeReport', false);
    verifyEqual(testCase, decisions.kcat([i3 i5]), [777; 55])
    verifyEqual(testCase, decisions.source([i3 i5]), {'custom'; 'custom'})
    verifyEqual(testCase, decisions.stage([i3 i5]), {'1'; '1'})
end

function testCollectKcatsEmptySourceColumnIsCustom_tc0904(testCase)
    % R3 has the custom kcat 77 and an empty source column: the row is used
    % and ec.source reads custom.
    [model, adapter, project] = kcatProject();
    adapter.params.kcat_assignment = struct('isozymes', false, 'standard', false, 'stage', ...
        struct('action', 'select', 'sources', {{'custom'}}));
    [baseRxns, enz] = getEcRxnKeys(model);
    i = find(strcmp(model.ec.rxns, 'R3'));
    writeLines(fullfile(project, 'data', 'kcats', 'custom.tsv'), {'# source: custom', '# kind: curated', ...
        sprintf('rxn\tenzymes\tkcat\tsource'), sprintf('%s\t%s\t77\t', baseRxns{i}, enz{i})});
    decisions = collectKcats(model, 'modelAdapter', adapter, 'writeReport', false);
    verifyEqual(testCase, decisions.kcat(i), 77)
    verifyEqual(testCase, decisions.source{i}, 'custom')
end

function testRemoveStandardKcatLightModelClearsPoolCoefficients_tc0905(testCase)
    % In a light model R3 has the kcat 10 and the standard kcat gives R1 and
    % the other reactions without a kcat the standard kcat. After
    % removeStandardKcat only R3 has a prot_pool coefficient, -MW / (10 * 3600)
    % with the MW of P4 in g/mmol, and R1, which has no ec row, has none.
    [model, adapter] = kcatProject(true);
    model.ec.kcat(endsWith(model.ec.rxns, 'R3')) = 10;
    model.ec.source(:) = {'manual'};
    evalc('model = getStandardKcat(model, ''modelAdapter'', adapter);');
    model = applyKcatConstraints(model);
    model = removeStandardKcat(model);
    pool = strcmp(model.mets, 'prot_pool');
    withPool = model.rxns(full(model.S(pool, :)) ~= 0);
    withPool = withPool(~startsWith(withPool, 'prot_pool'));
    verifyEqual(testCase, withPool, {'R3'})
    mw = model.ec.mw(strcmp(model.ec.enzymes, 'P4'));
    verifyEqual(testCase, full(model.S(pool, strcmp(model.rxns, 'R3'))), -mw / (10 * 3600), 'AbsTol', 1e-12)
end

function testAssignKcatValuesIgnoresNaN_tc0906(testCase)
    % The kcats of R3 are NaN, 4 and 6. NaN is no kcat: the mean is
    % (4 + 6) / 2 = 5 and the maximum is 6. A current NaN kcat counts as
    % not assigned for overwrite false and ifHigher.
    [model, ~] = kcatProject();
    i = find(strcmp(model.ec.rxns, 'R3'));
    kcatList = struct('source', 'x', 'rxns', {{'R3'; 'R3'; 'R3'}}, 'kcats', [NaN; 4; 6]);
    verifyEqual(testCase, assignKcatValues(model, kcatList, 'criteria', 'mean').ec.kcat(i), 5)
    verifyEqual(testCase, assignKcatValues(model, kcatList, 'criteria', 'max').ec.kcat(i), 6)
    model.ec.kcat(i) = NaN;
    verifyEqual(testCase, assignKcatValues(model, kcatList, 'overwrite', 'false').ec.kcat(i), 6)
    verifyEqual(testCase, assignKcatValues(model, kcatList, 'overwrite', 'ifHigher').ec.kcat(i), 6)
end

function testKcatAssignmentConfigRejectsBareDatabaseTokens_tc0907(testCase)
    % brenda, sabio_rk and an unknown database_ tier select no row of a
    % select stage; database_top is a tier.
    config = @(sources) kcatAssignmentConfig(struct('kcat_assignment', ...
        struct('stage', struct('action', 'select', 'sources', {sources}))));
    verifyError(testCase, @() config({'custom', 'brenda'}), 'kcatAssignment:config')
    verifyError(testCase, @() config({'sabio_rk'}), 'kcatAssignment:config')
    verifyError(testCase, @() config({'database_best'}), 'kcatAssignment:config')
    c = config({'custom', 'database_exact', 'database_top', 'database_bottom', 'ec_tree'});
    verifyEqual(testCase, c.stages.files, {'custom', 'database_exact', 'database_top', 'database_bottom', 'ec_tree'})
end

function testCollectKcatsWithoutKcatSourceFilesRaisesError_tc0908(testCase)
    % The stage names dlkcat, which has no file in data/kcats: no reaction
    % has a kcat, so there is no standard kcat. The error names the folder.
    [model, adapter, project] = kcatProject();
    adapter.params.kcat_assignment = struct('isozymes', false, 'standard', true, 'stage', ...
        struct('action', 'select', 'sources', {{'dlkcat'}}));
    try
        evalc('collectKcats(model, ''modelAdapter'', adapter, ''writeReport'', false);');
        error('collectKcats should have raised an error')
    catch err
        verifyEqual(testCase, err.identifier, 'collectKcats:noKcat')
        verifyTrue(testCase, contains(err.message, fullfile(project, 'data', 'kcats')))
    end
    adapter.params.kcat_assignment.standard = false;
    evalc('decisions = collectKcats(model, ''modelAdapter'', adapter, ''writeReport'', false);');
    verifyTrue(testCase, all(decisions.kcat == 0))
end

function testReviewKcatAssignmentLightIsozymesAreOneReaction_tc0909(testCase)
    % 001_R2 and 002_R2 are the isozymes of one reaction: the kcat 5 is
    % used for 1 reaction, which is below repeatMin 2, so there is no finding.
    % The full model ids give the same result.
    fullIds = reviewKcatAssignment({'R2_EXP_1'; 'R2_EXP_2'}, [5; 5], {'custom'; 'custom'}, {'1.1.1.1'; '1.1.1.1'}, 'repeatMin', 2);
    light = reviewKcatAssignment({'001_R2'; '002_R2'}, [5; 5], {'custom'; 'custom'}, {'1.1.1.1'; '1.1.1.1'}, 'repeatMin', 2);
    verifyEqual(testCase, height(fullIds), 0)
    verifyEqual(testCase, height(light), 0)
end

function testApplyKcatConstraintsUnknownReactionFullModel_tc0910(testCase)
    % An identifier that is not in model.ec.rxns raises an error in a full
    % model, as in a light model.
    [model, ~] = kcatProject();
    model.ec.kcat(:) = 10;
    verifyError(testCase, @() applyKcatConstraints(model, {'R3', 'NOPE'}), 'applyKcatConstraints:unknownReaction')
    model = applyKcatConstraints(model, {'R3'});
    verifyTrue(testCase, any(model.S(:, strcmp(model.rxns, 'R3')) ~= 0))
end

function testCollectKcatsSourceNameThatIsNoFieldName_tc0911(testCase)
    % The source my-src is a file name that saveKcatSource accepts and no
    % valid field name: R3 gets its kcat 10, and report.sources has the
    % field my_src.
    [model, adapter, project] = kcatProject();
    adapter.params.kcat_assignment = struct('isozymes', false, 'standard', false, 'stage', ...
        struct('action', 'select', 'sources', {{'my-src'}}));
    [baseRxns, enz] = getEcRxnKeys(model);
    i = find(strcmp(model.ec.rxns, 'R3'));
    writeLines(fullfile(project, 'data', 'kcats', 'my-src.tsv'), {'# source: my-src', ...
        sprintf('rxn\tenzymes\tkcat\tsource'), sprintf('%s\t%s\t10\tmy-src', baseRxns{i}, enz{i})});
    [decisions, report] = collectKcats(model, 'modelAdapter', adapter, 'writeReport', false);
    verifyEqual(testCase, decisions.kcat(i), 10)
    verifyTrue(testCase, isfield(report.sources, 'my_src'))
end

function [model, adapter, project] = kcatProject(light)
    if nargin < 1
        light = false;
    end
    adapter = ModelAdapterManager.getAdapter(fullfile(findGECKOroot, 'test', 'unit_tests', 'ecTestGEM', 'TestGEMAdapter.m'));
    project = tempname;
    copyfile(fullfile(adapter.params.path, 'data'), fullfile(project, 'data'));
    delete(fullfile(project, 'data', 'customKcats.tsv'));
    mkdir(fullfile(project, 'data', 'kcats'));
    adapter.params.path = project;
    model = makeEcModel(getGeckoTestModel(), light, adapter);
    model = getECfromGEM(model);
end

function writeLines(file, lines)
    fid = fopen(file, 'w');
    fprintf(fid, '%s\n', lines{:});
    fclose(fid);
end
