%run this test case with the command
%results = runtests('kcatAssignmentTests.m')

function tests = kcatAssignmentTests
    tests = functiontests(localfunctions);
end

function testAssignKcatsReproducesChain_tc0079(testCase)
    % The gecko_classic preset gives the same model as the steps it
    % replaces: fuzzyKcatMatching, the DLKcat output, mergeKcats,
    % assignKcatValues, applyCustomKcats, fillKcatsFromIsozymes,
    % getStandardKcat and applyKcatConstraints.
    [base, adapter, project] = buildProject();
    adapter.params.kcat_assignment = struct('preset', 'gecko_classic');
    fuzzy = fuzzyKcatMatching(base, [], adapter);
    dlkcat = kcatsFromDLKcat(base, 'via', 'file', 'save', false, 'modelAdapter', adapter);
    % gecko_classic ranks the specific-activity matches (origin 5 and 6) above DLKcat
    merged = mergeKcats({fuzzy, dlkcat}, {'database_top','dlkcat','database_bottom'}, 'topOriginLimit', 6);
    A = assignKcatValues(base, merged);
    state = warning('off', 'GECKO:deprecatedFunction');
    A = applyCustomKcats(A, 'modelAdapter', adapter);
    warning(state);
    A = fillKcatsFromIsozymes(A);
    A = getStandardKcat(A, 'modelAdapter', adapter);
    A = applyKcatConstraints(A);

    kcatsFromBrenda(base, 'modelAdapter', adapter);
    kcatsFromDLKcat(base, 'modelAdapter', adapter);
    convertCustomKcats(base, 'modelAdapter', adapter);
    [B, decisions, report] = assignKcats(base, 'modelAdapter', adapter);
    verifyEqual(testCase, B.ec.rxns, A.ec.rxns)
    verifyEqual(testCase, B.ec.kcat, A.ec.kcat)
    verifyEqual(testCase, B.ec.source, A.ec.source)
    verifyEqual(testCase, B.S, A.S)
    verifyEqual(testCase, report.preset, 'gecko_classic')
    verifyEqual(testCase, decisions.ecRxn, B.ec.rxns)
    verifyTrue(testCase, isfile(fullfile(project, 'output', [char(base.id) '_kcatDecisions.tsv'])))
end

function testCollectKcatsLeavesModel_tc0080(testCase)
    % collectKcats selects kcats without changing the model; a missing source is
    % reported; custom.tsv is used first.
    [base, adapter, project] = buildProject();
    delete(fullfile(project, 'data', 'customKcats.tsv'));
    adapter.params.kcat_assignment = struct('preset', 'gecko_median');
    kcatsFromBrenda(base, 'modelAdapter', adapter);
    [decisions, report, decided] = collectKcats(base, 'modelAdapter', adapter, 'writeReport', false);
    verifyEqual(testCase, base.ec.kcat, zeros(numel(base.ec.rxns), 1))
    verifyEqual(testCase, report.missing, {'custom', 'dlkcat'})
    verifyTrue(testCase, any(decided.ec.kcat > 0))

    [baseRxns, enz] = getEcRxnKeys(base);
    i = find(strcmp(base.ec.rxns, 'R3'));
    writeLines(fullfile(project, 'data', 'kcats', 'custom.tsv'), {'# source: custom', '# kind: curated', ...
        'rxn	enzymes	kcat	source', sprintf('%s	%s	777	custom', baseRxns{i}, enz{i})});
    decisions = collectKcats(base, 'modelAdapter', adapter, 'writeReport', false);
    verifyEqual(testCase, decisions.kcat(i), 777)
    verifyEqual(testCase, decisions.source{i}, 'custom')
    verifyEqual(testCase, decisions.stage{i}, '1')
end

function testStagesFromToml_tc0081(testCase)
    % Stages from model_adapter.toml, and their errors.
    [base, adapter, project] = buildProject();
    kcatsFromBrenda(base, 'modelAdapter', adapter);
    kcatsFromDLKcat(base, 'modelAdapter', adapter);
    adapter.params.kcat_assignment = struct('stage', struct('action', 'select', ...
        'sources', {{'dlkcat'}}, 'criteria', 'min'), 'isozymes', false, 'standard', false);
    decisions = collectKcats(base, 'modelAdapter', adapter, 'writeReport', false);
    verifyEqual(testCase, unique(decisions.source(decisions.kcat > 0)), {'dlkcat'})
    verifyEqual(testCase, decisions.kcat(strcmp(decisions.ecRxn, 'R2_EXP_1')), 6.5)
    adapter.params.kcat_assignment.preset = 'gecko_median';
    verifyError(testCase, @() collectKcats(base, 'modelAdapter', adapter), 'kcatAssignment:config')
    adapter.params.kcat_assignment = struct('preset', 'gecko_fast');
    verifyError(testCase, @() collectKcats(base, 'modelAdapter', adapter), 'kcatAssignment:config')

    % The same stages read from a TOML file.
    toml = fullfile(project, 'model_adapter.toml');
    writeLines(toml, {'conv_gem = "models/testModel.xml"', 'org_name = "testus testus"', ...
        '[kcat_assignment]', 'isozymes = false', '[[kcat_assignment.stage]]', 'sources = ["dlkcat"]', ...
        'criteria = "min"', '[kcat_sources.brenda]', 'aggregation = "median"'});
    params = loadAdapterParams(toml);
    verifyEqual(testCase, params.kcat_assignment.stage.sources, {'dlkcat'})
    verifyEqual(testCase, params.kcat_assignment.standard, true)
    verifyEqual(testCase, params.kcat_sources.brenda.aggregation, 'median')
end

function testUpdateKcatSources_tc0082(testCase)
    % Missing and outdated sources are gathered; current ones are not.
    [base, adapter, project] = buildProject();
    adapter.params.kcat_assignment = struct('preset', 'gecko_median');
    report = updateKcatSources(base, 'dryRun', true, 'modelAdapter', adapter);
    verifyEqual(testCase, report.source', {'custom','brenda','dlkcat'})
    verifyEqual(testCase, report.status', {'skipped','missing','missing'})
    verifyFalse(testCase, isfolder(fullfile(project, 'data', 'kcats')))
    report = updateKcatSources(base, 'modelAdapter', adapter);
    verifyEqual(testCase, report.status', {'skipped','gathered','gathered'})
    [~, loaded] = loadKcatSource(base, fullfile(project, 'data', 'kcats', 'brenda.tsv'));
    meta = loaded.header;
    verifyEqual(testCase, meta.parameters, '{"aggregation":"median","force_wildcard_level":0}')
    report = updateKcatSources(base, 'modelAdapter', adapter);
    verifyEqual(testCase, report.status', {'skipped','current','current'})
    % gecko_classic asks for the BRENDA maximum: brenda.tsv is outdated.
    adapter.params.kcat_assignment = struct('preset', 'gecko_classic');
    report = updateKcatSources(base, 'dryRun', true, 'modelAdapter', adapter);
    verifyEqual(testCase, report.status{2}, 'outdated')
end

function testGeckoMedianPreset_tc0083(testCase)
    % gecko_median: the BRENDA median, and BRENDA matches beyond origin 4
    % rank below DLKcat.
    [base, adapter] = buildProject();
    adapter.params.kcat_assignment = struct('preset', 'gecko_median');
    fuzzy = kcatsFromBrenda(base, 'aggregation', 'median', 'modelAdapter', adapter);
    dlkcat = kcatsFromDLKcat(base, 'modelAdapter', adapter);
    merged = mergeKcats({fuzzy, dlkcat}, {'database_top','dlkcat','database_bottom'}, 'topOriginLimit', 4);
    A = assignKcatValues(base, merged);
    state = warning('off', 'GECKO:deprecatedFunction');
    A = applyCustomKcats(A, 'modelAdapter', adapter);
    warning(state);
    A = fillKcatsFromIsozymes(A);
    A = getStandardKcat(A, 'modelAdapter', adapter);
    A = applyKcatConstraints(A);
    convertCustomKcats(base, 'modelAdapter', adapter);
    [B, ~, report] = assignKcats(base, 'modelAdapter', adapter, 'writeReport', false);
    verifyEqual(testCase, report.preset, 'gecko_median')
    verifyEqual(testCase, B.ec.kcat, A.ec.kcat)
    verifyEqual(testCase, B.ec.source, A.ec.source)
    verifyEqual(testCase, B.S, A.S)
end

function testRowWithoutEnzymeGetsStandardPseudoenzyme_tc1077(testCase)
    % A reaction whose genes are all missing from uniprot.tsv and kegg.tsv has
    % a row in model.ec without an enzyme. It gets the standard pseudoenzyme,
    % and keeps one row.
    [model, adapter] = projectWithUnmappedGene('R3');
    ec = makeEcModel(model, false, adapter);
    ec = getECfromGEM(ec);
    ec.ec.kcat(:) = 10;
    ec.ec.kcat(strcmp(ec.ec.rxns, 'R3')) = 0;
    verifyEqual(testCase, sum(strcmp(ec.ec.rxns, 'R3')), 1)
    verifyEqual(testCase, full(sum(ec.ec.rxnEnzMat(strcmp(ec.ec.rxns, 'R3'),:) ~= 0)), 0)

    std = getStandardKcat(ec, 'modelAdapter', adapter);
    row = find(strcmp(std.ec.rxns, 'R3'));
    verifyEqual(testCase, numel(row), 1)
    enzymes = std.ec.enzymes(full(std.ec.rxnEnzMat(row,:)) ~= 0);
    verifyEqual(testCase, enzymes, {'standard'})
    verifyEqual(testCase, std.ec.kcat(row), 10)

    con = applyKcatConstraints(std);
    prot = con.mets(startsWith(con.mets, 'prot_') & full(con.S(:,strcmp(con.rxns, 'R3'))) ~= 0);
    verifyEqual(testCase, prot, {'prot_standard'})
end

function testRowWithoutEnzymeOfASpontaneousReactionKeepsItsSource_tc1078(testCase)
    % R4 is spontaneous in the test adapter, so it stays without the standard
    % pseudoenzyme. Its row without an enzyme keeps its kcat and its source,
    % because no kcat constrains it.
    [model, adapter] = projectWithUnmappedGene('R4');
    ec = makeEcModel(model, false, adapter);
    ec = getECfromGEM(ec);
    ec.ec.kcat(:) = 10;
    ec.ec.kcat(strcmp(ec.ec.rxns, 'R4')) = 0;

    std = getStandardKcat(ec, 'modelAdapter', adapter);
    row = find(strcmp(std.ec.rxns, 'R4'));
    verifyEqual(testCase, numel(row), 1)
    verifyEqual(testCase, full(sum(std.ec.rxnEnzMat(row,:) ~= 0)), 0)
    verifyEqual(testCase, std.ec.kcat(row), 0)
    verifyEqual(testCase, std.ec.source{row}, '')
end

function [model, adapter] = projectWithUnmappedGene(rxnId)
% The test model with the gene rule of one reaction replaced by a gene that
% uniprot.tsv and kegg.tsv do not hold.
geckoPath = findGECKOroot;
adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM','TestGEMAdapter.m'));
project = tempname;
copyfile(fullfile(adapter.params.path, 'data'), fullfile(project, 'data'));
adapter.params.path = project;
model = getGeckoTestModel();
model = addGenesRaven(model, struct('genes', {{'G6'}}));
model.grRules{strcmp(model.rxns, rxnId)} = 'G6';
model.rxnGeneMat(strcmp(model.rxns, rxnId), :) = 0;
model.rxnGeneMat(strcmp(model.rxns, rxnId), strcmp(model.genes, 'G6')) = 1;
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
    % DLKcat output for this model.
    rows = {'R2_EXP_1','G1','m1','C','MRAL','12.5'; 'R2_EXP_1','G2','m1','C','MNTD','6.5'; ...
            'R3','G4','m1','C','MDFM','3.25'};
    fid = fopen(fullfile(project, 'data', 'DLKcat.tsv'), 'w');
    fprintf(fid, 'rxns\tgenes\tsubstrates\tsmiles\tsequence\tkcat\n');
    for i = 1:size(rows, 1)
        fprintf(fid, '%s\t%s\t%s\t%s\t%s\t%s\n', rows{i,:});
    end
    fclose(fid);
end

function writeLines(file, lines)
folder = fileparts(file);
if ~isfolder(folder)
    mkdir(folder);
end
fid = fopen(file, 'w');
fprintf(fid, '%s\n', lines{:});
fclose(fid);
end
