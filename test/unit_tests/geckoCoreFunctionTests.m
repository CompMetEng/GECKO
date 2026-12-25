%run this test case with the command
%results = runtests('geckoCoreFunctionTests.m')

function tests = geckoCoreFunctionTests
    tests = functiontests(localfunctions);
end

%code for writing the PhylDistStruct file for testing
%phylDistStruct = struct();
%phylDistStruct.ids = {'tst';'fls'};
%phylDistStruct.names = {'testus testus';'testus falsus'};
%phylDistStruct.distMat = [0 1; 1 0];
%save(fullfile(geckoPath,'test','unit_tests','ecTestGEM','data','PhylDist.mat'), 'phylDistStruct')


function testmakeEcModelFullModel_tc0001(testCase)
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    
    %check that the ec model is
    %1) Expanded as expected
    %The reactions are sorted, so they come in alphabetical order here
    %Check rxns
    [expRxns,expMetNames,expS] = getBaseExpTstEcModelProperties();
    verifyEqual(testCase,ecModel.rxns,expRxns)
    %check mets
    verifyEqual(testCase,ecModel.metNames,expMetNames)
    %check S matrix
    verifyEqual(testCase,ecModel.S,expS)
    
    %2) Check the ec structure
    expEcRxns = {'R2_EXP_1';'R2_EXP_2';'R2_REV_EXP_1';'R2_REV_EXP_2';'R3';'R5'};
    verifyEqual(testCase,ecModel.ec.rxns,expEcRxns)
    verifyEqual(testCase,length(ecModel.ec.rxns),length(ecModel.ec.kcat)) % The kcats etc. are not set here, will be set later in the workflow
    verifyEqual(testCase,length(ecModel.ec.rxns),length(ecModel.ec.source))
    verifyEqual(testCase,length(ecModel.ec.rxns),length(ecModel.ec.notes))
    expEccodes = {'1.1.1.1';'1.1.1.1';'1.1.1.1';'1.1.1.1';'1.1.2.1';'1.1.1.3'}; %these are not set here, so should be empty - only check length
    verifyEqual(testCase,length(ecModel.ec.eccodes),length(expEccodes))
    expEcGenes = {'G1';'G2';'G3';'G4';'G5'};
    verifyEqual(testCase,ecModel.ec.genes,expEcGenes)
    expEnzymes = {'P1';'P2';'P3';'P4';'P5'};
    verifyEqual(testCase,ecModel.ec.enzymes,expEnzymes)
    expMW = [10000;20000;30000;40000;50000];
    verifyEqual(testCase,ecModel.ec.mw,expMW)
    expSequence = {'MRAL';'MNTD';'MSYN';'MDFM';'MLFK'};
    verifyEqual(testCase,ecModel.ec.sequence,expSequence);
    verifyEqual(testCase,length(expEcGenes),length(ecModel.ec.concs))
    expRxnEnzMat = sparse(length(expEcRxns),length(expEcGenes));
    expRxnEnzMat(1,1:2) = 1;
    expRxnEnzMat(2,3) = 1;
    expRxnEnzMat(3,1:2) = 1;
    expRxnEnzMat(4,3) = 1;
    expRxnEnzMat(5,4) = 1;
    expRxnEnzMat(6,5) = 1;
    verifyEqual(testCase,ecModel.ec.rxnEnzMat,full(expRxnEnzMat)) %TODO: should it be sparse of full?
end

function testmakeEcModelLightModel_tc0002(testCase)
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, true, adapter);
    
    %check that the ec model is
    %1) Expanded as expected
    %The reactions are sorted, so they come in alphabetical order here
    %Check rxns
    expRxns = [model.rxns;'R1_REV';'R2_REV';'prot_pool_exchange'];
    verifyEqual(testCase,ecModel.rxns,expRxns)
    %check mets
    expMetNames = [model.metNames;'prot_pool'];
    verifyEqual(testCase,ecModel.metNames,expMetNames)
    %check S matrix (forward prot_pool_exchange: -> prot_pool, coeff +1)
    expS = [model.S model.S(:,2:3)*-1 sparse(length(model.mets),1);sparse(1,length(ecModel.rxns)-1) 1];
    verifyEqual(testCase,ecModel.S,expS)
    
    %2) Check the ec structure
    expEcRxns = {'001_R2';'002_R2';'001_R3';'001_R5';'001_R2_REV';'002_R2_REV'};
    verifyEqual(testCase,ecModel.ec.rxns,expEcRxns)
    verifyEqual(testCase,length(ecModel.ec.rxns),length(ecModel.ec.kcat)) % The kcats etc. are not set here, will be set later in the workflow
    verifyEqual(testCase,length(ecModel.ec.rxns),length(ecModel.ec.source))
    verifyEqual(testCase,length(ecModel.ec.rxns),length(ecModel.ec.notes))
    expEccodes = {'1.1.1.1';'1.1.1.1';'1.1.2.1';'1.1.1.3';'1.1.1.1';'1.1.1.1'}; %these are not set here, so should be empty - only check length
    verifyEqual(testCase,length(ecModel.ec.eccodes),length(expEccodes))
    expEcGenes = {'G1';'G2';'G3';'G4';'G5'};
    verifyEqual(testCase,ecModel.ec.genes,expEcGenes)
    expEnzymes = {'P1';'P2';'P3';'P4';'P5'};
    verifyEqual(testCase,ecModel.ec.enzymes,expEnzymes)
    expMW = [10000;20000;30000;40000;50000];
    verifyEqual(testCase,ecModel.ec.mw,expMW)
    expSequence = {'MRAL';'MNTD';'MSYN';'MDFM';'MLFK'};
    verifyEqual(testCase,ecModel.ec.sequence,expSequence);
    verifyEqual(testCase,length(expEcGenes),length(ecModel.ec.concs))
    expRxnEnzMat = sparse(length(expEcRxns),length(expEcGenes));
    expRxnEnzMat(1,1:2) = 1;
    expRxnEnzMat(2,3) = 1;
    expRxnEnzMat(3,4) = 1;
    expRxnEnzMat(4,5) = 1;
    expRxnEnzMat(5,1:2) = 1;
    expRxnEnzMat(6,3) = 1;
    verifyEqual(testCase,ecModel.ec.rxnEnzMat,full(expRxnEnzMat)) %TODO: should it be sparse of full?
end

function testapplyComplexDataFullModel_tc0003(testCase)
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    ecModel = applyComplexData(ecModel, [], adapter, false);
    
    expRxnEnzMat = sparse(6, 5);
    expRxnEnzMat(1,1:2) = [1 2];
    expRxnEnzMat(2,3) = 1;
    expRxnEnzMat(3,1:2) = [1 2];
    expRxnEnzMat(4,3) = 1;
    expRxnEnzMat(5,4) = 1;
    expRxnEnzMat(6,5) = 1;
    verifyEqual(testCase,ecModel.ec.rxnEnzMat,full(expRxnEnzMat)) %TODO: should it be sparse of full?
end

function testapplyComplexDataLightModel_tc0004(testCase)
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, true, adapter);
    ecModel = applyComplexData(ecModel, [], adapter, false);
    
    expRxnEnzMat = sparse(6, 5);
    expRxnEnzMat(1,1:2) = [1 2];
    expRxnEnzMat(2,3) = 1;
    expRxnEnzMat(3,4) = 1;
    expRxnEnzMat(4,5) = 1;
    expRxnEnzMat(5,1:2) = [1 2];
    expRxnEnzMat(6,3) = 1;
    verifyEqual(testCase,ecModel.ec.rxnEnzMat,full(expRxnEnzMat)) %TODO: should it be sparse of full?
end

%For both full and light
function testsetProtPoolSize_tc0005(testCase)
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    ecModel = setProtPoolSize(ecModel, [], [], [], adapter);
    verifyEqual(testCase,ecModel.ub(length(ecModel.rxns)),1000)
    ecModel = setProtPoolSize(ecModel, 1, 5, 1);
    verifyEqual(testCase,ecModel.ub(length(ecModel.rxns)),5000)

    %light
    ecModel = makeEcModel(model, true, adapter);
    ecModel = setProtPoolSize(ecModel, [], [], [], adapter);
    verifyEqual(testCase,ecModel.ub(length(ecModel.rxns)),1000)
    ecModel = setProtPoolSize(ecModel, 1, 5, 1);
    verifyEqual(testCase,ecModel.ub(length(ecModel.rxns)),5000)
end

%For both full and light
function testgetECfromGEM_tc0006(testCase)
    % Verifies getECfromGEM copies EC codes from the conventional GEM's
    % model.eccodes into ecModel.ec.eccodes, for both the full and light
    % ecModel variants, either for every ec.rxns entry (ecRxns omitted) or
    % only for a caller-supplied logical/index subset (ecRxns given), with
    % all excluded entries left empty.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    ecModel2 = getECfromGEM(ecModel);
    expEccodes = {'1.1.1.1';'1.1.1.1';'1.1.1.1';'1.1.1.1';'1.1.2.1';'1.1.1.3'};
    verifyEqual(testCase,ecModel2.ec.eccodes,expEccodes)
    %for selected rxns only
    ecModel2 = getECfromGEM(ecModel,ismember(ecModel.ec.rxns, {'R2_EXP_1';'R3'}));
    expEccodes = {'1.1.1.1';'';'';'';'1.1.2.1';''};
    verifyEqual(testCase,ecModel2.ec.eccodes,expEccodes)
    
    %light
    ecModel = makeEcModel(model, true, adapter);
    ecModel2 = getECfromGEM(ecModel);
    expEccodes = {'1.1.1.1';'1.1.1.1';'1.1.2.1';'1.1.1.3';'1.1.1.1';'1.1.1.1'};
    verifyEqual(testCase,ecModel2.ec.eccodes,expEccodes)
    %for selected rxns only
    ecModel2 = getECfromGEM(ecModel,ismember(ecModel.ec.rxns, {'001_R2';'001_R3'}));
    expEccodes = {'1.1.1.1';'';'1.1.2.1';'';'';''};
    verifyEqual(testCase,ecModel2.ec.eccodes,expEccodes)

    %without a model.eccodes field: a warning and empty EC numbers
    ecModel = makeEcModel(model, false, adapter);
    ecModel = rmfield(ecModel,'eccodes');
    verifyWarning(testCase,@() getECfromGEM(ecModel),'getECfromGEM:noEccodes')
    warning('off','getECfromGEM:noEccodes')
    ecModel2 = getECfromGEM(ecModel);
    warning('on','getECfromGEM:noEccodes')
    verifyEqual(testCase,ecModel2.ec.eccodes,repmat({''},6,1))
end

%For both full and light
function testgetECfromDatabase_tc0007(testCase)
    % Verifies getECfromDatabase looks up EC codes from KEGG/UniProt data
    % (via loadDatabases, in 'display' mode so results are not written back
    % to model files) and stores them in ecModel.ec.eccodes, for both the
    % full and light ecModel variants, either for every ec.rxns entry
    % (ecRxns omitted) or only for a caller-supplied logical/index subset
    % (ecRxns given), with all excluded entries left empty.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    ecModel2 = getECfromDatabase(ecModel, [], 'display', adapter);
    expEccodes = {'1.1.1.1';'1.1.1.1';'1.1.1.1';'1.1.1.1';'1.1.2.1';'1.1.1.3'};
    verifyEqual(testCase,ecModel2.ec.eccodes,expEccodes)
    %for selected rxns only
    ecModel2 = getECfromDatabase(ecModel, ismember(ecModel.ec.rxns, {'R2_EXP_1';'R3'}),'display', adapter);
    expEccodes = {'1.1.1.1';'';'';'';'1.1.2.1';''};
    verifyEqual(testCase,ecModel2.ec.eccodes,expEccodes)
    
    %light
    ecModel = makeEcModel(model, true, adapter);
    ecModel2 = getECfromDatabase(ecModel, [], 'display', adapter);
    expEccodes = {'1.1.1.1';'1.1.1.1';'1.1.2.1';'1.1.1.3';'1.1.1.1';'1.1.1.1'};
    verifyEqual(testCase,ecModel2.ec.eccodes,expEccodes)
    %for selected rxns only
    ecModel2 = getECfromDatabase(ecModel, ismember(ecModel.ec.rxns, {'001_R2';'001_R3'}), 'display', adapter);
    expEccodes = {'1.1.1.1';'';'1.1.2.1';'';'';''};
    verifyEqual(testCase,ecModel2.ec.eccodes,expEccodes)
end

function testModelAdapterManager_tc0008(testCase)
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    verifyTrue(testCase,~isempty(adapter))
    ModelAdapterManager.setDefault(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    verifyTrue(testCase,~isempty(ModelAdapterManager.getDefault()))
    ModelAdapterManager.setDefault([]);
    verifyTrue(testCase,isempty(ModelAdapterManager.getDefault()))
end

function testsaveECModel_tc0009(testCase)
    % Round-trips an ecModel through saveEcModel/loadEcModel and verifies the
    % reloaded model matches the original, then verifies loadConventionalGEM
    % reproduces the underlying conventional GEM, aside from the
    % annotation/date/description/version fields it does not restore and the
    % geneShortNames field, which depends on the RAVEN version.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    saveEcModel(ecModel, [], adapter);
    loadedEcModel = loadEcModel([],adapter);
    delete(fullfile(adapter.params.path,'models','ecModel.yml'));
    verifyEqual(testCase, loadedEcModel.annotation.gecko_format, '4')
    verifyTrue(testCase, startsWith(loadedEcModel.annotation.generator, 'GECKO '))
    loadedEcModel.annotation = rmfield(loadedEcModel.annotation, {'gecko_format', 'generator', 'note'});
    verifyEqual(testCase, ecModel, loadedEcModel)

    % Test loading of conventional GEM
    evalc('loadedModel = loadConventionalGEM('''',adapter);'); % Avoid throwing or warnings
    model=rmfield(model,{'annotation','date','description','version'});
    if isfield(loadedModel,'geneShortNames')
        loadedModel=rmfield(loadedModel,'geneShortNames');
    end
    verifyEqual(testCase, model, loadedModel)
end

function testsaveECModelRxnWithoutEnzymes_tc0700(testCase)
    % An ec reaction without enzymes is written without an enzymes entry;
    % loadEcModel returns a zero row in rxnEnzMat for it and keeps its id,
    % kcat and source. The two forms that earlier versions wrote for it, a
    % content-less "enzymes: !!omap" and "enzymes: !!omap []", load the same.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    ecModel = makeEcModel(getGeckoTestModel(), false, adapter);
    k = find(full(sum(ecModel.ec.rxnEnzMat ~= 0, 2)) > 0, 1);
    ecModel.ec.rxnEnzMat(k,:) = 0;
    ecModel.ec.source{k} = 'standard';
    file = fullfile(adapter.params.path,'models','ecModel.yml');
    testCase.addTeardown(@() delete(file));
    saveEcModel(ecModel, [], adapter);
    lines = strsplit(fileread(file), newline, 'CollapseDelimiters', false);
    ecStart = find(strcmp(lines, '- ec-rxns:'), 1);
    start = ecStart + find(strcmp(strtrim(lines(ecStart+1:end)), ['- id: ' ecModel.ec.rxns{k}]), 1);
    verifyNotEmpty(testCase, start)
    % the entry is followed by the next "- !!omap" or by the next section
    stop = start + find(~startsWith(lines(start+1:end), '    '), 1);
    entry = lines(start:stop-1);
    verifyFalse(testCase, any(contains(entry, 'enzymes')))
    verifyTrue(testCase, any(contains(entry, 'source: standard')))
    verifyEqual(testCase, nnz(contains(lines, '!!omap []')), 0)

    forms = {'    - enzymes: !!omap', '    - enzymes: !!omap []'};
    for i = 0:numel(forms)
        if i > 0
            old = [lines(1:start), forms(i), lines(start+1:end)];
            fid = fopen(file, 'w');
            fprintf(fid, '%s', strjoin(old, newline));
            fclose(fid);
        end
        loaded = loadEcModel([], adapter);
        verifyEqual(testCase, loaded.ec.rxns, ecModel.ec.rxns)
        verifyEqual(testCase, loaded.ec.kcat, ecModel.ec.kcat, 'AbsTol', 1e-9)
        verifyEqual(testCase, loaded.ec.source, ecModel.ec.source)
        verifyEqual(testCase, full(loaded.ec.rxnEnzMat), full(ecModel.ec.rxnEnzMat))
        verifyTrue(testCase, all(loaded.ec.rxnEnzMat(k,:) == 0))
    end
end

function testfuzzyKcatMatchingMedian_tc0060(testCase)
    % Verifies that kcatAggregation selects which BRENDA aggregate is used.
    % The fixture records a different median from the max for every triple,
    % so a median run must return the median column throughout, while the
    % matching itself -- which triple is chosen, at which wildcard level and
    % origin -- is unchanged.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);

    kcatListMax = fuzzyKcatMatching(ecModel, 'ecRxns', [], ...
        'modelAdapter', adapter, 'kcatAggregation', 'max');
    verifyEqual(testCase, kcatListMax.kcats, [1;1;10;10;100;1])

    kcatListMedian = fuzzyKcatMatching(ecModel, 'ecRxns', [], ...
        'modelAdapter', adapter, 'kcatAggregation', 'median');
    verifyEqual(testCase, kcatListMedian.kcats, [0.5;0.5;4;4;40;0.5])

    % Only the values change; the matching does not.
    verifyEqual(testCase, kcatListMedian.rxns, kcatListMax.rxns)
    verifyEqual(testCase, kcatListMedian.eccodes, kcatListMax.eccodes)
    verifyEqual(testCase, kcatListMedian.wildcardLvl, kcatListMax.wildcardLvl)
    verifyEqual(testCase, kcatListMedian.origin, kcatListMax.origin)

    % Without an argument the aggregate of the default preset (median) is
    % used, and an unknown value is refused.
    kcatListDefault = fuzzyKcatMatching(ecModel, [], adapter);
    verifyEqual(testCase, kcatListDefault.kcats, kcatListMedian.kcats)
    verifyError(testCase, @() fuzzyKcatMatching(ecModel, 'ecRxns', [], ...
        'modelAdapter', adapter, 'kcatAggregation', 'mean'), ...
        'fuzzyKcatMatching:invalidKcatAggregation')

    % Leading positional arguments may be followed by name-value pairs.
    kcatListMixed = fuzzyKcatMatching(ecModel, [], adapter, ...
        'kcatAggregation', 'median');
    verifyEqual(testCase, kcatListMixed.kcats, kcatListMedian.kcats)
end

function testfuzzyKcatMatching_tc0010(testCase)
    % Verifies fuzzyKcatMatching against ecTestGEM's fixture BRENDA data, for
    % both the full and light ecModel variants and for both the complete
    % ec.rxns set (ecRxns omitted) and a caller-supplied subset (ecRxns
    % given). Checks the returned kcats, substrates, eccodes, wildcardLvl and
    % origin fields, confirming that a substrate match is preferred over an
    % organism match and that a wildcarded EC match is used only as a last
    % resort.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    adapter.params.kcat_sources.brenda.aggregation = 'max'; % the default preset's median is not what this test reads
    model = getGeckoTestModel();
    %First all rxns, full model
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);
    kcatListLightFuzzy = fuzzyKcatMatching(ecModel, [], adapter);
    expKcats = [1;1;10;10;100;1];%substrate is more important than organism, and wildcard comes last
    verifyEqual(testCase,kcatListLightFuzzy.kcats, expKcats)
    expEcRxns = {'R2_EXP_1';'R2_EXP_2';'R2_REV_EXP_1';'R2_REV_EXP_2';'R3';'R5'};
    verifyEqual(testCase,kcatListLightFuzzy.rxns, expEcRxns)
    verifyEqual(testCase,kcatListLightFuzzy.substrates, {{'m1'};{'m1'};{'m2'};{'m2'};{'m1'};{'m2'}})
    verifyEqual(testCase,kcatListLightFuzzy.eccodes, {'1.1.1.1';'1.1.1.1';'1.1.1.1';'1.1.1.1';'1.1.2.1';'1.1.1.3'})
    verifyEqual(testCase,kcatListLightFuzzy.wildcardLvl, [0;0;0;0;1;1])
    verifyEqual(testCase,kcatListLightFuzzy.origin, [1;1;2;2;3;3])
    %Some rxns, full model
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);
    kcatListLightFuzzy = fuzzyKcatMatching(ecModel, ismember(ecModel.ec.rxns,{'R2_REV_EXP_1'}), adapter);
    expKcats = [10];%substrate is more important than organism, and wildcard comes last
    verifyEqual(testCase,kcatListLightFuzzy.kcats, expKcats)
    expEcRxns = {'R2_REV_EXP_1'};
    verifyEqual(testCase,kcatListLightFuzzy.rxns, expEcRxns)
    verifyEqual(testCase,kcatListLightFuzzy.substrates, {{'m2'}})
    verifyEqual(testCase,kcatListLightFuzzy.eccodes, {'1.1.1.1'})
    verifyEqual(testCase,kcatListLightFuzzy.wildcardLvl, [0])
    verifyEqual(testCase,kcatListLightFuzzy.origin, [2])
    
    %all rxns, light model
    ecModel = makeEcModel(model, true, adapter);
    ecModel = getECfromGEM(ecModel);
    kcatListLightFuzzy = fuzzyKcatMatching(ecModel, [], adapter);
    expKcats = [1;1;100;1;10;10];%substrate is more important than organism, and wildcard comes last
    verifyEqual(testCase,kcatListLightFuzzy.kcats, expKcats)
    expEcRxns = {'001_R2';'002_R2';'001_R3';'001_R5';'001_R2_REV';'002_R2_REV'};
    verifyEqual(testCase,kcatListLightFuzzy.rxns, expEcRxns)
    verifyEqual(testCase,kcatListLightFuzzy.substrates, {{'m1'};{'m1'};{'m1'};{'m2'};{'m2'};{'m2'}})
    verifyEqual(testCase,kcatListLightFuzzy.eccodes, {'1.1.1.1';'1.1.1.1';'1.1.2.1';'1.1.1.3';'1.1.1.1';'1.1.1.1'})
    verifyEqual(testCase,kcatListLightFuzzy.wildcardLvl, [0;0;1;1;0;0])
    verifyEqual(testCase,kcatListLightFuzzy.origin, [1;1;3;3;2;2])
    
    %some rxns, light model
    ecModel = makeEcModel(model, true, adapter);
    ecModel = getECfromGEM(ecModel);
    kcatListLightFuzzy = fuzzyKcatMatching(ecModel, ismember(ecModel.ec.rxns,{'001_R2_REV'}), adapter);
    expKcats = [10];%substrate is more important than organism, and wildcard comes last
    verifyEqual(testCase,kcatListLightFuzzy.kcats, expKcats)
    expEcRxns = {'001_R2_REV'};
    verifyEqual(testCase,kcatListLightFuzzy.rxns, expEcRxns)
    verifyEqual(testCase,kcatListLightFuzzy.substrates, {{'m2'}})
    verifyEqual(testCase,kcatListLightFuzzy.eccodes, {'1.1.1.1'})
    verifyEqual(testCase,kcatListLightFuzzy.wildcardLvl, [0])
    verifyEqual(testCase,kcatListLightFuzzy.origin, [2])
end

%Tests mergeDLKcatAndFuzzyKcats, assignKcatValues, and applyKcatConstraints.
%Also to a certain extent tests writing of DLKcat files, but not the DLKCat algorithm or reading of the output
%In addition it tests that the small test model has the same growth rate for both full and light
function testKcats_tc0011(testCase)
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    adapter.params.kcat_sources.brenda.aggregation = 'max'; % the default preset's median is not what this test reads
    model = getGeckoTestModel();
    %add an extra R3 reaction to be able to check that wildcards go in if there is no kcat in the dlkcat list
    rxnsToAdd = struct();
    rxnsToAdd.rxns = {'R2a';'R3b'};
    rxnsToAdd.grRules = {'G1 and G2 or G3';'G4'};
    rxnsToAdd.equations = {'m1[c] => m2[c]'; 'm1[c] => m2[c]'};
    model = addRxns(model,rxnsToAdd, 3);
    model.eccodes{9} = '1.1.2.1';%no eccode for R2a, let dlkcat populate that
    
    %we only test with full, the model is not really involved in this code
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);
    ecModel = applyComplexData(ecModel, [], adapter, false);

    kcatListFuzzy = fuzzyKcatMatching(ecModel, [], adapter);
    
    %Create a suitable kcatlist from dlkcat
    dlkcatList = struct();
    dlkcatList.source = 'DLKcat';
    dlkcatList.rxns = {'R2_EXP_1';'R2_EXP_1';'R2_EXP_2';'R2_REV_EXP_1';'R2_REV_EXP_1';'R2_REV_EXP_2';'R2a_EXP_1';'R2a_EXP_1';'R2a_EXP_2';'R3';'R5'};
    dlkcatList.genes = {'G1';'G2';'G3';'G1';'G2';'G3';'G1';'G2';'G3';'G4';'G5'};
    dlkcatList.substrates = {'m1';'m1';'m1';'m2';'m2';'m2';'m1';'m1';'m1';'m1';'m2'};
    dlkcatList.kcats = [1001;1002;1003;1004;1005;1006;1007;1008;1009;1010;1011];
    mergedList = mergeDLKcatAndFuzzyKcats(dlkcatList, kcatListFuzzy, 6, 6, 1);%allow for use of wildcards
    
    %What we expect is that all R2, which have a good match (some with bad substrate) will be taken from fuzzy.
    %Furthermore, R3b will be taken from fuzzy, since we don't manage to predict it in dlkcat (we didn't include it in the dlkcat kcat list)
    %All R2a are missing the ec code, and therefore will be taken from dlkcat. 
    %R3 is a wildcard match with a value in the dlkcat list, and will thus be taken from dlkcat since it has higher prio
    %R5 doesn't have a kcat match in "brenda", and therefore uses dlkcat
    verifyEqual(testCase,mergedList.kcatSource, {'brenda';'brenda';'brenda';'brenda';'brenda';'DLKcat';'DLKcat';'DLKcat';'DLKcat';'DLKcat'})
    verifyEqual(testCase,mergedList.rxns, {'R2_EXP_1';'R2_EXP_2';'R2_REV_EXP_1';'R2_REV_EXP_2';'R3b';'R2a_EXP_1';'R2a_EXP_1';'R2a_EXP_2';'R3';'R5'})
    verifyEqual(testCase,mergedList.genes, {[];[];[];[];[];'G1';'G2';'G3';'G4';'G5'})
    verifyEqual(testCase,mergedList.substrates, {{'m1'};{'m1'};{'m2'};{'m2'};{'m1'};'m1';'m1';'m1';'m1';'m2'})
    verifyEqual(testCase,mergedList.kcats, [1;1;10;10;100;1007;1008;1009;1010;1011])
    verifyEqual(testCase,mergedList.eccodes, {'1.1.1.1';'1.1.1.1';'1.1.1.1';'1.1.1.1';'1.1.2.1';[];[];[];[];[]})
    verifyEqual(testCase,mergedList.wildcardLvl, [0;0;0;0;1;NaN;NaN;NaN;NaN;NaN])
    verifyEqual(testCase,mergedList.origin, [1;1;2;2;3;NaN;NaN;NaN;NaN;NaN])%origin is 2 for testus falsus, 1 for the wildcard match which matches well on species and substrate

    %now test select
    %we expect the highest kcat value to be chosen in the R2a_EXP_1 case, i.e., use 1008, discard 1007
    ecModel = assignKcatValues(ecModel, mergedList);
    %{'R2_EXP_1';'R2_EXP_2';'R2_REV_EXP_1';'R2_REV_EXP_1';'R2_REV_EXP_2';'R2a_EXP_1';'R2a_EXP_2';'R3';'R3b';'R5'};
    expectedKcats = [1;1;10;10;1008;1009;1010;100;1011];
    verifyEqual(testCase,ecModel.ec.kcat, expectedKcats)
    
    %and apply - first full
    %Test a subset first
    ecModel = applyKcatConstraints(ecModel,{'R3';'R5'});
    %This should lead to a protein cost on reaction R3 (P4) and R5 (P5)
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'R1'))), [0;0;0;0;0],"AbsTol",10^-10) 
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'R1_REV'))), [0;0;0;0;0],"AbsTol",10^-10)
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'R2_EXP_1'))), [0;0;0;0;0],"AbsTol",10^-10)
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'R2_EXP_2'))), [0;0;0;0;0],"AbsTol",10^-10)
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'R2_REV_EXP_1'))), [0;0;0;0;0],"AbsTol",10^-10)
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'R2_REV_EXP_2'))), [0;0;0;0;0],"AbsTol",10^-10)
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'R2a_EXP_1'))), [0;0;0;0;0],"AbsTol",10^-10)
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'R2a_EXP_2'))), [0;0;0;0;0],"AbsTol",10^-10)
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'R3'))), [0;0;0;-40000/1010/3600;0],"AbsTol",10^-10) %MW 40000 (P4/G4), kcat 1010
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'R3b'))), [0;0;0;0;0],"AbsTol",10^-10) %MW 40000 (P4/G4), kcat 1010
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'R4'))), [0;0;0;0;0],"AbsTol",10^-10)
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'R5'))), [0;0;0;0;-50000/1011/3600],"AbsTol",10^-10) %MW 50000 (P5/G5), kcat 1011
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'S1'))), [0;0;0;0;0],"AbsTol",10^-10)
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'S2'))), [0;0;0;0;0],"AbsTol",10^-10)
    %Now all
    ecModel = applyKcatConstraints(ecModel);
    
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'R1'))), [0;0;0;0;0],"AbsTol",10^-10)
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'R1_REV'))), [0;0;0;0;0],"AbsTol",10^-10)
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'R2_EXP_1'))), [-10000/1/3600;-(2*20000)/1/3600;0;0;0],"AbsTol",10^-10) %MW 10000 + 2*20000 (P1 + 2*P2), kcat 1
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'R2_EXP_2'))), [0;0;-30000/1/3600;0;0],"AbsTol",10^-10) %MW 30000 (P3), kcat 1
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'R2_REV_EXP_1'))), [-10000/10/3600;-(2*20000)/10/3600;0;0;0],"AbsTol",10^-10) %MW 10000 + 2*20000 (P1 + 2*P2), kcat 10
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'R2_REV_EXP_2'))), [0;0;-30000/10/3600;0;0],"AbsTol",10^-10) %MW 30000 (P3), kcat 10
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'R2a_EXP_1'))), [-10000/1008/3600;-(2*20000)/1008/3600;0;0;0],"AbsTol",10^-10) %no ec code, so kcat from dlkcat, use the max kcat for both prot, i.e., max of 1007 and 1008
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'R2a_EXP_2'))), [0;0;-30000/1009/3600;0;0],"AbsTol",10^-10) %no ec code, so kcat from dlkcat
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'R3'))), [0;0;0;-40000/1010/3600;0],"AbsTol",10^-10) %MW 40000 (P4/G4), kcat 1010
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'R3b'))), [0;0;0;-40000/100/3600;0],"AbsTol",10^-10) %MW 40000 (P4/G4), kcat 1010
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'R4'))), [0;0;0;0;0],"AbsTol",10^-10)
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'R5'))), [0;0;0;0;-50000/1011/3600],"AbsTol",10^-10) %MW 50000 (P5/G5), kcat 1011
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'S1'))), [0;0;0;0;0],"AbsTol",10^-10)
    verifyEqual(testCase,full(ecModel.S(ismember(ecModel.mets, {'prot_P1';'prot_P2';'prot_P3';'prot_P4';'prot_P5'}),strcmp(ecModel.rxns, 'S2'))), [0;0;0;0;0],"AbsTol",10^-10)

    %Check fillKcatsFromIsozymes
    ecModel.ec.kcat(2)=0;
    ecModel=fillKcatsFromIsozymes(ecModel);
    verifyEqual(testCase,ecModel.ec.kcat, [1;1;10;10;1008;1009;1010;100;1011])

    %Check applyCustomKcats
    test = applyCustomKcats(ecModel, [], adapter);
    verifyEqual(testCase,test.ec.kcat, [100;200;50;50;100;200;1010;100;50])

    customKcats.proteins = {'P3'; 'P1 + P2'; ''};
    customKcats.kcat     = [200; 100; 50];
    customKcats.rxns     = {'';'';'R2_REV, R5'};

    test = applyCustomKcats(ecModel, customKcats, adapter);
    verifyEqual(testCase,test.ec.kcat, [100;200;50;50;100;200;1010;100;50])


    %now apply for light
    %%%%%%%%%%%%%%%%%%%
    
    lecModel = makeEcModel(model, true, adapter);
    lecModel = getECfromGEM(lecModel);
    lecModel = applyComplexData(lecModel, [], adapter, false);
    kcatListFuzzy = fuzzyKcatMatching(lecModel, [], adapter);
    
    %Create a suitable kcatlist from dlkcat
    dlkcatList = struct();
    dlkcatList.source = 'DLKcat';
    dlkcatList.rxns = {'001_R2';'001_R2';'002_R2';'001_R3';'001_R5';'001_R2a';'001_R2a';'002_R2a';'001_R2_REV';'001_R2_REV';'002_R2_REV'};
    dlkcatList.genes = {'G1';'G2';'G3';'G4';'G5';'G1';'G2';'G3';'G1';'G2';'G3'};
    dlkcatList.substrates = {'m1';'m1';'m1';'m1';'m2';'m1';'m1';'m1';'m2';'m2';'m2'};
    dlkcatList.kcats = [1001;1002;1003;1010;1011;1007;1008;1009;1004;1005;1006];

    mergedList = mergeDLKcatAndFuzzyKcats(dlkcatList, kcatListFuzzy, 6, 6, 1);%allow for use of wildcards
    lecModel = assignKcatValues(lecModel, mergedList);
    
    %and apply - first full
    %Test a subset first
    lecModel = applyKcatConstraints(lecModel,{'R3';'R5'});
    %This should lead to a protein cost on reaction R3 (P4) and R5 (P5)
    verifyEqual(testCase,full(lecModel.S(strcmp(lecModel.mets, 'prot_pool'),strcmp(lecModel.rxns, 'R1'))),0,"AbsTol",10^-10) 
    verifyEqual(testCase,full(lecModel.S(strcmp(lecModel.mets, 'prot_pool'),strcmp(lecModel.rxns, 'R2'))),0,"AbsTol",10^-10) 
    verifyEqual(testCase,full(lecModel.S(strcmp(lecModel.mets, 'prot_pool'),strcmp(lecModel.rxns, 'R2_REV'))),0,"AbsTol",10^-10) 
    verifyEqual(testCase,full(lecModel.S(strcmp(lecModel.mets, 'prot_pool'),strcmp(lecModel.rxns, 'R2a'))),0,"AbsTol",10^-10) 
    verifyEqual(testCase,full(lecModel.S(strcmp(lecModel.mets, 'prot_pool'),strcmp(lecModel.rxns, 'R3'))),-40000/1010/3600,"AbsTol",10^-10) 
    verifyEqual(testCase,full(lecModel.S(strcmp(lecModel.mets, 'prot_pool'),strcmp(lecModel.rxns, 'R3b'))),0,"AbsTol",10^-10) 
    verifyEqual(testCase,full(lecModel.S(strcmp(lecModel.mets, 'prot_pool'),strcmp(lecModel.rxns, 'R4'))),0,"AbsTol",10^-10) 
    verifyEqual(testCase,full(lecModel.S(strcmp(lecModel.mets, 'prot_pool'),strcmp(lecModel.rxns, 'R5'))),-50000/1011/3600,"AbsTol",10^-10) 
    verifyEqual(testCase,full(lecModel.S(strcmp(lecModel.mets, 'prot_pool'),strcmp(lecModel.rxns, 'S1'))),0,"AbsTol",10^-10) 
    verifyEqual(testCase,full(lecModel.S(strcmp(lecModel.mets, 'prot_pool'),strcmp(lecModel.rxns, 'S2'))),0,"AbsTol",10^-10) 
    %Now all
    lecModel = applyKcatConstraints(lecModel);
    
    %This should be the same as for full, with the difference that the R2 reactions are just one reaction where the minimum cost is chosen among isozymes
    verifyEqual(testCase,full(lecModel.S(strcmp(lecModel.mets, 'prot_pool'),strcmp(lecModel.rxns, 'R1'))),0,"AbsTol",10^-10) 
    verifyEqual(testCase,full(lecModel.S(strcmp(lecModel.mets, 'prot_pool'),strcmp(lecModel.rxns, 'R2'))),-min(10000/1/3600 + (2*20000)/1/3600, 30000/1/3600),"AbsTol",10^-10) 
    verifyEqual(testCase,full(lecModel.S(strcmp(lecModel.mets, 'prot_pool'),strcmp(lecModel.rxns, 'R2_REV'))),-min(10000/10/3600 + (2*20000)/10/3600, 30000/10/3600),"AbsTol",10^-10) 
    verifyEqual(testCase,full(lecModel.S(strcmp(lecModel.mets, 'prot_pool'),strcmp(lecModel.rxns, 'R2a'))),-min(10000/1008/3600+(2*20000)/1008/3600, 30000/1009/3600),"AbsTol",10^-10) 
    verifyEqual(testCase,full(lecModel.S(strcmp(lecModel.mets, 'prot_pool'),strcmp(lecModel.rxns, 'R3'))),-40000/1010/3600,"AbsTol",10^-10)
    verifyEqual(testCase,full(lecModel.S(strcmp(lecModel.mets, 'prot_pool'),strcmp(lecModel.rxns, 'R3b'))),-40000/100/3600,"AbsTol",10^-10) 
    verifyEqual(testCase,full(lecModel.S(strcmp(lecModel.mets, 'prot_pool'),strcmp(lecModel.rxns, 'R4'))),0,"AbsTol",10^-10) 
    verifyEqual(testCase,full(lecModel.S(strcmp(lecModel.mets, 'prot_pool'),strcmp(lecModel.rxns, 'R5'))),-50000/1011/3600,"AbsTol",10^-10) 
    verifyEqual(testCase,full(lecModel.S(strcmp(lecModel.mets, 'prot_pool'),strcmp(lecModel.rxns, 'S1'))),0,"AbsTol",10^-10) 
    verifyEqual(testCase,full(lecModel.S(strcmp(lecModel.mets, 'prot_pool'),strcmp(lecModel.rxns, 'S2'))),0,"AbsTol",10^-10) 
    
    %Finally test if full and light has the same growth rate
    ecModel = setProtPoolSize(ecModel, [], [], [], adapter);
    lecModel = setProtPoolSize(lecModel, [], [], [], adapter);
    
    res = solveLP(ecModel,1);
    lres = solveLP(lecModel,1);
    verifyEqual(testCase,res.f,lres.f,"AbsTol",10^-10) 
end

%Does not test the data download, only operates from a stored file
function testfindMetSmiles_tc0012(testCase)
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    [~, ecModel] = evalc("findMetSmiles(ecModel, adapter, false)");

    verifyEqual(testCase,ecModel.metSmiles,{'C(C1C)O';'C1C(=NC2)';'C(C1C)O';'C1C(=NC2)';'';'';'';'';'';''})
end

%Tests loadProtData, fillEnzConcs, constrainEnzConcs and flexibilizeEnzConcs.
function testProteomcisIntegration_tc0013(testCase)
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);
    ecModel = applyComplexData(ecModel, [], adapter, false);
    kcatListFuzzy = fuzzyKcatMatching(ecModel, [], adapter);
    ecModel  = assignKcatValues(ecModel, kcatListFuzzy);
    ecModel  = applyKcatConstraints(ecModel);
    ecModel  = setProtPoolSize(ecModel,[],[],[],adapter);

    % test that proteomics data is correct loaded into protData
    protData = loadProtData(1,[],[],adapter);
    verifyEqual(testCase,protData.abundances,[0.7292388;0.03692241;0.318175;5.1959184;0.15647268])
    verifyEqual(testCase,protData.uniprotIDs,{'P1';'P2';'P3';'P4';'P5'})

    % test to protData is correct included in the model
    ecModel = fillEnzConcs(ecModel,protData);
    verifyEqual(testCase,ecModel.ec.concs,[0.7292388;0.03692241;0.318175;5.1959184;0.15647268])

    % test that usage protein are correctly constraint
    [~, usageRxnIdx] = ismember(strcat('usage_prot_', ecModel.ec.enzymes), ecModel.rxns);
    ecModel = constrainEnzConcs(ecModel);
    verifyEqual(testCase,ecModel.ub(usageRxnIdx),ecModel.ec.concs)

    % test that usage protein are correctly constraint. Sol.f give 0.1127,
    % increse objective up to 0.5
    [~, ecModel, flexEnz] =  evalc("flexibilizeEnzConcs(ecModel, 0.4,[],[],adapter,false)");
    [~, usageRxnIdx] = ismember(strcat('usage_prot_', flexEnz.uniprotIDs), ecModel.rxns);
    verifyEqual(testCase,ecModel.ub(usageRxnIdx),flexEnz.flexConcs)
end

function testCalculateFfactor_tc0014(testCase)
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);

    % ecTestGEM includes no data/paxDB.tsv, so with no protData supplied
    % calculateFfactor must fall back to its documented default of 0.5.
    [~, f] = evalc("calculateFfactor(ecModel, [], [], adapter)");
    verifyEqual(testCase,f,0.5)
end

function testKcatsFromDLKcatDockerSubset_tc0015(testCase)
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    rxnsToAdd = struct();
    rxnsToAdd.rxns = {'R2a'};
    rxnsToAdd.grRules = {'G1 and G2 or G3'};
    rxnsToAdd.equations = {'m1[c] <=> m2[c]'};
    model = addRxns(model,rxnsToAdd, 3); %no eccode for R2a, so it never gets a fuzzy match

    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);

    % An ecRxns subset in the middle of ec.rxns gives the input rows of those
    % reactions only, attributed to the right reactions.
    ecRxns = ismember(ecModel.ec.rxns, {'R2a_EXP_1','R2a_EXP_2'});
    kcatList = runDLKcatWithFakeDocker(testCase, ecModel, adapter, ecRxns);
    verifyEqual(testCase,kcatList.rxns', {'R2a_EXP_1','R2a_EXP_1','R2a_EXP_2'})
    verifyEqual(testCase,kcatList.genes', {'G1','G2','G3'})
    verifyEqual(testCase,kcatList.substrates', {'m1','m1','m1'})

    % The same subset as names and as indices gives the same rows.
    byName = runDLKcatWithFakeDocker(testCase, ecModel, adapter, {'R2a_EXP_1','R2a_EXP_2'});
    verifyEqual(testCase, byName.rxns, kcatList.rxns)
    byIndex = runDLKcatWithFakeDocker(testCase, ecModel, adapter, find(ecRxns));
    verifyEqual(testCase, byIndex.rxns, kcatList.rxns)
end


function testTestGEMAdapterSpontaneousReactions_tc0016(testCase)
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));

    % getStandardKcat.m is the only caller of getSpontaneousReactions; this
    % verifies it correctly identifies the spontaneous reaction (R4) for the
    % conventional model.
    model = getGeckoTestModel();
    [spont, spontRxnNames] = adapter.getSpontaneousReactions(model);
    verifyEqual(testCase,find(spont),5)
    verifyEqual(testCase,spontRxnNames,{'R4'})

    % getStandardKcat's caller passes the already-expanded ecModel, where
    % R4's position among model.rxns differs from the conventional model.
    % getSpontaneousReactions matches by reaction id rather than list
    % position, so it still correctly identifies R4 here.
    ecModel = makeEcModel(model, false, adapter);
    [spontEc, spontRxnNamesEc] = adapter.getSpontaneousReactions(ecModel);
    verifyEqual(testCase,find(spontEc),find(strcmp(ecModel.rxns,'R4')))
    verifyEqual(testCase,spontRxnNamesEc,{'R4'})
end


function testApplyKcatConstraintsDuplicateAccession_tc0017(testCase)
    % Verifies that when two ec.enzymes rows map to the same prot_<accession>
    % metabolite (distinct genes sharing one UniProt entry), applyKcatConstraints
    % sums both enzymes' protein-cost contributions into that metabolite's S
    % matrix entry, instead of only keeping the last one written.
    clear model
    model.rxns = {'R1'};
    model.mets = {'prot_P1'};
    model.S = sparse(1,1);
    model.lb = -1000; model.ub = 1000;
    model.ec.geckoLight = false;
    model.ec.rxns = {'R1'};
    model.ec.kcat = 100;
    model.ec.enzymes = {'P1'; 'P1'};
    model.ec.mw = [10000; 20000];
    model.ec.rxnEnzMat = sparse([1 1]);

    model = applyKcatConstraints(model);
    expected = -(10000+20000)/100/3600; %summed, not just the second row's -20000/100/3600
    verifyEqual(testCase,full(model.S(1,1)),expected,'AbsTol',1e-12)
end


function testAddNewRxnsToEC_tc0018(testCase)
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);

    % Two new reactions, each with its own isozyme (OR) grRule, added in the same call.
    % Verifies that each reaction's grRule is matched by reaction id rather
    % than list position when splitting multiple isozyme reactions in one call.
    newRxns.rxns      = {'RNEWA'; 'RNEWB'};
    newRxns.rxnNames  = {'RNEWA'; 'RNEWB'};
    newRxns.equations = {'m1[c] => e2[e]'; 'm2[c] => e1[e]'};
    newRxns.grRules   = {'GNEW1 or GNEW2'; 'GNEW3 or GNEW4'};

    newEnzymes.enzymes = {'ENEW1'; 'ENEW2'; 'ENEW3'; 'ENEW4'};
    newEnzymes.genes   = {'GNEW1'; 'GNEW2'; 'GNEW3'; 'GNEW4'};
    newEnzymes.mw      = [15000; 25000; 35000; 45000];

    [ecModel, rxnsAdded, enzAdded] = addNewRxnsToEC(ecModel, newRxns, newEnzymes, adapter);

    expRxnsAdded = {'RNEWA_EXP_1'; 'RNEWA_EXP_2'; 'RNEWB_EXP_1'; 'RNEWB_EXP_2'};
    verifyEqual(testCase, sort(rxnsAdded), sort(expRxnsAdded))
    verifyEqual(testCase, sort(enzAdded), sort(newEnzymes.enzymes))

    % Each split reaction must have exactly the one gene it was split from --- not the
    % unsplit "X or Y" string the bug left on the second (and later) reaction, nor a
    % double-suffixed id from re-splitting an already-split entry.
    [~, idxA1] = ismember('RNEWA_EXP_1', ecModel.rxns);
    [~, idxA2] = ismember('RNEWA_EXP_2', ecModel.rxns);
    [~, idxB1] = ismember('RNEWB_EXP_1', ecModel.rxns);
    [~, idxB2] = ismember('RNEWB_EXP_2', ecModel.rxns);
    verifyEqual(testCase, ecModel.grRules{idxA1}, 'GNEW1')
    verifyEqual(testCase, ecModel.grRules{idxA2}, 'GNEW2')
    verifyEqual(testCase, ecModel.grRules{idxB1}, 'GNEW3')
    verifyEqual(testCase, ecModel.grRules{idxB2}, 'GNEW4')

    % And the enzyme-coupling matrix must reflect the same one-gene-per-split-reaction
    % mapping.
    [~, ecA1] = ismember('RNEWA_EXP_1', ecModel.ec.rxns);
    [~, ecA2] = ismember('RNEWA_EXP_2', ecModel.ec.rxns);
    [~, ecB1] = ismember('RNEWB_EXP_1', ecModel.ec.rxns);
    [~, ecB2] = ismember('RNEWB_EXP_2', ecModel.ec.rxns);
    [~, enz1] = ismember('ENEW1', ecModel.ec.enzymes);
    [~, enz2] = ismember('ENEW2', ecModel.ec.enzymes);
    [~, enz3] = ismember('ENEW3', ecModel.ec.enzymes);
    [~, enz4] = ismember('ENEW4', ecModel.ec.enzymes);
    verifyEqual(testCase, ecModel.ec.rxnEnzMat(ecA1, enz1), 1)
    verifyEqual(testCase, ecModel.ec.rxnEnzMat(ecA2, enz2), 1)
    verifyEqual(testCase, ecModel.ec.rxnEnzMat(ecB1, enz3), 1)
    verifyEqual(testCase, ecModel.ec.rxnEnzMat(ecB2, enz4), 1)
end


function testReportEnzymeUsageTopAbsUsageOutOfBounds_tc0019(testCase)
    % Verifies reportEnzymeUsage's 'topAbsUsage' Name-Value argument does not
    % error when the model has fewer enzymes than requested: the default (10)
    % on ecTestGEM's 5-enzyme model, the two "report all enzymes" sentinel
    % values (0 and Inf), and an ordinary in-range value (2) must all
    % complete without indexing past the available rows.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);
    ecModel.ec.kcat(:) = 100;
    ecModel.ec.source(:) = {'manual'};
    ecModel = applyKcatConstraints(ecModel);
    ecModel = setProtPoolSize(ecModel, [], [], [], adapter);

    fluxes = zeros(numel(ecModel.rxns),1);
    usageData = getEnzymeUsage(ecModel, fluxes);

    report = reportEnzymeUsage(ecModel, usageData);
    verifyEqual(testCase, height(report.topAbsUsage), 0)

    report = reportEnzymeUsage(ecModel, usageData, 'topAbsUsage', 0);
    verifyEqual(testCase, height(report.topAbsUsage), 0)

    report = reportEnzymeUsage(ecModel, usageData, 'topAbsUsage', Inf);
    verifyEqual(testCase, height(report.topAbsUsage), 0)

    report = reportEnzymeUsage(ecModel, usageData, 'topAbsUsage', 2);
    verifyEqual(testCase, height(report.topAbsUsage), 0)
end


function testSigmaFitterModelMatchesReturnedSigma_tc0020(testCase)
    % Verifies that the model sigmaFitter returns has its protein-pool
    % upper bound sized to the sigma value it also returns: the
    % prot_pool_exchange upper bound must equal Ptot*f*sigma*1000 at that
    % returned sigma, not at whichever sigma the internal grid search
    % happened to try last.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R3')) = 5;
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R5')) = 200;
    ecModel.ec.source(:) = {'manual'};
    ecModel.c = double(strcmp(ecModel.rxns, 'R5'));
    ecModel = applyKcatConstraints(ecModel);
    ecModel = setProtPoolSize(ecModel, [], [], [], adapter);

    [fittedModel, sigma] = sigmaFitter(ecModel, 'growthRate', 100, 'Ptot', 0.5, ...
        'f', 4, 'makePlot', false, 'modelAdapter', adapter);

    % This growth target does not resolve to sigma=1 on this fixture, so a model
    % left at the loop's last trial is a real, detectable mismatch, not a
    % coincidental pass.
    verifyNotEqual(testCase, sigma, 1)

    poolIdx = strcmp(fittedModel.rxns, 'prot_pool_exchange');
    expected = 0.5 * 4 * sigma * 1000;
    verifyEqual(testCase, fittedModel.ub(poolIdx), expected, 'AbsTol', 1e-9)
end


function testFuzzyKcatMatchingWildcardIsPrefixNotSubstring_tc0021(testCase)
    % Verifies that fuzzyKcatMatching's wildcard escalation matches BRENDA EC
    % codes by prefix, not by substring: escalating '1.1.1.1' to the
    % broadest wildcard level searches for EC codes starting with '1.', so an
    % unrelated code that merely contains '1.' elsewhere (e.g. '4.2.1.1')
    % must not match. The fixture pairs one genuine class-1 BRENDA entry with
    % one such unrelated, larger-kcat entry; the returned kcat must come from
    % the genuine prefix match, not the larger unrelated value.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);

    scratchDir = fullfile(tempname);
    brendaDir = fullfile(scratchDir, 'data');
    mkdir(brendaDir);
    cleanupDir = onCleanup(@() rmdir(scratchDir, 's'));
    % Organism matches TestGEMAdapter's own org_name exactly, so the "any organism"
    % match tier resolves trivially instead of falling through phylDist's
    % KEGG/genus lookup (which a fabricated organism name cannot resolve, causing
    % every candidate to be filtered out regardless of the EC match itself).
    fid = fopen(fullfile(brendaDir, 'kcat.tsv'), 'w');
    fprintf(fid, '# BRENDA release test-fixture - kcat in 1/s\n');
    fprintf(fid, 'ec_code\tsubstrate\torganism\tkcat_max\tkcat_median\tn\treferences\n');
    fprintf(fid, '1.9.9.9\tm1\ttestus testus\t42\t42\t1\t*\n');
    fprintf(fid, '4.2.1.1\tm1\ttestus testus\t500\t500\t1\t*\n');
    fclose(fid);
    fid = fopen(fullfile(brendaDir, 'mw.tsv'), 'w');
    fprintf(fid, '# BRENDA release test-fixture - molecular weight in g/mol\n');
    fprintf(fid, 'ec_code\tsubstrate\torganism\tmw\tn\treferences\n');
    fprintf(fid, '0.0.0.0\t*\tplaceholder\t1\t1\t*\n');
    fclose(fid);
    fid = fopen(fullfile(brendaDir, 'sa.tsv'), 'w');
    fprintf(fid, '# BRENDA release test-fixture - specific activity in umol/min/mg\n');
    fprintf(fid, 'ec_code\tsubstrate\torganism\tsa_max\tsa_median\tn\treferences\n');
    fprintf(fid, '0.0.0.0\t*\tplaceholder\t1\t1\t1\t*\n');
    fclose(fid);
    % getPhylDistStructPath also resolves under params.path/data; reuse ecTestGEM's
    % own real fixture rather than fabricating a second one.
    copyfile(fullfile(geckoPath,'test','unit_tests','ecTestGEM','data','PhylDist.mat'), ...
        fullfile(brendaDir, 'PhylDist.mat'));

    % TestGEMAdapter.getBrendaDBFolder resolves to <params.path>/data --- value class,
    % so redirecting a copy cannot affect the original (same pattern kcat_chain_ectestgem
    % and other scenarios use for scenario-specific data).
    fuzzyAdapter = adapter;
    fuzzyAdapter.params.path = scratchDir;

    kcatList = fuzzyKcatMatching(ecModel, ismember(ecModel.ec.rxns,{'R2_EXP_1'}), fuzzyAdapter);
    verifyEqual(testCase, kcatList.kcats, 42)
end


function testFuzzyKcatMatchingTieBreakRespectsWildcardCount_tc0022(testCase)
    % Verifies fuzzyKcatMatching's cross-EC-token tie-break: when a
    % reaction's multiple EC tokens match BRENDA at the same origin (organism
    % tier) but different wildcard levels, the token matched with fewer
    % wildcards must be selected, even if a more-wildcarded token happens to have a
    % larger kcat. The fixture gives one reaction two EC tokens that both
    % resolve at the same origin -- one an exact (0-wildcard) match with a
    % small kcat, the other a 2-wildcard match with a larger kcat -- and
    % expects the exact match's kcat and wildcardLvl to be returned.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);
    ecModel.ec.eccodes{strcmp(ecModel.ec.rxns, 'R2_EXP_1')} = '9.9.9.1;9.9.8.-';

    scratchDir = fullfile(tempname);
    brendaDir = fullfile(scratchDir, 'data');
    mkdir(brendaDir);
    cleanupDir = onCleanup(@() rmdir(scratchDir, 's'));
    % Substrate deliberately does not match the model's actual substrate (m1), so
    % origin 1/2 (which require a substrate match) are skipped and both tokens are
    % forced to resolve at origin 3, isolating the wildcard-count tie-break.
    fid = fopen(fullfile(brendaDir, 'kcat.tsv'), 'w');
    fprintf(fid, '# BRENDA release test-fixture - kcat in 1/s\n');
    fprintf(fid, 'ec_code\tsubstrate\torganism\tkcat_max\tkcat_median\tn\treferences\n');
    fprintf(fid, '9.9.9.1\tunrelatedsubstrate\ttestus testus\t42\t42\t1\t*\n');
    fprintf(fid, '9.9.7.5\tunrelatedsubstrate\ttestus testus\t500\t500\t1\t*\n');
    fclose(fid);
    fid = fopen(fullfile(brendaDir, 'mw.tsv'), 'w');
    fprintf(fid, '# BRENDA release test-fixture - molecular weight in g/mol\n');
    fprintf(fid, 'ec_code\tsubstrate\torganism\tmw\tn\treferences\n');
    fprintf(fid, '0.0.0.0\t*\tplaceholder\t1\t1\t*\n');
    fclose(fid);
    fid = fopen(fullfile(brendaDir, 'sa.tsv'), 'w');
    fprintf(fid, '# BRENDA release test-fixture - specific activity in umol/min/mg\n');
    fprintf(fid, 'ec_code\tsubstrate\torganism\tsa_max\tsa_median\tn\treferences\n');
    fprintf(fid, '0.0.0.0\t*\tplaceholder\t1\t1\t1\t*\n');
    fclose(fid);
    % getPhylDistStructPath also resolves under params.path/data; reuse ecTestGEM's
    % own real fixture rather than fabricating a second one.
    copyfile(fullfile(geckoPath,'test','unit_tests','ecTestGEM','data','PhylDist.mat'), ...
        fullfile(brendaDir, 'PhylDist.mat'));

    % TestGEMAdapter.getBrendaDBFolder resolves to <params.path>/data --- value class,
    % so redirecting a copy cannot affect the original (same pattern kcat_chain_ectestgem
    % and other scenarios use for scenario-specific data).
    fuzzyAdapter = adapter;
    fuzzyAdapter.params.path = scratchDir;

    kcatList = fuzzyKcatMatching(ecModel, ismember(ecModel.ec.rxns,{'R2_EXP_1'}), fuzzyAdapter);
    verifyEqual(testCase, kcatList.kcats, 42)
    verifyEqual(testCase, kcatList.wildcardLvl, 0)
end


function testKcatsFromOKPWritesInputSubset_tc0023(testCase)
    % kcatsFromOKP writes the input of a job before it needs the API key:
    % with no key, data/OKP.csv is written and the key resolution then
    % fails. An ecRxns subset whose reactions are not contiguous in ec.rxns
    % gives the sequence-substrate pairs of those reactions, not of the
    % entries in between.
    oldEnv = getenv('OKP_API_KEY');
    cleanupEnv = onCleanup(@() setenv('OKP_API_KEY', oldEnv));
    setenv('OKP_API_KEY', '');
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);
    % Only m1c (R2/R3's shared substrate) needs a SMILES for this test
    ecModel.metSmiles = repmat({''}, numel(ecModel.mets), 1);
    ecModel.metSmiles(strcmp(ecModel.mets,'m1c')) = {'C(C1C)O'};

    scratchDir = fullfile(tempname);
    mkdir(fullfile(scratchDir,'data'));
    cleanupDir = onCleanup(@() rmdir(scratchDir, 's'));
    writeAdapter = adapter;
    writeAdapter.params.path = scratchDir;

    ecRxns = ismember(ecModel.ec.rxns, {'R2_EXP_1','R2_EXP_2','R3'});
    try
        evalc('kcatsFromOKP(ecModel, ''method'', ''KinForm-H'', ''ecRxns'', ecRxns, ''modelAdapter'', writeAdapter);');
        err = [];
    catch err
    end
    verifyNotEmpty(testCase, err)
    verifySubstring(testCase, err.message, 'OpenKineticsPredictor API key')

    fID = fopen(fullfile(scratchDir,'data','OKP.csv'));
    raw = textscan(fID, '%s %s', 'Delimiter', ',', 'HeaderLines', 1);
    fclose(fID);
    rows = sort(strcat(raw{1}, ',', raw{2}));
    expected = sort({'MRAL,C(C1C)O'; 'MNTD,C(C1C)O'; 'MSYN,C(C1C)O'; 'MDFM,C(C1C)O'});
    verifyEqual(testCase, rows, expected)
end


function testGetEnzymeBottlenecksRanksByObjectiveGain_tc0024(testCase)
    % Verifies getEnzymeBottlenecks solves the model and returns the top N
    % rows with the columns objectiveGain, shadowPrice, flux, capUsage,
    % upperBound and multipleActive. In this model no usage reaction runs at
    % its upper bound and the protein pool is the only active constraint, so
    % no enzyme is solved again, every objectiveGain is 0, the order is the
    % order of model.ec.enzymes, and every row is marked multipleActive.
    % Checks the primal-derived columns (flux, capUsage, upperBound) exactly,
    % and that 'top' limits the row count -- but not the shadow-price value
    % for an enzyme carrying zero flux at the optimum, since that value is
    % LP-dual-degenerate and can vary with the solver's platform/presolve
    % path.
    ecModel = buildBottleneckTestModel(0.5);

    sol = solveLP(ecModel);
    verifyEqual(testCase, sol.stat, 1)
    verifyEqual(testCase, sol.f, 50, 'AbsTol', 1e-9)

    bottlenecks = getEnzymeBottlenecks(ecModel);
    verifyEqual(testCase, height(bottlenecks), 5)
    verifyEqual(testCase, bottlenecks.Properties.VariableNames, ...
        {'uniprot','gene','objectiveGain','shadowPrice','flux','capUsage','upperBound','multipleActive'})

    verifyEqual(testCase, bottlenecks.uniprot, {'P1';'P2';'P3';'P4';'P5'})
    verifyEqual(testCase, bottlenecks.objectiveGain, zeros(5, 1))
    verifyEqual(testCase, bottlenecks.flux, [0;0;0;55.555555555556;69.444444444444], 'AbsTol', 1e-9)
    verifyEqual(testCase, bottlenecks.capUsage, [0;0;0;0.055555555555556;0.069444444444444], 'AbsTol', 1e-9)
    verifyEqual(testCase, bottlenecks.upperBound, repmat(1000, 5, 1), 'AbsTol', 1e-9)
    verifyTrue(testCase, all(bottlenecks.multipleActive))
    verifyEqual(testCase, bottlenecks.Properties.UserData.nResolved, 0)
    verifyEqual(testCase, bottlenecks.Properties.UserData.activeConstraints, 1)

    top2 = getEnzymeBottlenecks(ecModel, 'top', 2);
    verifyEqual(testCase, height(top2), 2)
    verifyEqual(testCase, top2.uniprot, {'P1';'P2'})
end


function testGetEnzymeBottlenecksOrdersByResolvedGain_tc0277(testCase)
    % Verifies that of two enzymes running at their upper bound, the one
    % whose bound limits growth is ranked first with the growth gain of a
    % solve with its bound doubled (positive for a maximised growth
    % objective), and the one whose raised bound does not change growth (P3,
    % whose usage is fixed by equal lower and upper bounds) has a gain of 0.
    % Both enzymes are solved again, so nResolved is 2 and, with two active
    % constraints, both rows are multipleActive. Only P5 and P3 are asserted
    % as active; which of P1, P2 and P4 carry flux in the parallel routes is
    % not unique.
    ecModel = buildBottleneckTestModel(100, false);
    ecModel.ub(strcmp(ecModel.rxns, 'usage_prot_P5')) = 20;
    p3 = strcmp(ecModel.rxns, 'usage_prot_P3');
    ecModel.lb(p3) = 1;
    ecModel.ub(p3) = 1;

    base = solveLP(ecModel);
    verifyEqual(testCase, base.stat, 1)
    raised = ecModel;
    raised.ub(strcmp(raised.rxns, 'usage_prot_P5')) = 40;
    expectedGain = solveLP(raised).f - base.f;
    verifyGreaterThan(testCase, expectedGain, 1)

    bottlenecks = getEnzymeBottlenecks(ecModel);
    verifyEqual(testCase, bottlenecks.uniprot{1}, 'P5')
    verifyEqual(testCase, bottlenecks.objectiveGain(1), expectedGain, 'AbsTol', 1e-9)
    verifyEqual(testCase, bottlenecks.objectiveGain(2:end), zeros(4, 1))
    row = strcmp(bottlenecks.uniprot, 'P3');
    verifyEqual(testCase, bottlenecks.capUsage(row), 1, 'AbsTol', 1e-9)
    verifyTrue(testCase, all(bottlenecks.multipleActive(1) & bottlenecks.multipleActive(row)))
    verifyEqual(testCase, bottlenecks.Properties.UserData.nResolved, 2)
    verifyEqual(testCase, bottlenecks.Properties.UserData.activeConstraints, 2)
    % rows with equal gain keep the order of model.ec.enzymes
    verifyEqual(testCase, bottlenecks.uniprot(2:end), {'P1';'P2';'P3';'P4'})
end


function testGetEnzymeBottlenecksRespectsFoldChange_tc0278(testCase)
    % Verifies the foldChange argument sets the factor by which the upper
    % bound of an enzyme at its bound is raised: the gain of P4 equals the
    % growth change of a solve with its bound multiplied by 1.5, by 2
    % (default) and by 3, and the gain differs between factors.
    ecModel = buildBottleneckTestModel(100);
    ecModel.ub(strcmp(ecModel.rxns, 'usage_prot_P4')) = 16;
    base = solveLP(ecModel).f;

    gains = zeros(1, 3);
    factors = [1.5 2 3];
    for i = 1:3
        raised = ecModel;
        raised.ub(strcmp(raised.rxns, 'usage_prot_P4')) = 16 * factors(i);
        expected = solveLP(raised).f - base;
        b = getEnzymeBottlenecks(ecModel, 'foldChange', factors(i));
        verifyEqual(testCase, b.uniprot{1}, 'P4')
        verifyEqual(testCase, b.objectiveGain(1), expected, 'AbsTol', 1e-9)
        gains(i) = b.objectiveGain(1);
    end
    verifyTrue(testCase, all(diff(gains) > 0))
    default = getEnzymeBottlenecks(ecModel);
    verifyEqual(testCase, default.objectiveGain(1), gains(2), 'AbsTol', 1e-9)
end


function testGetEnzymeBottlenecksNonBindingEnzymeHasZeroGain_tc0279(testCase)
    % Verifies an enzyme carrying flux below its upper bound is not solved
    % again and has objectiveGain 0, while the one enzyme at its bound has a
    % positive gain. nResolved is 1 and the protein pool is not active, so
    % the enzyme at its bound is not multipleActive, while every other row
    % is, because one constraint besides its own is active.
    ecModel = buildBottleneckTestModel(100);
    ecModel.ub(strcmp(ecModel.rxns, 'usage_prot_P4')) = 16;
    ecModel.ub(strcmp(ecModel.rxns, 'usage_prot_P5')) = 40;

    bottlenecks = getEnzymeBottlenecks(ecModel);
    verifyEqual(testCase, bottlenecks.uniprot{1}, 'P4')
    verifyGreaterThan(testCase, bottlenecks.objectiveGain(1), 1)
    verifyFalse(testCase, bottlenecks.multipleActive(1))
    row = strcmp(bottlenecks.uniprot, 'P5');
    verifyEqual(testCase, bottlenecks.flux(row), 20, 'AbsTol', 1e-9)
    verifyEqual(testCase, bottlenecks.capUsage(row), 0.5, 'AbsTol', 1e-9)
    verifyEqual(testCase, bottlenecks.objectiveGain(row), 0)
    verifyTrue(testCase, bottlenecks.multipleActive(row))
    verifyEqual(testCase, bottlenecks.Properties.UserData.nResolved, 1)
    verifyEqual(testCase, bottlenecks.Properties.UserData.activeConstraints, 1)
end


function testGetEnzymeBottlenecksErrorsWhenNotOptimal_tc0280(testCase)
    % Verifies getEnzymeBottlenecks raises an error when the model cannot be
    % solved to optimality (here: the growth reaction is forced above what
    % the protein pool allows).
    ecModel = buildBottleneckTestModel(0.5);
    ecModel.lb(ecModel.c == 1) = 1000;
    verifyNotEqual(testCase, solveLP(ecModel).stat, 1)
    try
        getEnzymeBottlenecks(ecModel);
        message = '';
    catch err
        message = err.message;
    end
    verifyTrue(testCase, startsWith(message, 'getEnzymeBottlenecks: solver status'))
end


function testGetEnzymeBottlenecksRejectsInvalidFoldChange_tc0281(testCase)
    % Verifies foldChange values of 1, below 1, NaN and non-scalar raise
    % getEnzymeBottlenecks:foldChange.
    ecModel = buildBottleneckTestModel(100);
    for value = {1, 0.5, 0, NaN, [2 3]}
        verifyError(testCase, @() getEnzymeBottlenecks(ecModel, 'foldChange', value{1}), ...
            'getEnzymeBottlenecks:foldChange')
    end
end


function testGetEnzymeBottlenecksWarnsWhenOnlyThePoolBinds_tc0282(testCase)
    % Verifies that with every usage upper bound out of reach and a binding
    % protein pool no enzyme is at its bound: the warning names the pool,
    % nResolved is 0, every objectiveGain is 0 and the rows are in model order.
    ecModel = buildBottleneckTestModel(100);
    usageIdx = startsWith(ecModel.rxns, 'usage_prot_');
    ecModel.ub(usageIdx) = 1e6;

    lastwarn('');
    bottlenecks = verifyWarning(testCase, @() getEnzymeBottlenecks(ecModel), ...
        'getEnzymeBottlenecks:noEnzymeAtBound');
    verifyEqual(testCase, bottlenecks.Properties.UserData.nResolved, 0)
    verifyEqual(testCase, bottlenecks.Properties.UserData.activeConstraints, 1)
    verifyEqual(testCase, bottlenecks.objectiveGain, zeros(height(bottlenecks), 1))
    verifyEqual(testCase, bottlenecks.uniprot, ecModel.ec.enzymes(1:height(bottlenecks)))
    verifyTrue(testCase, all(bottlenecks.multipleActive))
    verifyNotEmpty(testCase, strfind(lastwarn, 'the protein pool exchange is at its bound'))
end


function testGetEnzymeBottlenecksWarnsWhenNoConstraintIsActive_tc0283(testCase)
    % Verifies that with the growth reaction R5 capped at 10 and the pool and
    % usage bounds out of reach the warning says that no capacity constraint
    % is active.
    ecModel = buildBottleneckTestModel(1e6);
    usageIdx = startsWith(ecModel.rxns, 'usage_prot_');
    ecModel.ub(usageIdx) = 1e6;
    ecModel.ub(strcmp(ecModel.rxns, 'R5')) = 10;

    lastwarn('');
    bottlenecks = verifyWarning(testCase, @() getEnzymeBottlenecks(ecModel), ...
        'getEnzymeBottlenecks:noEnzymeAtBound');
    verifyEqual(testCase, bottlenecks.Properties.UserData.activeConstraints, 0)
    verifyFalse(testCase, any(bottlenecks.multipleActive))
    verifyNotEmpty(testCase, strfind(lastwarn, 'no capacity constraint is active'))
end


function ecModel = buildBottleneckTestModel(poolSize, blockR2)
    % Test model with kcat 10 for all enzymes, R4 blocked, R2 blocked unless
    % blockR2 is false, and a protein pool of poolSize.
    if nargin < 2
        blockR2 = true;
    end
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    if blockR2
        model.lb(strcmp(model.rxns,'R2')) = 0; model.ub(strcmp(model.rxns,'R2')) = 0;
    end
    model.lb(strcmp(model.rxns,'R4')) = 0; model.ub(strcmp(model.rxns,'R4')) = 0;
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);
    ecModel.ec.kcat(:) = 10;
    ecModel.ec.source(:) = {'manual'};
    ecModel = applyKcatConstraints(ecModel);
    ecModel = setProtPoolSize(ecModel, poolSize, 0.5, 0.5, adapter);
end


function testPfbaEnzymesMinimisesEnzymeUsage_tc0025(testCase)
    % Verifies getPfbaEnzymes fixes the current objective (growth, via R5) as a
    % constraint and then minimises total usage_prot_* flux, reaching
    % growth=90 and enzyme_usage=125 using only usage_prot_P5 (every other
    % usage reaction at 0), within the ~1e-6 relative tolerance solveLP's own
    % minFlux=1 constraint introduces. Also checks that 'fractionOfOptimum'
    % scales both the fixed growth target and the resulting enzyme usage,
    % that 'rxnId' can override which reaction is fixed as the objective, and
    % that calling it on a gecko-light model (no usage_prot_* reactions to
    % minimise over) raises an error.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);
    ecModel.ec.kcat(:) = 10;
    ecModel.ec.source(:) = {'manual'};
    ecModel = applyKcatConstraints(ecModel);
    ecModel = setProtPoolSize(ecModel, 0.5, 0.5, 0.5, adapter);

    solution = getPfbaEnzymes(ecModel);
    verifyEqual(testCase, solution.stat, 1)
    verifyEqual(testCase, solution.objectiveValue, 90, 'RelTol', 1e-5)
    verifyEqual(testCase, solution.enzymeUsage, 125, 'RelTol', 1e-5)

    usageIdx = find(startsWith(ecModel.rxns, 'usage_prot_'));
    usageFlux = solution.x(usageIdx);
    [~, order] = ismember(strcat('usage_prot_', {'P1','P2','P3','P4','P5'}), ecModel.rxns(usageIdx));
    verifyEqual(testCase, usageFlux(order), [0;0;0;0;125], 'AbsTol', 1e-3)

    % fractionOfOptimum halves both the fixed growth target and, on this
    % fixture, the enzyme usage needed to reach it.
    solutionHalf = getPfbaEnzymes(ecModel, 'fractionOfOptimum', 0.5);
    verifyEqual(testCase, solutionHalf.objectiveValue, 45, 'RelTol', 1e-5)
    verifyEqual(testCase, solutionHalf.enzymeUsage, 62.5, 'RelTol', 1e-5)

    % rxnId overrides which reaction is fixed as the objective before
    % minimising enzyme usage, without erroring.
    solutionR3 = getPfbaEnzymes(ecModel, 'rxnId', 'R3');
    verifyEqual(testCase, solutionR3.stat, 1)

    % gecko-light guard: no usage_prot_<id> machinery to minimise over.
    lightModel = makeEcModel(model, true, adapter);
    lightModel = getECfromGEM(lightModel);
    try
        getPfbaEnzymes(lightModel);
        raised = false;
    catch
        raised = true;
    end
    verifyTrue(testCase, raised)
end


function testPfbaEnzymesFractionOfNegativeOptimum_tc0285(testCase)
    % Verifies that 'fractionOfOptimum' below 1 lets a negative optimum fall
    % by that fraction of its magnitude. The objective is -R5 with R5 >= 10,
    % so its optimum is -10; at 0.9 the objective may fall to -11, and the
    % solution stays feasible with R5 at its lower bound.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);
    ecModel.ec.kcat(:) = 10;
    ecModel.ec.source(:) = {'manual'};
    ecModel = applyKcatConstraints(ecModel);
    ecModel = setProtPoolSize(ecModel, 0.5, 0.5, 0.5, adapter);
    ecModel = setParam(ecModel, 'lb', 'R5', 10);
    ecModel = setParam(ecModel, 'obj', 'R5', -1);

    solution = getPfbaEnzymes(ecModel);
    verifyEqual(testCase, solution.stat, 1)
    verifyEqual(testCase, solution.objectiveValue, -10, 'RelTol', 1e-5)

    solution = getPfbaEnzymes(ecModel, 'fractionOfOptimum', 0.9);
    verifyEqual(testCase, solution.stat, 1)
    verifyEqual(testCase, solution.objectiveValue, -10, 'RelTol', 1e-5)
    verifyGreaterThanOrEqual(testCase, solution.objectiveValue, -11)
end

function testGetEnzymeUsageDemandRatio_tc0286(testCase)
    % Verifies the demand ratio of getEnzymeUsage: the usage of the enzymes
    % with a measured concentration divided by their measured
    % concentrations, over all of them and over those that carry flux, NaN
    % without a measured concentration, and the same whatever 'zero' is.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);
    ecModel.ec.kcat(:) = 100;
    ecModel.ec.source(:) = {'manual'};
    ecModel = applyKcatConstraints(ecModel);
    ecModel = setProtPoolSize(ecModel, [], [], [], adapter);

    [~, idx] = ismember(strcat('usage_prot_', ecModel.ec.enzymes), ecModel.rxns);
    ecModel.ec.concs = nan(numel(ecModel.ec.enzymes), 1);
    ecModel.ec.concs(1:3) = [2; 4; 1];
    fluxes = zeros(numel(ecModel.rxns), 1);
    fluxes(idx(1)) = 3;
    fluxes(idx(3)) = 1.5;
    fluxes(idx(4)) = 7;

    usageData = getEnzymeUsage(ecModel, fluxes);
    verifyEqual(testCase, usageData.measuredProtein, 7, 'AbsTol', 1e-12)
    verifyEqual(testCase, usageData.demandedProtein, 4.5, 'AbsTol', 1e-12)
    verifyEqual(testCase, usageData.demandRatio, 4.5/7, 'AbsTol', 1e-12)
    verifyEqual(testCase, usageData.measuredProteinActive, 3, 'AbsTol', 1e-12)
    verifyEqual(testCase, usageData.demandRatioActive, 1.5, 'AbsTol', 1e-12)

    withoutZero = getEnzymeUsage(ecModel, fluxes, 'zero', false);
    verifyEqual(testCase, withoutZero.demandRatio, usageData.demandRatio, 'AbsTol', 1e-12)
    verifyEqual(testCase, withoutZero.demandRatioActive, usageData.demandRatioActive, 'AbsTol', 1e-12)

    report = reportEnzymeUsage(ecModel, usageData);
    verifyEqual(testCase, report.demandRatio, usageData.demandRatio, 'AbsTol', 1e-12)
    verifyEqual(testCase, report.demandRatioActive, usageData.demandRatioActive, 'AbsTol', 1e-12)

    % A usage below the threshold counts as demand but not as active.
    lowFluxes = fluxes;
    lowFluxes(idx(2)) = 1e-8;
    usageData = getEnzymeUsage(ecModel, lowFluxes);
    verifyEqual(testCase, usageData.demandedProtein, 4.5 + 1e-8, 'AbsTol', 1e-12)
    verifyEqual(testCase, usageData.measuredProteinActive, 3, 'AbsTol', 1e-12)
    verifyEqual(testCase, usageData.demandRatioActive, 1.5, 'AbsTol', 1e-12)

    % An enzyme without a usage reaction is left out with its concentration.
    reduced = removeReactions(ecModel, ecModel.rxns(idx(1)));
    reducedFluxes = fluxes;
    reducedFluxes(idx(1)) = [];
    warning('off', 'getEnzymeUsage:missingUsageReaction')
    restore = onCleanup(@() warning('on', 'getEnzymeUsage:missingUsageReaction'));
    usageData = getEnzymeUsage(reduced, reducedFluxes);
    verifyEqual(testCase, usageData.measuredProtein, 5, 'AbsTol', 1e-12)
    verifyEqual(testCase, usageData.demandedProtein, 1.5, 'AbsTol', 1e-12)
    verifyEqual(testCase, usageData.demandRatioActive, 1.5, 'AbsTol', 1e-12)

    % A usageData without the demand fields gives NaN in the report.
    bare = rmfield(getEnzymeUsage(ecModel, fluxes), ...
        {'measuredProtein','measuredProteinActive','demandedProtein','demandRatio','demandRatioActive'});
    report = reportEnzymeUsage(ecModel, bare);
    verifyTrue(testCase, isnan(report.demandRatio))
    verifyTrue(testCase, isnan(report.demandRatioActive))

    % A concentration vector shorter than the enzyme list counts as unmeasured.
    short = ecModel;
    short.ec.concs = [2; 4];
    usageData = getEnzymeUsage(short, fluxes);
    verifyEqual(testCase, usageData.measuredProtein, 6, 'AbsTol', 1e-12)
    short.ec.concs = [];
    usageData = getEnzymeUsage(short, fluxes);
    verifyTrue(testCase, isnan(usageData.demandRatio))

    ecModel.ec.concs(:) = NaN;
    usageData = getEnzymeUsage(ecModel, fluxes);
    verifyEqual(testCase, usageData.measuredProtein, 0)
    verifyTrue(testCase, isnan(usageData.demandRatio))
    verifyTrue(testCase, isnan(usageData.demandRatioActive))
end


function ecModel = fixtureForRelaxProteomicsGreedy()
% Builds the shared fixture used by the relaxProteomicsGreedy tests below:
% ecTestGEM with uniform kcat=10 and protein pool sized via
% Ptot=0.5/f=0.5/sigma=0.5, giving unconstrained growth of 90. P5 is R5's
% sole catalyst and the true bottleneck (R2/R3's own enzymes never carry
% flux on this fixture); P4 catalyses R3, which is never on the critical
% path. Concentrations are constrained to P5=10 and P4=5, which drops growth
% to 7.2 = 90*(10/125).
geckoPath = findGECKOroot;
adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
model = getGeckoTestModel();
ecModel = makeEcModel(model, false, adapter);
ecModel = getECfromGEM(ecModel);
ecModel.ec.kcat(:) = 10;
ecModel.ec.source(:) = {'manual'};
ecModel = applyKcatConstraints(ecModel);
ecModel = setProtPoolSize(ecModel, 0.5, 0.5, 0.5, adapter);

ecModel.ec.concs(:) = NaN;
ecModel.ec.concs(strcmp(ecModel.ec.enzymes,'P5')) = 10;
ecModel.ec.concs(strcmp(ecModel.ec.enzymes,'P4')) = 5;
ecModel = constrainEnzConcs(ecModel);
end


function testRelaxProteomicsGreedyConverges_tc0026(testCase)
    % Verifies relaxProteomicsGreedy greedily relaxes the most-shadow-priced
    % proteomics-constrained enzyme each round until minimalGrowth is
    % reached. On this fixture it converges in exactly one step, relaxing
    % only P5 (the true bottleneck; P4's shadow price is 0 since R3 is never
    % on the critical path) straight to growth=90, and records that step's
    % trace (before=7.2, after=90, shadowPrice=-0.72).
    ecModel = fixtureForRelaxProteomicsGreedy();

    solBefore = solveLP(ecModel);
    verifyEqual(testCase, solBefore.f, 7.2, 'AbsTol', 1e-9)

    result = relaxProteomicsGreedy(ecModel, 'minimalGrowth', 50);
    verifyTrue(testCase, result.converged)
    verifyEqual(testCase, result.finalGrowth, 90, 'AbsTol', 1e-9)
    verifyEqual(testCase, fieldnames(result.relaxed), {'P5'})
    verifyEqual(testCase, result.relaxed.P5, 10, 'AbsTol', 1e-9)
    verifyEqual(testCase, numel(result.trace), 1)
    verifyEqual(testCase, result.trace(1).iteration, 0)
    verifyEqual(testCase, result.trace(1).relaxedUniprot, 'P5')
    verifyEqual(testCase, result.trace(1).growthBefore, 7.2, 'AbsTol', 1e-9)
    verifyEqual(testCase, result.trace(1).growthAfter, 90, 'AbsTol', 1e-9)
    verifyEqual(testCase, result.trace(1).shadowPrice, -0.72, 'AbsTol', 1e-9)
end


function testRelaxProteomicsGreedyExhaustsCandidates_tc0027(testCase)
    % When minimalGrowth is unreachable, relaxProteomicsGreedy relaxes P5,
    % whose bound limits growth, and returns with converged false and growth
    % 90. The bound of P4 does not limit growth, so P4 is not relaxed.
    ecModel = fixtureForRelaxProteomicsGreedy();
    [result, relaxedModel] = relaxProteomicsGreedy(ecModel, 'minimalGrowth', 1000);
    verifyFalse(testCase, result.converged)
    verifyEqual(testCase, result.finalGrowth, 90, 'AbsTol', 1e-9)
    verifyEqual(testCase, fieldnames(result.relaxed), {'P5'})
    verifyEqual(testCase, relaxedModel.ub(strcmp(relaxedModel.rxns, 'usage_prot_P4')), 5)

    % The protein pool limits growth at 90 and P5 is used below its bound.
    % The balance of P5 has the shadow price of its share of the pool, and
    % relaxing P5 does not raise growth.
    ecModel.ub(strcmp(ecModel.rxns, 'usage_prot_P5')) = 900;
    result = relaxProteomicsGreedy(ecModel, 'minimalGrowth', 1000);
    verifyEqual(testCase, result.finalGrowth, 90, 'AbsTol', 1e-9)
    verifyEmpty(testCase, fieldnames(result.relaxed))
end


function testRelaxProteomicsGreedyMaxIterationsRaises_tc0028(testCase)
    % With no relaxation allowed, relaxProteomicsGreedy raises an error while
    % the bound of P5 still limits growth below the target.
    ecModel = fixtureForRelaxProteomicsGreedy();
    try
        relaxProteomicsGreedy(ecModel, 'minimalGrowth', 1000, 'maxIterations', 0);
        raised = false;
    catch
        raised = true;
    end
    verifyTrue(testCase, raised)
end


function testResolveOkpApiKeyResolutionOrder_tc0029(testCase)
    % resolveOkpApiKey: argKey beats the OKP_API_KEY environment variable,
    % which beats data/okpApiKey.txt, which beats erroring when none are set.
    % Used by kcatsFromOKP and updateKcatSources.
    scratchDir = fullfile(tempname);
    mkdir(fullfile(scratchDir,'data'));
    cleanupDir = onCleanup(@() rmdir(scratchDir, 's'));

    oldEnv = getenv('OKP_API_KEY');
    cleanupEnv = onCleanup(@() setenv('OKP_API_KEY', oldEnv));

    % Nothing set anywhere: errors.
    setenv('OKP_API_KEY', '');
    try
        resolveOkpApiKey('', scratchDir);
        raised = false;
    catch
        raised = true;
    end
    verifyTrue(testCase, raised)

    % File only.
    fID = fopen(fullfile(scratchDir,'data','okpApiKey.txt'), 'w');
    fprintf(fID, 'ak_from_file');
    fclose(fID);
    verifyEqual(testCase, resolveOkpApiKey('', scratchDir), 'ak_from_file')

    % Env beats file.
    setenv('OKP_API_KEY', 'ak_from_env');
    verifyEqual(testCase, resolveOkpApiKey('', scratchDir), 'ak_from_env')

    % Explicit arg beats both.
    verifyEqual(testCase, resolveOkpApiKey('ak_from_arg', scratchDir), 'ak_from_arg')
end


function testKcatsFromOKPCatRange_tc0069(testCase)
    % CatRange's prediction is a class range ('10 to 100 s^-1'), read as its
    % geometric midpoint, or half the upper bound for the class from 0.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);
    ecModel.metSmiles = repmat({''}, numel(ecModel.mets), 1);
    ecModel.metSmiles(strcmp(ecModel.mets,'m1c')) = {'C(C1C)O'};
    scratchDir = tempname;
    mkdir(fullfile(scratchDir,'data'));
    cleanupDir = onCleanup(@() rmdir(scratchDir, 's'));
    adapter.params.path = scratchDir;
    writelines(["jobId: j1"; "method: CatRange"; "resultOf: j1"], ...
        fullfile(scratchDir, 'data', 'OKP_job_catrange.txt'));
    resultFile = fullfile(scratchDir, 'data', 'OKP_output_catrange.csv');

    writelines(["Predicted kcat range: kcat (1/s),Source kcat,Extra Info kcat,Protein Sequence,Substrate"; ...
        "10 to 100 s^-1,Prediction from CatRange,Predicted range: 10 to 100 s^-1,MRAL,C(C1C)O"], resultFile);
    kcatList = kcatsFromOKP(ecModel, 'method', 'CatRange', 'useStored', true, 'save', false, ...
        'modelAdapter', adapter);
    verifyEqual(testCase, kcatList.kcats, 10^1.5, 'RelTol', 1e-12)
    verifyEqual(testCase, kcatList.kcatSource, {'OKP-CatRange'})

    writelines(["Predicted kcat range: kcat (1/s),Source kcat,Extra Info kcat,Protein Sequence,Substrate"; ...
        "0 to 1e-08 s^-1,Prediction from CatRange,,MRAL,C(C1C)O"], resultFile);
    kcatList = kcatsFromOKP(ecModel, 'method', 'CatRange', 'useStored', true, 'save', false, ...
        'modelAdapter', adapter);
    verifyEqual(testCase, kcatList.kcats, 5e-9, 'RelTol', 1e-12)
end

function testKcatsFromOKPFetchesJob_tc0030(testCase)
    % With a submitted job, kcatsFromOKP fetches the result from the OKP
    % API, stores it and records which job it came from. The API is
    % replaced by a webread on the path that reports the job as completed
    % and returns a result, so no request leaves the machine.
    oldEnv = getenv('OKP_API_KEY');
    cleanupEnv = onCleanup(@() setenv('OKP_API_KEY', oldEnv));
    setenv('OKP_API_KEY', 'ak_test');
    stubDir = tempname;
    mkdir(stubDir);
    fid = fopen(fullfile(stubDir, 'webread.m'), 'w');
    fprintf(fid, '%s\n', ...
        'function out = webread(url, varargin)', ...
        'if contains(url, ''/status/'')', ...
        '    out = struct(''status'', ''completed'');', ...
        'else', ...
        '    out = sprintf(''kcat (1/s),Source kcat,Extra Info kcat,Protein Sequence,Substrate\n12.5,Prediction from KinForm-H,,MRAL,C(C1C)O\n'');', ...
        'end', ...
        'end');
    fclose(fid);
    addpath(stubDir, '-begin');
    cleanupStub = onCleanup(@() rmpath(stubDir));

    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);
    ecModel.metSmiles = repmat({''}, numel(ecModel.mets), 1);
    ecModel.metSmiles(strcmp(ecModel.mets,'m1c')) = {'C(C1C)O'};
    scratchDir = tempname;
    mkdir(fullfile(scratchDir,'data'));
    cleanupDir = onCleanup(@() rmdir(scratchDir, 's'));
    adapter.params.path = scratchDir;
    writelines(["jobId: j7"; "method: KinForm-H"], fullfile(scratchDir, 'data', 'OKP_job_kinform_h.txt'));

    [~, kcatList, done] = evalc('kcatsFromOKP(ecModel, ''method'', ''KinForm-H'', ''save'', false, ''modelAdapter'', adapter);');
    verifyTrue(testCase, done)
    verifyEqual(testCase, kcatList.kcats, 12.5)
    verifyEqual(testCase, kcatList.kcatSource, {'OKP-KinForm-H'})
    verifyEqual(testCase, kcatList.source, 'OpenKineticsPredictor')
    verifyTrue(testCase, isfile(fullfile(scratchDir, 'data', 'OKP_output_kinform_h.csv')))
    verifySubstring(testCase, fileread(fullfile(scratchDir, 'data', 'OKP_job_kinform_h.txt')), 'resultOf: j7')
end


function testGetECfromGEMRejectsMalformedComponents_tc0031(testCase)
    % Verifies getECfromGEM only accepts an EC code whose four
    % dot-separated components are each purely digits or the wildcard '-':
    % a malformed component containing letters or underscores (e.g.
    % '1.1.1.n12' or '1_2_3_4') is rejected and left empty, while a
    % well-formed wildcarded code (e.g. '1.2.3.-') is kept.
    clear model
    model.rxns = {'R1';'R2';'R3';'R4'};
    model.eccodes = {'1.1.1.1'; '1.1.1.n12'; '1_2_3_4'; '1.2.3.-'};
    model.ec.rxns = model.rxns;
    model.ec.geckoLight = false;

    ecModel = getECfromGEM(model);
    expected = {'1.1.1.1'; ''; ''; '1.2.3.-'};
    verifyEqual(testCase, ecModel.ec.eccodes, expected)
end


function testFindECInDBIntersectionDedupesWildcardPair_tc0032(testCase)
    % Verifies that reconciling EC annotations across an AND-complex's genes
    % via findECInDB de-duplicates a code that matches via both itself and
    % its own wildcard parent. Gene 1's protein has two EC tokens,
    % '1.1.1.1' and its own wildcard parent '1.1.1.-' (space-separated, the
    % format getECstring expects for one protein's multiple activities);
    % gene 2's protein has the single token '1.1.1.1'. The intersection across both
    % genes must return '1.1.1.1' once, not twice.
    geneHashMap = containers.Map({'G1','G2'}, {1,2});
    geneIndex = {1; 2};
    DBecNum = {'1.1.1.1 1.1.1.-'; '1.1.1.1'};
    DBMW = [10000; 20000];

    EC = findECInDB({'G1','G2'}, DBecNum, DBMW, geneIndex, geneHashMap);
    verifyEqual(testCase, EC, '1.1.1.1')
end


function testFuzzyKcatMatchingWildcardExhaustionDoesNotCrash_tc0033(testCase)
    % Verifies that when an EC code has no BRENDA match at any wildcard
    % level, including the fully wildcarded '-.-.-.-' (which matches every
    % EC number in BRENDA), fuzzyKcatMatching's escalation loop terminates
    % cleanly and reports "no match" (kcat 0, origin NaN) instead of
    % erroring. The fixture BRENDA kcat table has no rows, so nothing can match.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);
    ecModel.ec.eccodes{strcmp(ecModel.ec.rxns, 'R2_EXP_1')} = '9.9.9.9';

    scratchDir = fullfile(tempname);
    brendaDir = fullfile(scratchDir, 'data');
    mkdir(brendaDir);
    cleanupDir = onCleanup(@() rmdir(scratchDir, 's'));
    % No rows at all, so the escalation loop runs out of levels without
    % ever matching.
    fid = fopen(fullfile(brendaDir, 'kcat.tsv'), 'w');
    fprintf(fid, '# BRENDA release test-fixture - kcat in 1/s\n');
    fprintf(fid, 'ec_code\tsubstrate\torganism\tkcat_max\tkcat_median\tn\treferences\n');
    fclose(fid);
    fid = fopen(fullfile(brendaDir, 'mw.tsv'), 'w');
    fprintf(fid, '# BRENDA release test-fixture - molecular weight in g/mol\n');
    fprintf(fid, 'ec_code\tsubstrate\torganism\tmw\tn\treferences\n');
    fprintf(fid, '0.0.0.0\t*\tplaceholder\t1\t1\t*\n');
    fclose(fid);
    fid = fopen(fullfile(brendaDir, 'sa.tsv'), 'w');
    fprintf(fid, '# BRENDA release test-fixture - specific activity in umol/min/mg\n');
    fprintf(fid, 'ec_code\tsubstrate\torganism\tsa_max\tsa_median\tn\treferences\n');
    fprintf(fid, '0.0.0.0\t*\tplaceholder\t1\t1\t1\t*\n');
    fclose(fid);
    % getPhylDistStructPath also resolves under params.path/data; reuse
    % ecTestGEM's own real fixture rather than fabricating a second one.
    copyfile(fullfile(geckoPath,'test','unit_tests','ecTestGEM','data','PhylDist.mat'), ...
        fullfile(brendaDir, 'PhylDist.mat'));

    fuzzyAdapter = adapter;
    fuzzyAdapter.params.path = scratchDir;

    % Must complete without erroring, and report a clean "no match" rather
    % than crashing or leaving a garbled value.
    kcatList = fuzzyKcatMatching(ecModel, ismember(ecModel.ec.rxns,{'R2_EXP_1'}), fuzzyAdapter);
    verifyEqual(testCase, kcatList.kcats, 0)
    verifyTrue(testCase, isnan(kcatList.origin))
end


function testGetStandardKcatUsesSubsystemKcatWheneverAnyMatches_tc0034(testCase)
    % Verifies that getStandardKcat assigns a GPR-less reaction its own
    % subsystem's kcat whenever any subsystem has a computed kcat, even when
    % the model has more than one distinct subsystem. R1 has no GPR and
    % shares subSystem 'SubA' with R3 (kcat 50); R5 sits in a different
    % subSystem 'SubB' (kcat 999, deliberately large so it would skew the
    % model-wide fallback if selected by mistake). R1 must be assigned SubA's
    % kcat (50), not the model-wide standardKcat fallback.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);
    ecModel.ec.kcat(:) = 0;
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R3')) = 50;
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R5')) = 999;
    ecModel.ec.source(:) = {'manual'};

    ecModel.subSystems = repmat({{''}}, size(ecModel.rxns));
    ecModel.subSystems(strcmp(ecModel.rxns,'R1')) = {{'SubA'}};
    ecModel.subSystems(strcmp(ecModel.rxns,'R3')) = {{'SubA'}};
    ecModel.subSystems(strcmp(ecModel.rxns,'R5')) = {{'SubB'}};

    ecModel = getStandardKcat(ecModel, 'modelAdapter', adapter, 'threshold', 1, 'fillZeroKcat', false);

    r1kcat = ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R1'));
    verifyEqual(testCase, r1kcat, 50)
end


function testKcatsFromDLKcatSubstrateMatchIsCaseInsensitive_tc0035(testCase)
    % Verifies kcatsFromDLKcat matches a DLKcat output file's substrate
    % names against model.metNames case-insensitively, so an output file
    % whose substrate names differ only in case from model.metNames (e.g.
    % 'M1' vs. 'm1') is still recognized rather than reported as
    % "substrate not found".
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);

    scratchDir = fullfile(tempname);
    mkdir(fullfile(scratchDir, 'data'));
    cleanupDir = onCleanup(@() rmdir(scratchDir, 's'));
    adapter.params.path = scratchDir;
    fid = fopen(fullfile(scratchDir, 'data', 'DLKcat.tsv'),'w');
    fprintf(fid,'rxns\tgenes\tsubstrates\tsmiles\tsequence\tkcat\n');
    % 'M1' (uppercase) against the model's own lowercase 'm1' -- must still match.
    fprintf(fid,'R2_EXP_1\tG1\tM1\tsmiles\tseq\t12.5\n');
    fclose(fid);

    kcatList = kcatsFromDLKcat(ecModel, 'via', 'file', 'save', false, 'modelAdapter', adapter);
    verifyEqual(testCase, kcatList.kcats, 12.5)
    verifyEqual(testCase, kcatList.substrates, {'M1'})
end


function testMakeEcModelSortsEcGenes_tc0036(testCase)
    % Verifies makeEcModel sorts ec.genes alphabetically (permuting
    % ec.enzymes/ec.mw/ec.sequence in lockstep), regardless of the order
    % genes are declared in model.genes. Reorders ecTestGEM's genes (which
    % are otherwise already alphabetical) before building the ecModel, so
    % the test actually exercises the sort rather than an already-sorted
    % pass-through.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    newOrder = [5 3 1 4 2];
    model.genes = model.genes(newOrder);
    model.rxnGeneMat = model.rxnGeneMat(:,newOrder);

    ecModel = makeEcModel(model, false, adapter);

    expEcGenes = {'G1';'G2';'G3';'G4';'G5'};
    verifyEqual(testCase,ecModel.ec.genes,expEcGenes)
    expEnzymes = {'P1';'P2';'P3';'P4';'P5'};
    verifyEqual(testCase,ecModel.ec.enzymes,expEnzymes)
    expMW = [10000;20000;30000;40000;50000];
    verifyEqual(testCase,ecModel.ec.mw,expMW)
    expSequence = {'MRAL';'MNTD';'MSYN';'MDFM';'MLFK'};
    verifyEqual(testCase,ecModel.ec.sequence,expSequence);
end


function testKcatsFromDLKcatUnrecognizedSubstrate_tc0037(testCase)
    % A row with a substrate that is not in the model is left out with a
    % warning.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);

    scratchDir = fullfile(tempname);
    mkdir(fullfile(scratchDir, 'data'));
    cleanupDir = onCleanup(@() rmdir(scratchDir, 's'));
    adapter.params.path = scratchDir;
    fid = fopen(fullfile(scratchDir, 'data', 'DLKcat.tsv'),'w');
    fprintf(fid,'rxns\tgenes\tsubstrates\tsmiles\tsequence\tkcat\n');
    fprintf(fid,'R2_EXP_1\tG1\tm1\tsmiles\tseq\t12.5\n');
    fprintf(fid,'R2_EXP_2\tG3\tNOTAREALMETABOLITE\tsmiles\tseq\t7\n');
    fclose(fid);

    kcatList = verifyWarning(testCase, @() kcatsFromDLKcat(ecModel, 'via', 'file', 'save', false, ...
        'modelAdapter', adapter), 'readDLKcatOutput:unknownSubstrate');
    verifyEqual(testCase, kcatList.rxns, {'R2_EXP_1'})
end

function testLoadDatabasesDuplicateUniprotEntriesErrorsCleanly_tc0038(testCase)
    % Verifies that loadDatabases reports duplicate UniProt entries with a
    % clean error, rather than crashing.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));

    scratchDir = fullfile(tempname);
    cleanupDir = onCleanup(@() rmdir(scratchDir, 's'));
    mkdir(fullfile(scratchDir,'data'));
    fid = fopen(fullfile(scratchDir,'data','uniprot.tsv'),'w');
    fprintf(fid,'Entry\tGene Names (ordered locus)\tEC number\tMass\tSequence\n');
    fprintf(fid,'P1\tG1\t1.1.1.1\t10000\tMRAL\n');
    fprintf(fid,'P1\tG1\t1.1.1.1\t10000\tMRAL\n');
    fclose(fid);

    dbAdapter = adapter;
    dbAdapter.params.path = scratchDir;

    try
        loadDatabases('uniprot', dbAdapter);
        errored = false;
        msg = '';
    catch ME
        errored = true;
        msg = ME.message;
    end
    verifyTrue(testCase, errored)
    verifyFalse(testCase, contains(msg, 'dispEM'))
    verifyTrue(testCase, contains(msg, 'Duplicate entries'))
end


function testAddNewRxnsToECMissingGeneErrorsCleanly_tc0039(testCase)
    % Verifies that addNewRxnsToEC reports a gene referenced in grRules but
    % missing from newEnzymes with a clean error naming that gene, rather
    % than crashing.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);

    newRxns.rxns      = {'RNEWA'};
    newRxns.rxnNames  = {'RNEWA'};
    newRxns.equations = {'m1[c] => e2[e]'};
    newRxns.grRules   = {'GNEW1 or GNEW2'};

    % GNEW2 is referenced in grRules but deliberately left out of newEnzymes below.
    newEnzymes.enzymes = {'ENEW1'};
    newEnzymes.genes   = {'GNEW1'};
    newEnzymes.mw      = 15000;

    try
        addNewRxnsToEC(ecModel, newRxns, newEnzymes, adapter);
        errored = false;
        msg = '';
    catch ME
        errored = true;
        msg = ME.message;
    end
    verifyTrue(testCase, errored)
    verifyFalse(testCase, contains(msg, 'dispEM'))
    verifyTrue(testCase, contains(msg, 'GNEW2'))
end


function testGetSubsetEcModelMismatchedReactionsErrorsCleanly_tc0040(testCase)
    % Verifies that getSubsetEcModel reports reactions in smallGEM that
    % cannot be matched to bigEcModel with a clean error naming those
    % reactions, rather than crashing.
    clear bigEcModel smallGEM
    bigEcModel.rxns = {'R1';'R2_EXP_1'};
    smallGEM.rxns   = {'R1';'R3'};

    try
        getSubsetEcModel(bigEcModel, smallGEM);
        errored = false;
        msg = '';
    catch ME
        errored = true;
        msg = ME.message;
    end
    verifyTrue(testCase, errored)
    verifyFalse(testCase, contains(msg, 'dispEM'))
    verifyTrue(testCase, contains(msg, 'R3'))
end


function testMergeKcatsGeneralizesToNSourcesWithExactTier_tc0041(testCase)
    % mergeKcats generalizes mergeDLKcatAndFuzzyKcats (kept as a thin,
    % deprecated wrapper around it) from two fixed inputs to any number of
    % kcatLists, each of which may itself mix several sources via a per-row
    % kcatSource field -- e.g. the output of kcatsFromOKP,
    % modelled here as okpList, carrying both an exact BRENDA hit (no
    % wildcard/origin metadata at all) and a CataPro prediction.
    fuzzyList.rxns        = {'R1'; 'R2'};
    fuzzyList.kcats       = [5; 8];
    fuzzyList.genes       = {{}; {}};
    fuzzyList.substrates  = {{}; {}};
    fuzzyList.eccodes     = {'1.1.1.1'; '1.1.1.2'};
    fuzzyList.wildcardLvl = [0; 0];
    fuzzyList.origin      = [1; 1];
    fuzzyList.source      = 'brenda';

    dlkcatList.rxns       = {'R1'; 'R3'};
    dlkcatList.kcats      = [50; 30];
    dlkcatList.genes      = {'G1'; 'G3'};
    dlkcatList.substrates = {'m1'; 'm3'};
    dlkcatList.source     = 'DLKcat';

    okpList.rxns       = {'R1'; 'R4'};
    okpList.kcats      = [99; 15];
    okpList.genes      = {[]; []};
    okpList.substrates = {[]; []};
    okpList.kcatSource = {'BRENDA'; 'CataPro'};

    mergedKcatList = mergeKcats({fuzzyList, dlkcatList, okpList}, ...
        {'database_exact', 'database_top', 'dlkcat'});

    % R1: fuzzy gives 'database_top' (wc=0, origin=1); OKP's BRENDA row has
    % no wildcard/origin metadata at all, so it is an exact hit --
    % 'database_exact' outranks 'database_top', so OKP's 99 is kept, not
    % fuzzy's 5 or DLKcat's 50 (DLKcat is never even reached for R1).
    r1 = strcmp(mergedKcatList.rxns, 'R1');
    verifyEqual(testCase, sum(r1), 1)
    verifyEqual(testCase, mergedKcatList.kcats(r1), 99)

    % R2: only in fuzzy ('database_top') -- kept.
    r2 = strcmp(mergedKcatList.rxns, 'R2');
    verifyEqual(testCase, mergedKcatList.kcats(r2), 8)

    % R3: only in DLKcat -- kept via the 'dlkcat' tier.
    r3 = strcmp(mergedKcatList.rxns, 'R3');
    verifyEqual(testCase, mergedKcatList.kcats(r3), 30)

    % R4: only in OKP as 'CataPro', a source not listed in sourcePriority --
    % dropped, not present in the merged output at all.
    verifyEqual(testCase, sum(strcmp(mergedKcatList.rxns, 'R4')), 0)
end


function testMergeDLKcatAndFuzzyKcatsDelegatesToMergeKcats_tc0042(testCase)
    % Verifies mergeDLKcatAndFuzzyKcats, called positionally, delegates to
    % mergeKcats using a fixed three-tier priority order (database_top >
    % dlkcat > database_bottom), using the same style of fixture
    % testKcats_tc0011 already established for this function.
    fuzzyList.rxns        = {'R1'; 'R2'; 'R3'};
    fuzzyList.kcats       = [5; 8; 2];
    fuzzyList.genes       = {{}; {}; {}};
    fuzzyList.substrates  = {{}; {}; {}};
    fuzzyList.eccodes     = {'1.1.1.1'; '1.1.1.2'; '1.1.1.3'};
    % R1: origin 1, top-tier match. R2: no BRENDA row at all (DLKcat only).
    % R3: wildcardLvl 1, only within the bottom tier's wildcard allowance.
    fuzzyList.wildcardLvl = [0; NaN; 1];
    fuzzyList.origin      = [1; NaN; 6];
    fuzzyList.source      = 'brenda';

    dlkcatList.rxns       = {'R1'; 'R2'};
    dlkcatList.kcats      = [50; 80];
    dlkcatList.genes      = {'G1'; 'G2'};
    dlkcatList.substrates = {'m1'; 'm2'};
    dlkcatList.source     = 'DLKcat';

    mergedKcatList = mergeDLKcatAndFuzzyKcats(dlkcatList, fuzzyList);

    % R1: BRENDA top-tier match (5) is selected over DLKcat (50).
    r1 = strcmp(mergedKcatList.rxns, 'R1');
    verifyEqual(testCase, mergedKcatList.kcats(r1), 5)
    % R2: no BRENDA row -- DLKcat (80) is the only candidate.
    r2 = strcmp(mergedKcatList.rxns, 'R2');
    verifyEqual(testCase, mergedKcatList.kcats(r2), 80)
    % R3: BRENDA bottom-tier wildcard match (2), no DLKcat row to compete.
    r3 = strcmp(mergedKcatList.rxns, 'R3');
    verifyEqual(testCase, mergedKcatList.kcats(r3), 2)
end


function testLoadBRENDAdataParsesNewTsvFormat_tc0043(testCase)
    % Verifies loadBRENDAdata parses kcat.tsv/mw.tsv/sa.tsv files (a
    % `#`-prefixed release line, a tab-delimited column header, bare EC
    % codes, plain organism strings, and, for kcat/sa, both a _max and
    % _median aggregate per row), and that the _max column -- not _median --
    % is the value used.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    adapter.params.kcat_sources.brenda.aggregation = 'max'; % the default preset's median is not what this test reads

    scratchDir = fullfile(tempname);
    cleanupDir = onCleanup(@() rmdir(scratchDir, 's'));
    mkdir(fullfile(scratchDir,'data'));
    fid = fopen(fullfile(scratchDir,'data','kcat.tsv'), 'w');
    fprintf(fid, '# BRENDA release 2026.1 generated 2026-05-28 - CC BY 4.0 - kcat in 1/s\n');
    fprintf(fid, 'ec_code\tsubstrate\torganism\tkcat_max\tkcat_median\tn\treferences\n');
    fprintf(fid, '1.2.3.4\tm1\ttestorg\t99\t5\t3\tPMID:1\n');
    fclose(fid);
    fid = fopen(fullfile(scratchDir,'data','mw.tsv'), 'w');
    fprintf(fid, '# BRENDA release 2026.1 generated 2026-05-28 - CC BY 4.0 - molecular weight in g/mol\n');
    fprintf(fid, 'ec_code\tsubstrate\torganism\tmw\tn\treferences\n');
    fprintf(fid, '1.2.3.4\t*\ttestorg\t60000\t1\t*\n');
    fclose(fid);
    fid = fopen(fullfile(scratchDir,'data','sa.tsv'), 'w');
    fprintf(fid, '# BRENDA release 2026.1 generated 2026-05-28 - CC BY 4.0 - specific activity in umol/min/mg\n');
    fprintf(fid, 'ec_code\tsubstrate\torganism\tsa_max\tsa_median\tn\treferences\n');
    fprintf(fid, '1.2.3.4\t*\ttestorg\t120\t7\t2\tPMID:2\n');
    fclose(fid);

    brendaAdapter = adapter;
    brendaAdapter.params.path = scratchDir;

    [KCATcell, SAcell] = loadBRENDAdata('modelAdapter', brendaAdapter);

    verifyEqual(testCase, KCATcell{1}, {'1.2.3.4'})
    verifyEqual(testCase, KCATcell{2}, {'m1'})
    verifyEqual(testCase, KCATcell{3}, {'testorg'})
    verifyEqual(testCase, KCATcell{4}, 99, 'AbsTol', 1e-9) % kcat_max, not kcat_median (5)

    verifyEqual(testCase, SAcell{1}, {'1.2.3.4'})
    verifyEqual(testCase, SAcell{2}, {'testorg'})
    % sa_max [umol/min/mg -> mmol/s/g] (x1/60) times mw [g/mol -> g/mmol] (x1/1000)
    expectedKcat = (120/60) * (60000/1000);
    verifyEqual(testCase, SAcell{3}, expectedKcat, 'AbsTol', 1e-9)
    verifyEqual(testCase, SAcell{4}, 60000/1000, 'AbsTol', 1e-9)
end


function testMakeEcModelFallsBackToKeggForUnmatchedGenes_tc0044(testCase)
    % Verifies that makeEcModel falls back to databases.kegg for a gene with
    % no UniProt match: ec.mw and ec.sequence are filled from the KEGG row,
    % and ec.enzymes gets the UniProt accession held on that row, or --
    % when that column is itself empty, as tested here -- the bare KEGG gene
    % id as a fallback identifier. Such a gene must not appear in the
    % noUniprot output.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();

    scratchDir = fullfile(tempname);
    cleanupDir = onCleanup(@() rmdir(scratchDir, 's'));
    mkdir(fullfile(scratchDir,'data'));
    % G5 is deliberately absent from uniprot.tsv (only G1-G4 are UniProt-matched)
    % but present in kegg.tsv with an empty UniProt-accession column (col 1),
    % forcing the bare-KEGG-gene-id fallback rather than the more common
    % KEGG-row-has-a-UniProt-accession case.
    fid = fopen(fullfile(scratchDir,'data','uniprot.tsv'), 'w');
    fprintf(fid, 'Entry\tGene Names (ordered locus)\tEC number\tMass\tSequence\n');
    fprintf(fid, 'P1\tG1\t1.1.1.1\t10000\tMRAL\n');
    fprintf(fid, 'P2\tG2\t1.1.1.1\t20000\tMNTD\n');
    fprintf(fid, 'P3\tG3\t1.1.1.1\t30000\tMSYN\n');
    fprintf(fid, 'P4\tG4\t1.1.2.1\t40000\tMDFM\n');
    fclose(fid);
    fid = fopen(fullfile(scratchDir,'data','kegg.tsv'), 'w');
    fprintf(fid, ',G5,G5,1.1.1.3,50000,"",MLFK\n');
    fclose(fid);

    keggAdapter = adapter;
    keggAdapter.params.path = scratchDir;

    [ecModel, noUniprot] = makeEcModel(model, false, keggAdapter);

    g5 = strcmp(ecModel.ec.genes,'G5');
    verifyTrue(testCase, any(g5))
    verifyEqual(testCase, ecModel.ec.enzymes{g5}, 'G5') % bare KEGG gene id, no UniProt accession on the row
    verifyEqual(testCase, ecModel.ec.mw(g5), 50000)
    verifyEqual(testCase, ecModel.ec.sequence{g5}, 'MLFK')
    % G5 was resolved (via KEGG), so it must not appear in noUniprot.
    verifyEqual(testCase, sum(strcmp(noUniprot,'G5')), 0)
end


function testReportEnzymeUsageSkipsOnlyFullyInactiveEnzymes_tc0045(testCase)
    % Verifies reportEnzymeUsage's topAbsUsage table skips an enzyme only
    % when every one of its reactions carries no flux; an enzyme with some
    % flux-carrying and some inactive reactions is still reported, attributed
    % only to the flux-carrying subset. Uses a minimal hand-built
    % ecModel-like struct with three enzymes covering all three cases:
    %   P1 -- Ra, Rb, neither carries flux            -> skipped entirely
    %   P2 -- Rc, Rd; only Rc carries flux             -> single-branch, Rc only
    %   P3 -- Re, Rf, Rg; Re and Rf carry flux, Rg not -> combined-branch, Re+Rf only
    ecModel.rxns     = {'Ra';'Rb';'Rc';'Rd';'Re';'Rf';'Rg';'prot_pool_exchange'};
    ecModel.rxnNames = ecModel.rxns;
    ecModel.grRules  = {'';'';'';'';'';'';'';''};
    ecModel.mets     = {'prot_P1';'prot_P2';'prot_P3'};
    ecModel.S        = zeros(3,numel(ecModel.rxns));
    ecModel.S(1,ismember(ecModel.rxns,{'Ra','Rb'})) = -1;
    ecModel.S(2,ismember(ecModel.rxns,{'Rc','Rd'})) = -1;
    ecModel.S(3,ismember(ecModel.rxns,{'Re','Rf','Rg'})) = -1;
    ecModel.ub       = 1000*ones(numel(ecModel.rxns),1);
    ecModel.ub(strcmp(ecModel.rxns,'prot_pool_exchange')) = 100;

    ecModel.ec.enzymes = {'P1';'P2';'P3'};
    ecModel.ec.genes   = {'G1';'G2';'G3'};
    ecModel.ec.rxns    = {'Ra';'Rb';'Rc';'Rd';'Re';'Rf';'Rg'};
    ecModel.ec.kcat    = [1;1;2;2;3;3;3];
    ecModel.ec.source  = repmat({'manual'},7,1);
    ecModel.ec.rxnEnzMat = zeros(7,3);
    ecModel.ec.rxnEnzMat(1,1) = 1; % Ra -> P1
    ecModel.ec.rxnEnzMat(2,1) = 1; % Rb -> P1
    ecModel.ec.rxnEnzMat(3,2) = 1; % Rc -> P2
    ecModel.ec.rxnEnzMat(4,2) = 1; % Rd -> P2
    ecModel.ec.rxnEnzMat(5,3) = 1; % Re -> P3
    ecModel.ec.rxnEnzMat(6,3) = 1; % Rf -> P3
    ecModel.ec.rxnEnzMat(7,3) = 1; % Rg -> P3

    usageData.protID   = {'P1';'P2';'P3'};
    usageData.absUsage = [0;4;5];
    usageData.capUsage = [0;0.4;0.5];
    fluxes = zeros(numel(ecModel.rxns),1);
    fluxes(strcmp(ecModel.rxns,'Rc')) = 4;
    fluxes(strcmp(ecModel.rxns,'Re')) = 2;
    fluxes(strcmp(ecModel.rxns,'Rf')) = 3;
    usageData.fluxes = fluxes;

    report = reportEnzymeUsage(ecModel, usageData);
    top = report.topAbsUsage;

    % P1: fully inactive -- must not appear at all, not even as a placeholder.
    verifyEqual(testCase, sum(strcmp(top.protID,'P1')), 0)
    % P2 contributes 1 row (single-branch); P3 contributes 3 (a '===' header
    % row plus one detail row per active reaction, Re and Rf -- the combined
    % branch's pre-existing, unrelated behaviour for any enzyme with more
    % than one flux-carrying reaction).
    verifyEqual(testCase, height(top), 4)

    % P2: mixed, one active reaction -- reported via the single-branch,
    % attributed to Rc (not a placeholder, not Rd).
    p2 = strcmp(top.protID,'P2');
    verifyEqual(testCase, sum(p2), 1)
    verifyEqual(testCase, top.rxnID{p2}, 'Rc')
    verifyEqual(testCase, top.kcat(p2), 2)
    verifyEqual(testCase, top.absUsage(p2), 4)

    % P3: mixed, two active reactions out of three -- reported via the
    % combined-branch (header row + one detail row per active reaction),
    % split only across Re and Rf (not Rg).
    p3 = strcmp(top.protID,'P3');
    verifyEqual(testCase, sum(p3), 3)
    p3header = p3 & strcmp(top.rxnID,'===');
    p3detail = p3 & ~strcmp(top.rxnID,'===');
    verifyEqual(testCase, sum(p3header), 1)
    verifyEqual(testCase, top.absUsage(p3header), 5, 'AbsTol', 1e-9) % enzyme-level total
    verifyEqual(testCase, sort(top.rxnID(p3detail)), sort({'Re';'Rf'}))
    verifyEqual(testCase, sum(top.absUsage(p3detail)), 5, 'AbsTol', 1e-9) % detail rows split it
end


function testCalculateMWResidueMassHandling_tc0046(testCase)
    % Verifies calculateMW's residue-mass handling: the water constant is
    % 18.01528; ambiguous residues X and B are computed as the mean of their
    % possible standard residues rather than a fixed constant; residue
    % letters are matched case-insensitively; and a sequence with no
    % recognized residue returns NaN rather than just the water mass.
    verifyTrue(testCase, isnan(calculateMW('')))
    verifyTrue(testCase, isnan(calculateMW('123 ---')))
    % X: mean of the 20 standard residues (118.885) + water.
    verifyEqual(testCase, calculateMW('X'), 136.90028, 'AbsTol', 1e-9)
    % B: mean(D,N) = 114.595 + water.
    verifyEqual(testCase, calculateMW('B'), 132.61028, 'AbsTol', 1e-9)
    % Case-insensitive: all four letters count as 'A', not just the two
    % uppercase ones.
    verifyEqual(testCase, calculateMW('AaAa'), 302.33528, 'AbsTol', 1e-9)
    % The 20 standard residues once each, plus the water constant only.
    verifyEqual(testCase, calculateMW('ACDEFGHIKLMNPQRSTVWY'), 2395.71528, 'AbsTol', 1e-9)
end

function testApplyKcatConstraintsLightSkipsUnassignedIsozyme_tc0047(testCase)
    % In the light formulation, when one isozyme of a reaction has no kcat
    % assigned (kcat==0, i.e. an Inf MW/kcat) and another isozyme does,
    % applyKcatConstraints drops the isozyme with no usable kcat before
    % taking min() across isozymes, so the reaction's enzyme-usage cost is
    % set by the isozyme that actually has a kcat.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    lecModel = makeEcModel(model, true, adapter);
    lecModel = getECfromGEM(lecModel);
    lecModel = applyComplexData(lecModel, [], adapter, false);

    % R2's two isozymes: 001_R2 (complex G1+G2), 002_R2 (single G3, MW 30000).
    complexIdx = find(strcmp(lecModel.ec.rxns,'001_R2'));
    singleIdx  = find(strcmp(lecModel.ec.rxns,'002_R2'));
    lecModel.ec.kcat(complexIdx) = 0; % unassigned
    lecModel.ec.kcat(singleIdx)  = 7; % real kcat

    lecModel = applyKcatConstraints(lecModel);

    % Only the single-gene isozyme has a usable kcat, so its cost must be
    % the one written -- not the fabricated zero from the unassigned
    % complex.
    expected = -30000/7/3600;
    verifyEqual(testCase,full(lecModel.S(strcmp(lecModel.mets, 'prot_pool'),strcmp(lecModel.rxns, 'R2'))),expected,"AbsTol",10^-10)
end

function testApplyKcatConstraintsLightNoValidIsozymeUncosted_tc0048(testCase)
    % Companion to tc0047: when *every* isozyme of a reaction lacks a
    % usable kcat, the reaction is left unconstrained (S coefficient 0).
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    lecModel = makeEcModel(model, true, adapter);
    lecModel = getECfromGEM(lecModel);
    lecModel = applyComplexData(lecModel, [], adapter, false);

    lecModel = applyKcatConstraints(lecModel); % default kcat==0 everywhere

    verifyEqual(testCase,full(lecModel.S(strcmp(lecModel.mets, 'prot_pool'),strcmp(lecModel.rxns, 'R2'))),0,"AbsTol",10^-10)
end

function testCopyECtoGEMOverwriteNeverErasesWithEmptySource_tc0049(testCase)
    % With overwrite=true, an empty ec.eccodes source entry is never
    % copied, so a reaction with a real, populated eccodes annotation is
    % not erased just because the ec-structure's entry for the same
    % reaction happens to be empty.
    ecModel = struct();
    ecModel.rxns = {'R1';'R2';'R3'};
    ecModel.eccodes = {'1.1.1.1';'';'2.2.2.2'}; % R1, R3 already populated
    ecModel.ec = struct();
    ecModel.ec.rxns = {'R1';'R2';'R3'};
    ecModel.ec.eccodes = {'';'3.3.3.3';''}; % R1, R3 have no new info; R2 does

    result = applyECcodes(ecModel, 'overwrite', true);
    % R1's and R3's real annotations must survive an empty ec.eccodes source.
    verifyEqual(testCase,result.eccodes{1},'1.1.1.1')
    verifyEqual(testCase,result.eccodes{3},'2.2.2.2')
    % R2 had nothing before and gets the new, non-empty value.
    verifyEqual(testCase,result.eccodes{2},'3.3.3.3')
end

function testCopyECtoGEMOverwriteFalseStillFillsEmptyEntries_tc0050(testCase)
    % Sanity check that the overwrite=false path fills only empty entries.
    ecModel = struct();
    ecModel.rxns = {'R1';'R2'};
    ecModel.eccodes = {'1.1.1.1';''};
    ecModel.ec = struct();
    ecModel.ec.rxns = {'R1';'R2'};
    ecModel.ec.eccodes = {'9.9.9.9';'3.3.3.3'};

    result = applyECcodes(ecModel); % overwrite defaults to false
    verifyEqual(testCase,result.eccodes{1},'1.1.1.1') % untouched
    verifyEqual(testCase,result.eccodes{2},'3.3.3.3') % filled in
end

function testMakeEcModelSubSystemsMatchModelConvention_tc0051(testCase)
    % model.subSystems entries can be represented either as a bare char
    % ('Protein usage') or as a nested cell-array-of-cell-arrays (the
    % common case for a real GEM). Verifies that makeEcModel assigns
    % usage_prot_* and prot_pool_exchange a subSystems value matching
    % whichever convention the rest of the model uses.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    model.subSystems = repmat({{''}}, size(model.rxns));
    model.subSystems(strcmp(model.rxns,'R2')) = {{'Metabolism'}};

    ecModel = makeEcModel(model, false, adapter);

    isNested  = cellfun(@iscell, ecModel.subSystems);
    isCellStr = cellfun(@ischar, ecModel.subSystems);
    verifyTrue(testCase, all(isNested) || all(isCellStr), ...
        'ecModel.subSystems mixes bare chars with nested cells')

    usageIdx = find(startsWith(ecModel.rxns,'usage_prot_'));
    verifyGreaterThan(testCase, numel(usageIdx), 0)
    for i = 1:numel(usageIdx)
        verifyEqual(testCase, ecModel.subSystems{usageIdx(i)}, {'Protein usage'})
    end

    poolIdx = find(strcmp(ecModel.rxns,'prot_pool_exchange'));
    verifyEqual(testCase, ecModel.subSystems{poolIdx}, {'Protein usage'})
end

function testEcFVAIsozymeSplitReactionUsesExactDiagonalBound_tc0052(testCase)
    % For a canonical reaction split across isozyme variants that compete
    % for a shared limiting resource, ecFVA reads each canonical
    % reaction's bound only from its own group's solve (the "diagonal"),
    % rather than combining row-wise max/min values across every
    % canonical group's solve, which need not be jointly feasible.
    % R2's two isozymes (G1+G2 complex, G3 single) share one upstream
    % supply (R1, capped at 12, the only route to R2 since R3/R4 are
    % blocked); each isozyme can reach 12 alone, but never jointly past
    % 12, so maxFlux(R2) must be exactly 12.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();

    % Force all m1->m2 flux through R2's two isozymes.
    model.lb(strcmp(model.rxns,'R3')) = 0; model.ub(strcmp(model.rxns,'R3')) = 0;
    model.lb(strcmp(model.rxns,'R4')) = 0; model.ub(strcmp(model.rxns,'R4')) = 0;
    % Shared upstream supply, tightly capped: the two isozymes must
    % compete for it.
    model.lb(strcmp(model.rxns,'R1')) = 0; model.ub(strcmp(model.rxns,'R1')) = 12;
    % Forward-only: R2's reverse direction would let a futile
    % R2_EXP_1/R2_REV_EXP_1 cycle inflate R2_EXP_1's own flux with no net
    % mass-balance effect, unrelated to what this test is exercising.
    model.lb(strcmp(model.rxns,'R2')) = 0;

    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);
    % Generous kcat everywhere: the shared R1 supply must be the binding
    % constraint, not enzyme cost.
    ecModel.ec.kcat(:) = 1000;
    ecModel = applyKcatConstraints(ecModel);
    ecModel = setProtPoolSize(ecModel, [], [], [], adapter);
    ecModel.ub(strcmp(ecModel.rxns,'prot_pool_exchange')) = 1e6;

    % runParallel=false: exercises the plain-for-loop path directly and
    % keeps this test independent of whether Parallel Computing Toolbox
    % happens to be installed wherever it runs; ecFVA does not require it.
    [~, maxFlux] = ecFVA(ecModel, model, 'runParallel', false);
    r2 = strcmp(model.rxns, 'R2');
    verifyEqual(testCase, maxFlux(r2), 12, 'AbsTol', 1e-6)
end

function testSelectKcatValueMedianAndMeanCompute_tc0053(testCase)
    % criteria='median'/'mean' compute the aggregate of the matching
    % kcatList rows directly, and attribute model.ec.source to the first
    % matching row -- there is no single "winning" row for an aggregate
    % value, so this is an arbitrary but deterministic convention.
    model.ec.rxns   = {'r1'};
    model.ec.kcat   = 0;
    model.ec.source = {''};

    kcatList.rxns       = {'r1'; 'r1'; 'r1'};
    kcatList.kcats      = [1; 3; 5];
    kcatList.kcatSource = {'src_first'; 'src_middle'; 'src_last'};
    medianModel = assignKcatValues(model, kcatList, 'criteria', 'median');
    verifyEqual(testCase, medianModel.ec.kcat, 3)
    verifyEqual(testCase, medianModel.ec.source, {'src_first'})

    kcatList.kcats      = [2; 4; 6];
    kcatList.kcatSource = {'a'; 'b'; 'c'};
    meanModel = assignKcatValues(model, kcatList, 'criteria', 'mean');
    verifyEqual(testCase, meanModel.ec.kcat, 4)
    verifyEqual(testCase, meanModel.ec.source, {'a'})
end

function testApplyCustomKcatsModeAWritesSourceAndNotes_tc0054(testCase)
    % A mode-A customKcats row (reaction id only, no protein) writes
    % ec.source='custom' and appends ec.notes for every reaction it
    % matches, mirroring the mode-B/C branch just below it.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);

    % R3 already has a real, non-custom kcat, as it would after
    % selectKcatValue selected a BRENDA-derived value earlier in the
    % pipeline.
    r3 = strcmp(ecModel.ec.rxns, 'R3');
    ecModel.ec.kcat(r3) = 46.5;
    ecModel.ec.source{r3} = 'brenda';

    customKcats.proteins = {''};
    customKcats.kcat     = 999;
    customKcats.rxns     = {'R3'};
    customKcats.notes    = {'override'};

    test = applyCustomKcats(ecModel, customKcats, adapter);
    verifyEqual(testCase, test.ec.kcat(r3), 999)
    verifyEqual(testCase, test.ec.source(r3), {'custom'})
    verifyEqual(testCase, test.ec.notes(r3), {'override'})
end

function testDeprecatedAliasesWarnAndForward_tc0055(testCase)
    % Smoke test for the 7 GECKO4 renames (raven-gecko-parity naming
    % proposal): each pre-GECKO4 name now lives under
    % src/deprecated/ as a thin wrapper that warns with ID
    % 'GECKO:deprecatedName' and forwards to the new name. Checks both
    % that the warning fires and that the old name's result matches
    % calling the new name directly.
    %
    % buildGECKOdoc/updateGECKOdoc is intentionally excluded: the real
    % function rmdir's the actual GECKO root's doc/ folder (via
    % findGECKOroot, no override) and regenerates it with m2html, which
    % is destructive and slow to run as part of this suite. Its wrapper
    % follows the identical template as the other 7, verified below.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);

    % enzymeUsage -> getEnzymeUsage
    fluxes = zeros(numel(ecModel.rxns),1);
    lastwarn('','');
    usageOld = enzymeUsage(ecModel, fluxes);
    [~,warnId] = lastwarn();
    verifyEqual(testCase, warnId, 'GECKO:deprecatedName')
    usageNew = getEnzymeUsage(ecModel, fluxes);
    verifyEqual(testCase, usageOld, usageNew)

    % pfbaEnzymes -> getPfbaEnzymes
    ecModel = getECfromGEM(ecModel);
    ecModel.ec.kcat(:) = 10;
    ecModel.ec.source(:) = {'manual'};
    ecModel = applyKcatConstraints(ecModel);
    ecModel = setProtPoolSize(ecModel, 0.5, 0.5, 0.5, adapter);
    lastwarn('','');
    solOld = pfbaEnzymes(ecModel);
    [~,warnId] = lastwarn();
    verifyEqual(testCase, warnId, 'GECKO:deprecatedName')
    solNew = getPfbaEnzymes(ecModel);
    verifyEqual(testCase, solOld.objectiveValue, solNew.objectiveValue, 'RelTol', 1e-9)
    verifyEqual(testCase, solOld.enzymeUsage, solNew.enzymeUsage, 'RelTol', 1e-9)

    % selectKcatValue -> assignKcatValues
    kcModel = struct();
    kcModel.ec.rxns   = {'r1'};
    kcModel.ec.kcat   = 0;
    kcModel.ec.source = {''};
    kcatList = struct();
    kcatList.rxns       = {'r1'};
    kcatList.kcats      = 5;
    kcatList.kcatSource = {'src'};
    lastwarn('','');
    [kcOld, idxOld] = selectKcatValue(kcModel, kcatList);
    [~,warnId] = lastwarn();
    verifyEqual(testCase, warnId, 'GECKO:deprecatedName')
    [kcNew, idxNew] = assignKcatValues(kcModel, kcatList);
    verifyEqual(testCase, kcOld.ec.kcat, kcNew.ec.kcat)
    verifyEqual(testCase, idxOld, idxNew)

    % startGECKOproject -> createGECKOproject
    origDir = pwd;
    cleanupDir = onCleanup(@() cd(origDir));
    scratchOld = fullfile(tempname);
    mkdir(scratchOld);
    cleanupOld = onCleanup(@() rmdir(scratchOld, 's'));
    lastwarn('','');
    startGECKOproject('name', 'oldProj', 'path', scratchOld);
    [~,warnId] = lastwarn();
    verifyEqual(testCase, warnId, 'GECKO:deprecatedName')
    verifyTrue(testCase, isfolder(fullfile(scratchOld, 'oldProj')))
    cd(origDir)

    scratchNew = fullfile(tempname);
    mkdir(scratchNew);
    cleanupNew = onCleanup(@() rmdir(scratchNew, 's'));
    createGECKOproject('name', 'newProj', 'path', scratchNew);
    verifyTrue(testCase, isfolder(fullfile(scratchNew, 'newProj')))
    cd(origDir)

    % copyECtoGEM -> applyECcodes
    ecCopy = struct();
    ecCopy.rxns = {'R1';'R2'};
    ecCopy.eccodes = {'';''};
    ecCopy.ec = struct();
    ecCopy.ec.rxns = {'R1';'R2'};
    ecCopy.ec.eccodes = {'1.1.1.1';''};
    lastwarn('','');
    resultOld = copyECtoGEM(ecCopy);
    [~,warnId] = lastwarn();
    verifyEqual(testCase, warnId, 'GECKO:deprecatedName')
    resultNew = applyECcodes(ecCopy);
    verifyEqual(testCase, resultOld.eccodes, resultNew.eccodes)

    % addCarbonNum was removed; the error names computeCarbonWeights
    verifyError(testCase, @() addCarbonNum(getGeckoTestModel()), 'GECKO:removedFunction')
end

function testGetStandardKcatSubsystemValueIsMedianNotMean_tc0056(testCase)
    % A subsystem's kcat is the median of its reactions' real kcats, not
    % the arithmetic mean: R2's two isozymes (kcat 1 each) share subSystem
    % 'SubA' with R5 (kcat 100, deliberately an outlier). GPR-less R1 also
    % sits in SubA. The mean of [1,1,100] is 34; the median is 1 -- R1
    % must be assigned 1.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R2_EXP_1')) = 1;
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R2_EXP_2')) = 1;
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R5')) = 100;
    ecModel.ec.source(:) = {'manual'};

    ecModel.subSystems = repmat({{''}}, size(ecModel.rxns));
    ecModel.subSystems(strcmp(ecModel.rxns,'R1')) = {{'SubA'}};
    ecModel.subSystems(strcmp(ecModel.rxns,'R2_EXP_1')) = {{'SubA'}};
    ecModel.subSystems(strcmp(ecModel.rxns,'R2_EXP_2')) = {{'SubA'}};
    ecModel.subSystems(strcmp(ecModel.rxns,'R5')) = {{'SubA'}};

    ecModel = getStandardKcat(ecModel, 'modelAdapter', adapter, 'threshold', 3, 'fillZeroKcat', false);

    r1kcat = ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R1'));
    verifyEqual(testCase, r1kcat, 1)
end


function testGetStandardKcatSubsystemThresholdIgnoresUnsetKcats_tc0057(testCase)
    % A subsystem's eligibility for the threshold (subsystem-specific vs.
    % model-wide fallback) only counts reactions with a real, already-set
    % kcat: R2's two isozymes, one with kcat 100 and one still 0 (unset),
    % both sit in 'SubB', but only the 100 counts. With threshold 2, that
    % leaves 1 real kcat < 2, so GPR-less R1 (also in SubB) must fall back
    % to the model-wide standardKcat, not a value blending in the unset
    % zero.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R2_EXP_1')) = 100;
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R2_EXP_2')) = 0;
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R5')) = 999;
    ecModel.ec.source(:) = {'manual'};

    ecModel.subSystems = repmat({{''}}, size(ecModel.rxns));
    ecModel.subSystems(strcmp(ecModel.rxns,'R1')) = {{'SubB'}};
    ecModel.subSystems(strcmp(ecModel.rxns,'R2_EXP_1')) = {{'SubB'}};
    ecModel.subSystems(strcmp(ecModel.rxns,'R2_EXP_2')) = {{'SubB'}};
    ecModel.subSystems(strcmp(ecModel.rxns,'R5')) = {{'SubC'}};

    [ecModel, ~, ~, standardKcat] = getStandardKcat(ecModel, 'modelAdapter', adapter, 'threshold', 2, 'fillZeroKcat', false);

    r1kcat = ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R1'));
    verifyEqual(testCase, r1kcat, standardKcat)
    verifyEqual(testCase, standardKcat, 549.5)
end


function testModelAdapterManagerGECKO4NoticeShownOncePerSession_tc0058(testCase)
    % ModelAdapterManager.getAdapter prints the GECKO 4
    % backward-compatibility notice on its first call in a session, and
    % stays silent (guarded by a persistent flag) on later calls.
    geckoPath = findGECKOroot;
    adapterPath = fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m');
    clear ModelAdapterManager

    firstOutput = evalc('ModelAdapterManager.getAdapter(adapterPath);');
    verifyTrue(testCase, contains(firstOutput, 'GECKO 4'))
    verifyTrue(testCase, contains(firstOutput, ...
        'https://gecko-docs.readthedocs.io/en/latest/gecko3-to-gecko4.html'))

    secondOutput = evalc('ModelAdapterManager.getAdapter(adapterPath);');
    verifyEmpty(testCase, secondOutput)
end

function testGECKOInstallerIsOlderVersion_tc0059(testCase)
    % Versions compare from major down to the first number that differs;
    % a pre-release ranks before its release, and two pre-releases by type
    % and number (see tc0990).
    older = @GECKOInstaller.isOlderVersion;
    verifyTrue(testCase, older('3.2.5', '3.2.6'))
    verifyTrue(testCase, older('3.2.6', '4.0.0'))
    verifyTrue(testCase, older('2.9.3', '3.0.0b1'))
    verifyTrue(testCase, older('4.0.0b1', '4.0.0'))
    verifyFalse(testCase, older('4.0.0b1', '3.2.6'))
    verifyFalse(testCase, older('3.0.0b1', '2.9.1'))
    verifyFalse(testCase, older('3.2.6', '3.2.6'))
    verifyFalse(testCase, older('4.0.0', '4.0.0b1'))
    verifyTrue(testCase, older('4.0.0b1', '4.0.0b2'))
end

function testGECKOInstallerIgnoresRavenPrerelease_tc0284(testCase)
    % The pre-release suffix of the installed RAVEN is ignored when it is
    % compared with the minimum RAVEN version.
    older = @(ver, minVer) GECKOInstaller.isOlderVersion( ...
        GECKOInstaller.releaseOf(ver), minVer);
    verifyEqual(testCase, GECKOInstaller.releaseOf('3.0.0b2'), '3.0.0')
    verifyEqual(testCase, GECKOInstaller.releaseOf('3.1'), '3.1.0')
    verifyFalse(testCase, older('3.0.0b1', '3.0.0'))
    verifyFalse(testCase, older('3.0.0b2', '3.0.0'))
    verifyFalse(testCase, older('3.0.0', '3.0.0'))
    verifyFalse(testCase, older('3.2.1', '3.0.0'))
    verifyTrue(testCase, older('2.9.9', '3.0.0'))
    verifyTrue(testCase, older('2.10.0b3', '3.0.0'))
end

function testEcFSEOFSelectsTargetsByCorrelation_tc0100(testCase)
    % Verifies ecFSEOF classifies a reaction as a target when the absolute
    % flux correlates with the enforced production flux (default
    % corrThreshold 0.9), as RAVEN's FSEOF does, and does not cut the list to
    % the top quartile by slope. With R3 enforced, the flux of R5 falls as
    % the shared enzyme pool goes to R3, and R3 itself follows the enforced
    % flux; both are targets, the ones without a gene rule are not.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    model.geneShortNames = model.genes;
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R2_EXP_1')) = 50;
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R2_EXP_2')) = 10;
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R2_REV_EXP_1')) = 50;
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R2_REV_EXP_2')) = 10;
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R3')) = 20;
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R5')) = 100;
    ecModel.ec.source(:) = {'manual'};
    ecModel = applyKcatConstraints(ecModel);
    ecModel = setProtPoolSize(ecModel, [], [], [], adapter);
    adapter.params.bioRxn = 'R5';

    fseof = ecFSEOF(ecModel, 'R3', 'S1', 'nSteps', 6, 'modelAdapter', adapter);
    targets = sort([fseof.rxnTargets(:,1); fseof.transportTargets(:,1)]);
    verifyEqual(testCase, targets, {'R3';'R5'})
    verifyEqual(testCase, numel(fseof.alpha), 6)

    % The slope column is the absolute regression slope, highest score first
    verifyTrue(testCase, all(cell2mat(fseof.rxnTargets(:,3)) > 0))

    % The default corrThreshold is 0.9
    sameAsDefault = ecFSEOF(ecModel, 'R3', 'S1', 'nSteps', 6, 'modelAdapter', adapter, 'corrThreshold', 0.9);
    verifyEqual(testCase, sameAsDefault.rxnTargets, fseof.rxnTargets)

    % A model without short gene names leaves the names empty
    unnamed = ecFSEOF(rmfield(ecModel, 'geneShortNames'), 'R3', 'S1', 'nSteps', 6, 'modelAdapter', adapter);
    verifyEqual(testCase, unnamed.geneTargets(:,1), fseof.geneTargets(:,1))
    verifyTrue(testCase, all(cellfun(@isempty, unnamed.geneTargets(:,2))))

    % The correlation of a reaction cannot exceed 1: a threshold above 1 gives no targets
    none = ecFSEOF(ecModel, 'R3', 'S1', 'nSteps', 6, 'modelAdapter', adapter, 'corrThreshold', 1.5);
    verifyEmpty(testCase, none.rxnTargets)
    verifyEmpty(testCase, none.transportTargets)
    verifyEmpty(testCase, none.geneTargets)
end

function testEcFSEOFGeneTargetsComeFromReportedReactions_tc0236(testCase)
    % The usage reactions of the enzymes are not reported, and they do not enter
    % the gene targets either: the slope of a gene whose rule is the only gene of
    % a reported reaction is the slope of that reaction.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    model.geneShortNames = model.genes;
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R2_EXP_1')) = 50;
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R2_EXP_2')) = 10;
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R2_REV_EXP_1')) = 50;
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R2_REV_EXP_2')) = 10;
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R3')) = 20;
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R5')) = 100;
    ecModel.ec.source(:) = {'manual'};
    ecModel = applyKcatConstraints(ecModel);
    ecModel = setProtPoolSize(ecModel, [], [], [], adapter);
    adapter.params.bioRxn = 'R5';

    fseof = ecFSEOF(ecModel, 'R3', 'S1', 'nSteps', 6, 'modelAdapter', adapter);
    verifyNotEmpty(testCase, fseof.geneTargets)
    for i = 1:size(fseof.geneTargets,1)
        rxnRow = strcmp(fseof.rxnTargets(:,4), fseof.geneTargets{i,1});
        verifyEqual(testCase, sum(rxnRow), 1)
        verifyEqual(testCase, fseof.geneTargets{i,3}, fseof.rxnTargets{rxnRow,3}, 'AbsTol', 1e-9)
    end
end


function testKcatsFromDLKcatViaDefault_tc0701(testCase)
    % The default 'via' reads data/DLKcat.tsv when it exists and goes to
    % OpenKineticsPredictor otherwise. No key is set, so the OKP way ends in
    % the key resolution, before any request is made.
    oldEnv = getenv('OKP_API_KEY');
    cleanupEnv = onCleanup(@() setenv('OKP_API_KEY', oldEnv));
    setenv('OKP_API_KEY', '');
    [ecModel, adapter, project] = buildScratchProject();
    cleanupDir = onCleanup(@() rmdir(project, 's'));

    [kcatList, done] = kcatsFromDLKcat(ecModel, 'save', false, 'modelAdapter', adapter);
    verifyTrue(testCase, done)
    verifyTrue(testCase, isstruct(kcatList))

    delete(fullfile(project, 'data', 'DLKcat.tsv'))
    try
        kcatsFromDLKcat(ecModel, 'save', false, 'modelAdapter', adapter);
        err = [];
    catch err
    end
    verifyNotEmpty(testCase, err)
    verifySubstring(testCase, err.message, 'OpenKineticsPredictor API key')
    verifyNotEqual(testCase, err.identifier, 'kcatsFromDLKcat:noDocker')

    verifyError(testCase, @() kcatsFromDLKcat(ecModel, 'via', 'file', 'save', false, ...
        'modelAdapter', adapter), 'kcatsFromDLKcat:noOutput')
    verifyError(testCase, @() kcatsFromDLKcat(ecModel, 'run', true, 'via', 'okp', ...
        'modelAdapter', adapter), 'kcatsFromDLKcat:arguments')
    % An ecRxns that is given but selects nothing is an error; leaving it out
    % predicts for all reactions.
    verifyError(testCase, @() kcatsFromDLKcat(ecModel, 'via', 'okp', 'ecRxns', [], ...
        'save', false, 'modelAdapter', adapter), 'kcatsFromDLKcat:ecRxns')
    verifyError(testCase, @() kcatsFromDLKcat(ecModel, 'via', 'okp', 'ecRxns', {'nope'}, ...
        'save', false, 'modelAdapter', adapter), 'kcatsFromDLKcat:ecRxns')
end


function testUpdateKcatSourcesDLKcatNeedsKey_tc0702(testCase)
    % gecko_classic needs the dlkcat source. Without data/DLKcat.tsv and
    % without an OKP key the dlkcat row fails with the key message, not a
    % Docker message.
    oldEnv = getenv('OKP_API_KEY');
    cleanupEnv = onCleanup(@() setenv('OKP_API_KEY', oldEnv));
    setenv('OKP_API_KEY', '');
    [ecModel, adapter, project] = buildScratchProject();
    cleanupDir = onCleanup(@() rmdir(project, 's'));
    delete(fullfile(project, 'data', 'DLKcat.tsv'))
    adapter.params.kcat_assignment = struct('preset', 'gecko_classic');

    report = updateKcatSources(ecModel, 'modelAdapter', adapter);
    row = strcmp(report.source, 'dlkcat');
    verifyEqual(testCase, sum(row), 1)
    verifyEqual(testCase, report.status{row}, 'failed')
    verifySubstring(testCase, report.note{row}, 'OpenKineticsPredictor API key')
    verifyFalse(testCase, contains(report.note{row}, 'Docker'))
end


function testDeprecationWarnings_tc0703(testCase)
    % The deprecated function, name and option warn, and updateProtPool
    % still refuses an ecModel of GECKO 3.2 or later.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM','TestGEMAdapter.m'));
    ecModel = makeEcModel(getGeckoTestModel(), false, adapter);
    usage = find(startsWith(ecModel.rxns, 'usage_prot_'), 1);
    ecModel.ub(usage) = 0.5; % a protein with a measured concentration
    verifyNotEmpty(testCase, full(ecModel.S(strcmp(ecModel.mets, 'prot_pool'), usage)))
    lastwarn('', '');
    try
        updateProtPool(ecModel, 'modelAdapter', adapter);
        err = [];
    catch err
    end
    [~, warnId] = lastwarn();
    verifyEqual(testCase, warnId, 'GECKO:deprecatedFunction')
    verifyNotEmpty(testCase, err)
    verifySubstring(testCase, err.message, 'setProtPoolSize')

    fuzzyList.rxns        = {'R1'};
    fuzzyList.kcats       = 5;
    fuzzyList.genes       = {{}};
    fuzzyList.substrates  = {{}};
    fuzzyList.eccodes     = {'1.1.1.1'};
    fuzzyList.wildcardLvl = 0;
    fuzzyList.origin      = 1;
    fuzzyList.source      = 'brenda';
    dlkcatList.rxns       = {'R1'};
    dlkcatList.kcats      = 50;
    dlkcatList.genes      = {'G1'};
    dlkcatList.substrates = {'m1'};
    dlkcatList.source     = 'DLKcat';
    lastwarn('', '');
    mergeDLKcatAndFuzzyKcats(dlkcatList, fuzzyList);
    [~, warnId] = lastwarn();
    verifyEqual(testCase, warnId, 'GECKO:deprecatedName')

    origDir = pwd;
    cleanupDir = onCleanup(@() cd(origDir));
    root = tempname; mkdir(root);
    cleanupRoot = onCleanup(@() rmdir(root, 's'));
    lastwarn('', '');
    createGECKOproject('name', 'classProj', 'path', root, 'adapterFormat', 'class');
    cd(origDir)
    [~, warnId] = lastwarn();
    verifyEqual(testCase, warnId, 'GECKO:deprecatedOption')
    verifyTrue(testCase, isfile(fullfile(root, 'classProj', 'classProjAdapter.m')))
end


function testCreateGECKOprojectGitignore_tc0704(testCase)
    % A new project ignores the OpenKineticsPredictor API key file.
    origDir = pwd;
    cleanupDir = onCleanup(@() cd(origDir));
    root = tempname; mkdir(root);
    cleanupRoot = onCleanup(@() rmdir(root, 's'));
    createGECKOproject('name', 'gitignoreProj', 'path', root);
    cd(origDir)
    file = fullfile(root, 'gitignoreProj', '.gitignore');
    verifyTrue(testCase, isfile(file))
    verifyEqual(testCase, strtrim(fileread(file)), 'data/okpApiKey.txt')
end


function testGetComplexDataWithoutTaxonomicID_tc0705(testCase)
    % Without a taxonomicID, getComplexData warns and returns an empty
    % complexInfo with the fields of a downloaded one.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM','TestGEMAdapter.m'));
    adapter.params.complex.taxonomicID = [];
    complexInfo = verifyWarning(testCase, @() getComplexData('modelAdapter', adapter), ...
        'getComplexData:noTaxonomicID');
    verifyEmpty(testCase, complexInfo)
    verifyEqual(testCase, fieldnames(complexInfo), ...
        {'complexID';'name';'species';'geneName';'protID';'stochiometry';'defined'})
end

function testEcFSEOFWithoutRangeErrors_tc0706(testCase)
    % When the top of the scan (90% of the maximum production) is not above
    % the production at maximum growth, there is no range to scan and
    % ecFSEOF raises ecFSEOF:noRange: a blocked target, and a target whose
    % production at maximum growth is above the top.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM','TestGEMAdapter.m'));
    model = getGeckoTestModel();
    model.geneShortNames = model.genes;
    model.ub(strcmp(model.rxns, 'R3')) = 0;
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);
    ecModel.ec.kcat(:) = 10;
    ecModel.ec.source(:) = {'manual'};
    ecModel = applyKcatConstraints(ecModel);
    ecModel = setProtPoolSize(ecModel, [], [], [], adapter);
    adapter.params.bioRxn = 'R5';
    verifyError(testCase, @() ecFSEOF(ecModel, 'R3', 'S1', 'nSteps', 6, 'modelAdapter', adapter), ...
        'ecFSEOF:noRange')
    % The biomass reaction as target: its flux at maximum growth is above 90%
    % of its maximum, so the scan would go down
    verifyError(testCase, @() ecFSEOF(ecModel, 'R5', 'S1', 'nSteps', 6, 'modelAdapter', adapter), ...
        'ecFSEOF:noRange')
end


function testRelaxProteomicsGreedyLastIteration_tc0707(testCase)
    % A relaxation that reaches the target with the last allowed iteration
    % converges instead of raising. With no relaxation allowed, a model that
    % already reaches the target converges.
    ecModel = fixtureForRelaxProteomicsGreedy();
    result = relaxProteomicsGreedy(ecModel, 'minimalGrowth', 50, 'maxIterations', 1);
    verifyTrue(testCase, result.converged)
    verifyEqual(testCase, fieldnames(result.relaxed), {'P5'})
    verifyEqual(testCase, result.finalGrowth, 90, 'AbsTol', 1e-9)
    result = relaxProteomicsGreedy(ecModel, 'minimalGrowth', 5, 'maxIterations', 0);
    verifyTrue(testCase, result.converged)
end


function testRelaxProteomicsGreedyReturnsModel_tc0708(testCase)
    % The relaxed model is the second output: P5 is back at the default
    % upper bound, P4 keeps its bound, and the model grows at 90.
    ecModel = fixtureForRelaxProteomicsGreedy();
    [~, relaxedModel] = relaxProteomicsGreedy(ecModel, 'minimalGrowth', 50);
    verifyEqual(testCase, relaxedModel.ub(strcmp(relaxedModel.rxns, 'usage_prot_P5')), 1000)
    verifyEqual(testCase, relaxedModel.ub(strcmp(relaxedModel.rxns, 'usage_prot_P4')), 5)
    sol = solveLP(relaxedModel);
    verifyEqual(testCase, sol.f, 90, 'AbsTol', 1e-9)
    [~, sameModel] = relaxProteomicsGreedy(ecModel, 'minimalGrowth', 5);
    verifyEqual(testCase, sameModel.ub, ecModel.ub)
end

function testEvotuneWithoutDataErrors_tc0709(testCase)
    % Without flux data and maximum growth data there is nothing to tune
    % against: screenKcatLeverage and cmaesKcatTuning raise evotune:noData.
    [ecModel, adapter, project] = buildScratchProject();
    cleanupDir = onCleanup(@() rmdir(project, 's'));
    experimentData = struct('fluxData', [], 'maxGrowth', [], 'zeroFlux', {{}});
    verifyError(testCase, @() screenKcatLeverage(ecModel, 'modelAdapter', adapter, ...
        'experimentData', experimentData), 'evotune:noData')
    verifyError(testCase, @() cmaesKcatTuning(ecModel, 'modelAdapter', adapter, ...
        'experimentData', experimentData), 'evotune:noData')
    % The test project has no evotune files, so the loaded data is empty too
    verifyError(testCase, @() screenKcatLeverage(ecModel, 'modelAdapter', adapter), 'evotune:noData')
end

function testSigmaFitterZeroGrowthErrors_tc0710(testCase)
    % A target growth rate of 0 has no relative error to minimise.
    ecModel = fixtureForRelaxProteomicsGreedy();
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM','TestGEMAdapter.m'));
    verifyError(testCase, @() sigmaFitter(ecModel, 'growthRate', 0, 'makePlot', false, ...
        'modelAdapter', adapter), 'sigmaFitter:growthRate')
end

function testLoadConventionalGEMFilename_tc0711(testCase)
    % The filename option keeps an .xml or .yml extension and appends .xml
    % to any other name; a convGEM with another extension raises an error.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM','TestGEMAdapter.m'));
    project = tempname;
    cleanupDir = onCleanup(@() rmdir(project, 's'));
    mkdir(fullfile(project, 'models'));
    copyfile(adapter.params.convGEM, fullfile(project, 'models', 'testModel.xml'));
    adapter.params.path = project;
    [~, fromName] = evalc('loadConventionalGEM(''filename'', ''testModel'', ''modelAdapter'', adapter);');
    [~, fromXml] = evalc('loadConventionalGEM(''filename'', ''testModel.xml'', ''modelAdapter'', adapter);');
    verifyEqual(testCase, fromXml, fromName)
    writeYAMLmodel(fromName, fullfile(project, 'models', 'testModel.yml'));
    [~, fromYml] = evalc('loadConventionalGEM(''filename'', ''testModel.yml'', ''modelAdapter'', adapter);');
    verifyEqual(testCase, fromYml.rxns, fromName.rxns)
    adapter.params.convGEM = fullfile(project, 'models', 'testModel.mat');
    verifyError(testCase, @() loadConventionalGEM('modelAdapter', adapter), ...
        'loadConventionalGEM:extension')
end


function testGetConcControlCoeffsInfeasibleErrors_tc0712(testCase)
    % An infeasible model raises an error instead of returning coefficients.
    ecModel = fixtureForRelaxProteomicsGreedy();
    ecModel.lb(strcmp(ecModel.rxns, 'R5')) = 1000;
    verifyError(testCase, @() getConcControlCoeffs(ecModel), 'getConcControlCoeffs:infeasible')
end


function testFlexibilizeEnzConcsInfeasibleWarns_tc0713(testCase)
    % An infeasible input model gives a warning and an empty result.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM','TestGEMAdapter.m'));
    adapter.params.bioRxn = 'R5';
    ecModel = fixtureForRelaxProteomicsGreedy();
    ecModel.lb(strcmp(ecModel.rxns, 'R5')) = 1000;
    [~, flexEnz] = verifyWarning(testCase, @() flexibilizeEnzConcs(ecModel, 'expGrowth', 80, ...
        'modelAdapter', adapter, 'verbose', false), 'flexibilizeEnzConcs:infeasible');
    verifyEmpty(testCase, flexEnz.uniprotIDs)
    verifyEmpty(testCase, flexEnz.flexConcs)
end

function testKcatDecisionsFileHeader_tc0714(testCase)
    % The decisions file has the snake_case column names that geckopy
    % writes; the returned table keeps the camelCase names.
    [ecModel, adapter, project] = buildScratchProject();
    cleanupDir = onCleanup(@() rmdir(project, 's'));
    delete(fullfile(project, 'data', 'customKcats.tsv'));
    % The project has no kcat source file, so there is no standard kcat to assign.
    adapter.params.kcat_assignment = struct('standard', false);
    [~, decisions] = evalc('collectKcats(ecModel, ''modelAdapter'', adapter);');
    verifyEqual(testCase, decisions.Properties.VariableNames, ...
        {'ecRxn','stage','source','kcat','candidates','spreadLog10','sdLog10'})
    lines = readlines(fullfile(project, 'output', [char(ecModel.id) '_kcatDecisions.tsv']));
    verifyEqual(testCase, char(lines(1)), ...
        sprintf('ec_rxn\tstage\tsource\tkcat\tcandidates\tspread_log10\tsd_log10'))
end

function testRelaxEnzConcs_tc0715(testCase)
    % relaxEnzConcs raises P5, the only binding enzyme, by the least fold
    % that reaches the target: 0.72 growth per mg/gDCW gives 50/0.72 =
    % 69.44 for a growth of 50. Above the growth of 90 that the protein pool
    % allows, the pool is raised as well. geckopy's relax_enz_concs gives the
    % same bounds on this model.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM','TestGEMAdapter.m'));
    ecModel = fixtureForRelaxProteomicsGreedy();
    usageP5 = strcmp(ecModel.rxns, 'usage_prot_P5');
    pool = strcmp(ecModel.rxns, 'prot_pool_exchange');

    [~, relaxed, flexEnz] = evalc('relaxEnzConcs(ecModel, ''expGrowth'', 50, ''bioRxn'', ''R5'', ''modelAdapter'', adapter)');
    verifyEqual(testCase, relaxed.ub(usageP5), 50/0.72, 'RelTol', 1e-6)
    verifyEqual(testCase, relaxed.ub(pool), ecModel.ub(pool))
    verifyEqual(testCase, relaxed.ub(strcmp(ecModel.rxns, 'usage_prot_P4')), 5)
    verifyEqual(testCase, flexEnz.uniprotIDs, {'P5'})
    verifyEqual(testCase, flexEnz.oldConcs, 10)
    verifyEqual(testCase, flexEnz.ratioIncr, 5/0.72, 'RelTol', 1e-6)
    verifyEqual(testCase, flexEnz.frequence, 1)
    sol = solveLP(relaxed);
    verifyEqual(testCase, sol.f, 50, 'RelTol', 1e-6)

    [~, relaxed, flexEnz] = evalc('relaxEnzConcs(ecModel, ''expGrowth'', 100, ''bioRxn'', ''R5'', ''modelAdapter'', adapter)');
    verifyEqual(testCase, relaxed.ub(usageP5), 100/0.72, 'RelTol', 1e-6)
    verifyEqual(testCase, relaxed.ub(pool), 125*100/90, 'RelTol', 1e-6)
    verifyEqual(testCase, sort(flexEnz.uniprotIDs), {'P5';'prot_pool'})
    sol = solveLP(relaxed);
    verifyEqual(testCase, sol.f, 100, 'RelTol', 1e-6)

    % A target the model already reaches relaxes nothing
    [~, same, flexEnz] = evalc('relaxEnzConcs(ecModel, ''expGrowth'', 5, ''bioRxn'', ''R5'', ''modelAdapter'', adapter)');
    verifyEmpty(testCase, flexEnz.uniprotIDs)
    verifyEqual(testCase, same.ub, ecModel.ub)

    % A target that no protein relaxation reaches is an error
    blocked = ecModel;
    blocked.ub(strcmp(blocked.rxns, 'S1')) = 0;
    blocked.lb(strcmp(blocked.rxns, 'S1')) = 0;
    verifyError(testCase, @() relaxEnzConcs(blocked, 'expGrowth', 50, 'bioRxn', 'R5', ...
        'modelAdapter', adapter), 'relaxEnzConcs:infeasible')
    verifyError(testCase, @() relaxEnzConcs(ecModel, 'expGrowth', 50, 'bioRxn', 'R5', ...
        'weight', 'max', 'modelAdapter', adapter), 'relaxEnzConcs:arguments')
end

function testConstrainEnzConcsRestrictTo_tc0716(testCase)
    % restrictTo processes only the listed enzymes; the usage reactions of
    % the others keep their bounds, and an unknown ID is ignored.
    ecModel = fixtureForRelaxProteomicsGreedy();
    usageP4 = strcmp(ecModel.rxns, 'usage_prot_P4');
    usageP5 = strcmp(ecModel.rxns, 'usage_prot_P5');
    ecModel.ec.concs(strcmp(ecModel.ec.enzymes, 'P4')) = 7;
    ecModel.ec.concs(strcmp(ecModel.ec.enzymes, 'P5')) = 20;
    restricted = constrainEnzConcs(ecModel, 'restrictTo', {'P5', 'unknown'});
    verifyEqual(testCase, restricted.ub(usageP5), 20)
    verifyEqual(testCase, restricted.ub(usageP4), 5)
    released = constrainEnzConcs(ecModel, 'removeConstraints', true, 'restrictTo', {'P4'});
    verifyEqual(testCase, released.ub(usageP4), 1000)
    verifyEqual(testCase, released.ub(usageP5), 10)
end


function testFlexibilizeEnzConcsKeepsHigherBound_tc0717(testCase)
    % An upper bound above the next relaxation step is kept: with P5 raised
    % to 50 and one iteration allowed, P5 stays at 50 instead of being set to
    % 10*(1+2) = 30.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM','TestGEMAdapter.m'));
    adapter.params.bioRxn = 'R5';
    ecModel = fixtureForRelaxProteomicsGreedy();
    usageP5 = strcmp(ecModel.rxns, 'usage_prot_P5');
    ecModel.ub(usageP5) = 50;
    [~, flexModel, flexEnz] = evalc(['flexibilizeEnzConcs(ecModel, ''expGrowth'', 80, ''iterPerEnzyme'', 1, ' ...
        '''modelAdapter'', adapter, ''verbose'', false)']);
    verifyEqual(testCase, flexModel.ub(usageP5), 50)
    verifyEqual(testCase, flexEnz.uniprotIDs, {'P5'})
    verifyEqual(testCase, flexEnz.flexConcs, 50)
end


function testGetConcControlCoeffsShadowPrice_tc0718(testCase)
    % Both methods give P5, the only binding enzyme, a coefficient of 0.72
    % (growth per mg/gDCW) and do not evaluate P4, whose usage is 0.
    ecModel = fixtureForRelaxProteomicsGreedy();
    proteins = {'P5';'P4'};
    [enz, coeffs] = getConcControlCoeffs(ecModel, 'proteins', proteins);
    verifyEqual(testCase, enz, [true; false])
    verifyEqual(testCase, coeffs, [0.72; 0], 'AbsTol', 1e-9)
    [enz, coeffs] = getConcControlCoeffs(ecModel, 'proteins', proteins, 'method', 'shadow_price');
    verifyEqual(testCase, enz, [true; false])
    verifyEqual(testCase, coeffs, [0.72; 0], 'AbsTol', 1e-9)
    verifyError(testCase, @() getConcControlCoeffs(ecModel, 'method', 'dual'), ...
        'getConcControlCoeffs:method')
end

function testResolveTunableContextFirstGroupWins_tc0719(testCase)
    % A source label listed in two groups takes the prior width of the
    % first group, as in geckopy.
    model.ec.rxns = {'R1'; 'R2'};
    model.ec.kcat = [1; 2];
    model.ec.source = {'brenda (wc=0, origin=1)'; 'custom'};
    params.kcatSources = {'brenda', 'custom', 'brenda'};
    params.kcatGroups = {'first', 'custom', 'second'};
    params.sigma0logSource = [0.2; 0.1; 0.4];
    params.sigma0logDefault = 1;
    params.tieIsozymes = false;
    [~, ~, ~, groups, sigma0log] = resolveTunableContext(model, params, []);
    verifyEqual(testCase, groups, {'first'; 'custom'})
    verifyEqual(testCase, sigma0log, [0.2; 0.1])
end

function testSetProtPoolSizeWithoutPoolErrors_tc0720(testCase)
    % A model without prot_pool_exchange cannot get a protein pool size.
    model = getGeckoTestModel();
    verifyError(testCase, @() setProtPoolSize(model, 0.5, 0.5, 0.5), ...
        'setProtPoolSize:noPoolExchange')
end

function testKcatSourcesTableMergesWithPreset_tc0721(testCase)
    % A [kcat_sources.<name>] table overrides only the keys it sets: the
    % preset's other settings for that source stay.
    params.kcat_assignment = struct('preset', 'brenda_ec_tree');
    params.kcat_sources.ec_tree = struct('min_n', 3);
    params.kcat_sources.brenda = struct('aggregation', 'max');
    config = kcatAssignmentConfig(params);
    verifyEqual(testCase, config.sources.ec_tree.k, 5)
    verifyEqual(testCase, config.sources.ec_tree.min_n, 3)
    verifyEqual(testCase, config.sources.brenda.aggregation, 'max')
end

function testOkpSourceGroupDefault_tc0723(testCase)
    % The okp source group of the presets is KinForm-H, unless the project
    % sets [kcat_sources.okp] method.
    config = kcatAssignmentConfig(struct('kcat_assignment', struct('preset', 'okp')));
    verifyEqual(testCase, config.okpMethod, {'KinForm-H'})
    verifyTrue(testCase, any(strcmp(config.stages(end).files, 'okp_kinform_h')))
    params.kcat_assignment = struct('preset', 'okp');
    params.kcat_sources.okp = struct('method', 'UniKP');
    config = kcatAssignmentConfig(params);
    verifyEqual(testCase, config.okpMethod, {'UniKP'})
    verifyTrue(testCase, any(strcmp(config.stages(end).files, 'okp_unikp')))
end

function testDeprecatedDLKcatFunctions_tc0724(testCase)
    % readDLKcatOutput warns and reads a DLKcat output file through
    % kcatsFromDLKcat; runDLKcat and writeDLKcatInput warn and raise an
    % error that names kcatsFromDLKcat, also when an output is taken.
    [ecModel, adapter, project] = buildScratchProject();
    cleanupDir = onCleanup(@() rmdir(project, 's'));
    outFile = fullfile(project, 'output.tsv');
    fid = fopen(outFile, 'w');
    fprintf(fid, 'rxns\tgenes\tsubstrates\tsmiles\tsequence\tkcat\n');
    fprintf(fid, 'R2_EXP_1\tG1\tm1\tsmiles\tseq\t12.5\n');
    fclose(fid);
    kcatList = verifyWarning(testCase, @() readDLKcatOutput(ecModel, 'outFile', outFile, ...
        'modelAdapter', adapter), 'GECKO:deprecatedFunction');
    verifyEqual(testCase, kcatList.rxns, {'R2_EXP_1'})
    verifyEqual(testCase, kcatList.kcats, 12.5)
    state = warning('off', 'GECKO:deprecatedFunction');
    % The strict option of earlier versions is accepted and ignored
    kcatList = verifyWarning(testCase, @() readDLKcatOutput(ecModel, 'outFile', outFile, ...
        'modelAdapter', adapter, 'strict', true), 'GECKO:deprecatedOption');
    verifyEqual(testCase, kcatList.rxns, {'R2_EXP_1'})
    restore = onCleanup(@() warning(state));
    verifyError(testCase, @() runDLKcat('modelAdapter', adapter), 'GECKO:deprecatedFunction')
    verifyError(testCase, @() writeDLKcatInput(ecModel, 'modelAdapter', adapter), 'GECKO:deprecatedFunction')
    % A caller that takes an output gets the same error
    try
        written = writeDLKcatInput(ecModel, 'modelAdapter', adapter); %#ok<NASGU>
        err = [];
    catch err
    end
    verifyEqual(testCase, err.identifier, 'GECKO:deprecatedFunction')
end

function testLegacyCustomKcats_tc0725(testCase)
    % applyCustomKcats warns that it is deprecated. collectKcats does not
    % read data/customKcats.tsv: without data/kcats/custom.tsv it raises an
    % error that names convertCustomKcats, and after the conversion it uses
    % the converted custom kcats.
    [ecModel, adapter, project] = buildScratchProject();
    cleanupDir = onCleanup(@() rmdir(project, 's'));
    verifyWarning(testCase, @() applyCustomKcats(ecModel, 'modelAdapter', adapter), ...
        'GECKO:deprecatedFunction');
    try
        evalc('collectKcats(ecModel, ''modelAdapter'', adapter, ''writeReport'', false);');
        err = [];
    catch err
    end
    verifyNotEmpty(testCase, err)
    verifyEqual(testCase, err.identifier, 'collectKcats:legacyCustomKcats')
    verifySubstring(testCase, err.message, 'convertCustomKcats')
    evalc('convertCustomKcats(ecModel, ''modelAdapter'', adapter);');
    [~, decisions] = evalc('collectKcats(ecModel, ''modelAdapter'', adapter, ''writeReport'', false);');
    verifyTrue(testCase, any(strcmp(decisions.source, 'custom')))
end

function testRelaxProteomicsGreedyLastIterationUsesUpCandidates_tc0726(testCase)
    % When no bound limits growth after the last allowed relaxation (P5) and
    % the target is not reached, relaxProteomicsGreedy warns and returns
    % converged false instead of raising the iteration error.
    ecModel = fixtureForRelaxProteomicsGreedy();
    lastwarn('', '');
    result = relaxProteomicsGreedy(ecModel, 'minimalGrowth', 1000, 'maxIterations', 1);
    verifyFalse(testCase, result.converged)
    verifyEqual(testCase, fieldnames(result.relaxed), {'P5'})
    verifyEqual(testCase, result.finalGrowth, 90, 'AbsTol', 1e-9)
    [~, warnId] = lastwarn();
    verifyEqual(testCase, warnId, 'relaxProteomicsGreedy:notLimiting')
end

function testKcatsFromDLKcatDockerInput_tc0727(testCase)
    % The DLKcat input of every enzyme-substrate pair, read back from a
    % DLKcat run that is replaced by a script (see runDLKcatWithFakeDocker).
    % The model is that of tc0011.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    rxnsToAdd = struct();
    rxnsToAdd.rxns = {'R2a';'R3b'};
    rxnsToAdd.grRules = {'G1 and G2 or G3';'G4'};
    rxnsToAdd.equations = {'m1[c] => m2[c]'; 'm1[c] => m2[c]'};
    model = addRxns(model,rxnsToAdd, 3);
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);
    ecModel = applyComplexData(ecModel, [], adapter, false);
    kcatList = runDLKcatWithFakeDocker(testCase, ecModel, adapter, []);
    verifyEqual(testCase,kcatList.rxns', {'R2_EXP_1','R2_EXP_1','R2_EXP_2','R2_REV_EXP_1','R2_REV_EXP_1','R2_REV_EXP_2','R2a_EXP_1','R2a_EXP_1','R2a_EXP_2','R3','R3b','R5'})
    verifyEqual(testCase,kcatList.genes', {'G1','G2','G3','G1','G2','G3','G1','G2','G3','G4','G4','G5'})
    verifyEqual(testCase,kcatList.substrates', {'m1','m1','m1','m2','m2','m2','m1','m1','m1','m1','m1','m2'})
end

function testRelaxEnzConcsPerComplex_tc0728(testCase)
    % With all flux through R2 by the complex P1 + P2 (P2 has twice the MW
    % of P1, so its measured concentration binds first), perComplex raises
    % both subunits by one fold; without it, P1 needs less than P2.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM','TestGEMAdapter.m'));
    ecModel = makeEcModel(getGeckoTestModel(), false, adapter);
    ecModel = getECfromGEM(ecModel);
    ecModel.ec.kcat(:) = 10;
    ecModel.ec.source(:) = {'manual'};
    ecModel = applyKcatConstraints(ecModel);
    ecModel = setProtPoolSize(ecModel, 0.5, 0.5, 0.5, adapter);
    blocked = ismember(ecModel.rxns, {'R3','R4','R2_EXP_2','R2_REV_EXP_1','R2_REV_EXP_2'});
    ecModel.lb(blocked) = 0;
    ecModel.ub(blocked) = 0;
    ecModel.ec.concs(:) = NaN;
    ecModel.ec.concs(ismember(ecModel.ec.enzymes, {'P1','P2'})) = 1;
    ecModel = constrainEnzConcs(ecModel);
    sol = solveLP(ecModel);
    target = 2 * sol.f;
    usageP1 = strcmp(ecModel.rxns, 'usage_prot_P1');
    usageP2 = strcmp(ecModel.rxns, 'usage_prot_P2');

    [~, perComplex] = evalc('relaxEnzConcs(ecModel, ''expGrowth'', target, ''bioRxn'', ''R5'', ''perComplex'', true, ''modelAdapter'', adapter)');
    verifyGreaterThan(testCase, perComplex.ub(usageP1), 1)
    verifyEqual(testCase, perComplex.ub(usageP1), perComplex.ub(usageP2), 'RelTol', 1e-9)
    sol = solveLP(perComplex);
    verifyEqual(testCase, sol.f, target, 'RelTol', 1e-6)

    [~, perEnzyme] = evalc('relaxEnzConcs(ecModel, ''expGrowth'', target, ''bioRxn'', ''R5'', ''modelAdapter'', adapter)');
    verifyLessThan(testCase, perEnzyme.ub(usageP1), perEnzyme.ub(usageP2))
end

function testLoadDatabasesNeedsUniprotID_tc0729(testCase)
    % Without data/uniprot.tsv and without a UniProt identifier in the
    % adapter, loadDatabases raises an error that names the key; nothing is
    % downloaded.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    scratchDir = tempname;
    cleanupDir = onCleanup(@() rmdir(scratchDir, 's'));
    mkdir(fullfile(scratchDir,'data'));
    adapter.params.path = scratchDir;
    adapter.params.uniprot.ID = '';
    verifyError(testCase, @() loadDatabases('uniprot', adapter), 'loadDatabases:noUniprotID')
end

function testFlexibilizeEnzConcsTestsEnzymesTogether_tc0930(testCase)
    % R2 and R4 are blocked, so R3 (P4) and R5 (P5) are in series and the
    % growth rate is the flux through both. With kcat 10 per second, the
    % coefficient of an enzyme is MW/(10*3600) per unit of flux, so a
    % concentration of MW/36000 mg/gDCW lets a flux of 1 pass: P4 and P5 each
    % cap growth at 1, and raising one of them gives no gain. With all usage
    % upper bounds at 1000 and the protein pool at 1e6 the target of 5 is
    % reached. The message states that the enzymes limit growth together and
    % does not say that the growth rate is unrelated to enzyme constraints;
    % no bound is changed.
    adapter = ModelAdapterManager.getAdapter(fullfile(findGECKOroot,'test','unit_tests','ecTestGEM','TestGEMAdapter.m'));
    adapter.params.bioRxn = 'R5';
    ecModel = fixtureForRelaxProteomicsGreedy();
    ecModel = setProtPoolSize(ecModel, 1000, 1, 1, adapter);
    blocked = startsWith(ecModel.rxns, 'R2') | startsWith(ecModel.rxns, 'R4');
    ecModel.lb(blocked) = 0;
    ecModel.ub(blocked) = 0;
    ecModel.ec.concs(:) = NaN;
    for enzyme = {'P4', 'P5'}
        idx = strcmp(ecModel.ec.enzymes, enzyme{1});
        ecModel.ec.concs(idx) = ecModel.ec.mw(idx) / 36000;
    end
    ecModel = constrainEnzConcs(ecModel);
    verifyEqual(testCase, solveLP(ecModel).f, 1, 'RelTol', 1e-6)

    [text, flexModel, flexEnz] = evalc('flexibilizeEnzConcs(ecModel, ''expGrowth'', 5, ''modelAdapter'', adapter, ''verbose'', false)');
    verifySubstring(testCase, text, 'Several enzymes limit growth together')
    verifyEmpty(testCase, strfind(text, 'not related'))
    verifyEmpty(testCase, flexEnz.uniprotIDs)
    verifyEqual(testCase, flexModel.ub, ecModel.ub)

    % The same with caps that let a flux of 0.0195 pass and a target of 0.02:
    % the gain of 0.0005 is below 0.001 and is still a gain
    slow = ecModel;
    slow.ec.concs = ecModel.ec.concs * 0.0195;
    slow = constrainEnzConcs(slow);
    text = evalc('flexibilizeEnzConcs(slow, ''expGrowth'', 0.02, ''modelAdapter'', adapter, ''verbose'', false)');
    verifySubstring(testCase, text, 'Several enzymes limit growth together')
end

function testRelaxEnzConcsNamesUnmeasuredEnzymeThatLimits_tc0931(testCase)
    % P5 is the only catalyst of R5 and has no measured concentration, but
    % its usage upper bound is 0. No relaxation of the measured P4 or of the
    % pool gives growth 50, so the error is raised; with all usage upper
    % bounds and the pool at 1000 the growth is 90 (as in the test of
    % relaxEnzConcs), so the message names P5 and does not say that the
    % target is not limited by protein.
    adapter = ModelAdapterManager.getAdapter(fullfile(findGECKOroot,'test','unit_tests','ecTestGEM','TestGEMAdapter.m'));
    ecModel = fixtureForRelaxProteomicsGreedy();
    ecModel.ec.concs(strcmp(ecModel.ec.enzymes, 'P5')) = NaN;
    ecModel.ub(strcmp(ecModel.rxns, 'usage_prot_P5')) = 0;
    try
        evalc('relaxEnzConcs(ecModel, ''expGrowth'', 50, ''bioRxn'', ''R5'', ''modelAdapter'', adapter)');
        error('relaxEnzConcs did not raise an error')
    catch ME
        verifyEqual(testCase, ME.identifier, 'relaxEnzConcs:infeasible')
        verifySubstring(testCase, ME.message, 'P5')
        verifyEmpty(testCase, strfind(ME.message, 'not limited by protein'))
    end
end

function testReportEnzymeUsageDecidesOnUsageNotFlux_tc0932(testCase)
    % The usage of E is capped at 1e-6 mg/gDCW and runs at the cap. The
    % coefficient of prot_E in R1 is -20 mg per unit of flux, so the flux of
    % R1 is 5e-8 (below 1e-7) while it draws 20*5e-8 = 1e-6 mg/gDCW (above
    % 1e-7). The reaction is listed in both tables.
    m.rxns = {'R1';'usage_prot_E';'prot_pool_exchange'};
    m.rxnNames = m.rxns;
    m.grRules = {'gE';'gE';''};
    m.mets = {'prot_E'};
    m.S = sparse([-20 1 0]);
    m.lb = zeros(3,1);
    m.ub = [1000;1e-6;1000];
    m.ec.geckoLight = false;
    m.ec.enzymes = {'E'};
    m.ec.genes = {'gE'};
    m.ec.rxns = {'R1'};
    m.ec.kcat = 1;
    m.ec.source = {''};
    m.ec.concs = 1e-6;
    m.ec.rxnEnzMat = 1;
    usageData = getEnzymeUsage(m, [5e-8; 1e-6; 0]);
    report = reportEnzymeUsage(m, usageData);
    verifyEqual(testCase, report.highCapUsage.rxnID, {'R1'})
    verifyEqual(testCase, report.topAbsUsage.rxnID, {'R1'})

    % E is capped at 1e-8 mg/gDCW, below 1e-7: R1 draws 20*5e-10 = 1e-8. A
    % second reaction with a flux of 1e-16 draws 2e-15, which is left out.
    m.rxns = {'R1';'usage_prot_E';'prot_pool_exchange';'R2'};
    m.rxnNames = m.rxns;
    m.grRules = {'gE';'gE';'';'gE'};
    m.S = sparse([-20 1 0 -20]);
    m.lb = zeros(4,1);
    m.ub = [1000;1e-8;1000;1000];
    m.ec.rxns = {'R1';'R2'};
    m.ec.kcat = [1;1];
    m.ec.source = {'';''};
    m.ec.concs = 1e-8;
    m.ec.rxnEnzMat = [1;1];
    usageData = getEnzymeUsage(m, [5e-10; 1e-8; 0; 1e-16]);
    report = reportEnzymeUsage(m, usageData);
    verifyEqual(testCase, report.highCapUsage.rxnID, {'R1'})
end

function [ecModel, adapter, project] = buildScratchProject()
    % An ecModel of the test model with a temporary copy of the test
    % project folder (the tracked test data is not modified).
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM','TestGEMAdapter.m'));
    project = tempname;
    copyfile(fullfile(adapter.params.path, 'data'), fullfile(project, 'data'));
    adapter.params.path = project;
    ecModel = makeEcModel(getGeckoTestModel(), false, adapter);
    ecModel = getECfromGEM(ecModel);
end


function kcatList = runDLKcatWithFakeDocker(testCase, ecModel, adapter, ecRxns)
    % Runs kcatsFromDLKcat with 'via', 'docker' in a temporary project, with
    % a docker script on the PATH in place of Docker: it reports a version
    % and turns the DLKcat input into an output with a header and a kcat of
    % 2.5 on every row. Every metabolite gets a SMILES, so that every
    % enzyme-substrate pair is in the input. On macOS, kcatsFromDLKcat puts
    % /usr/local/bin first on the PATH, where a real docker can come before
    % the script, so the helper runs on Linux only.
    assumeTrue(testCase, isunix && ~ismac, 'The docker script needs Linux.')
    binDir = tempname;
    mkdir(binDir);
    script = fullfile(binDir, 'docker');
    fid = fopen(script, 'w');
    fprintf(fid, '%s\n', ...
        '#!/bin/bash', ...
        'if [ "$1" = "--version" ]; then echo "Docker version 0 (test)"; exit 0; fi', ...
        'while [ $# -gt 0 ]; do', ...
        '  if [ "$1" = "-v" ]; then dir="${2%:/data}"; fi', ...
        '  shift', ...
        'done', ...
        'printf ''rxns\tgenes\tsubstrates\tsmiles\tsequence\tkcat\n'' > "$dir/tempDLKcatOutput.tsv"', ...
        'awk ''BEGIN{FS=OFS="\t"} {$6="2.5"; print}'' "$dir/tempDLKcat.tsv" >> "$dir/tempDLKcatOutput.tsv"');
    fclose(fid);
    system(['chmod +x "' script '"']);
    oldPath = getenv('PATH');
    cleanupPath = onCleanup(@() setenv('PATH', oldPath));
    setenv('PATH', [binDir pathsep oldPath]);
    project = tempname;
    mkdir(fullfile(project, 'data'));
    cleanupDirs = onCleanup(@() cellfun(@(d) rmdir(d, 's'), {project, binDir}));
    adapter.params.path = project;
    ecModel.metSmiles = repmat({'C'}, numel(ecModel.mets), 1);
    if isempty(ecRxns)
        % An empty ecRxns is an error: leave the option out for all reactions.
        [~, kcatList] = evalc(['kcatsFromDLKcat(ecModel, ''via'', ''docker'', ' ...
            '''save'', false, ''modelAdapter'', adapter)']);
    else
        [~, kcatList] = evalc(['kcatsFromDLKcat(ecModel, ''via'', ''docker'', ''ecRxns'', ecRxns, ' ...
            '''save'', false, ''modelAdapter'', adapter)']);
    end
    verifyTrue(testCase, all(kcatList.kcats == 2.5))
end


function testDeprecatedFunctionsSayTheyWillBeRemoved_tc0730(testCase)
    % applyCustomKcats, runDLKcat and writeDLKcatInput warn that they will
    % be removed; runDLKcat and writeDLKcatInput then raise an error.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM','TestGEMAdapter.m'));
    ecModel = makeEcModel(getGeckoTestModel(), false, adapter);
    lastwarn('', '');
    applyCustomKcats(ecModel, [], adapter);
    [msg, warnId] = lastwarn();
    verifyEqual(testCase, warnId, 'GECKO:deprecatedFunction')
    verifySubstring(testCase, msg, 'will be removed in a future release')
    for f = {@runDLKcat, @writeDLKcatInput}
        lastwarn('', '');
        verifyError(testCase, @() f{1}(ecModel), 'GECKO:deprecatedFunction')
        [msg, warnId] = lastwarn();
        verifyEqual(testCase, warnId, 'GECKO:deprecatedFunction')
        verifySubstring(testCase, msg, 'will be removed in a future release')
    end
end


function testRemovedGECKO3FunctionsNameTheirReplacement_tc0731(testCase)
    % The stubs of removed GECKO 3 functions raise an error that names the
    % GECKO 4 replacement.
    cases = {@abc_max, 'cmaesKcatTuning'; @getrSample, 'cmaesKcatTuning'; ...
        @updateprior, 'cmaesKcatTuning'; @getcarbonnum, 'computeCarbonWeights'; ...
        @findMaxValue, 'kcatsFromBrenda'};
    for k = 1:size(cases, 1)
        try
            cases{k, 1}();
            err = [];
        catch err
        end
        verifyNotEmpty(testCase, err)
        verifyEqual(testCase, err.identifier, 'GECKO:removedFunction')
        verifySubstring(testCase, err.message, cases{k, 2})
    end
end

function testKcatsFromOKPAssignsToPairsOfTheInput_tc0865(testCase)
    % Ra: A + ATP -> B + ADP and Rb: ATP -> C share one enzyme. ATP and ADP
    % are a currency pair, so the input has only A for Ra and ATP for Rb. The
    % prediction for ATP (3.2) goes to Rb alone, the prediction for A (12.5)
    % to Ra alone.
    [adapter, model] = okpProject(testCase, 'fanout');
    dataDir = fullfile(adapter.params.path, 'data');
    writeLines(fullfile(dataDir, 'OKP_job_catapro.txt'), {'jobId: j1', 'resultOf: j1'});
    writeLines(fullfile(dataDir, 'OKP_output_catapro.csv'), { ...
        'kcat (1/s),Source kcat,Extra Info kcat,Protein Sequence,Substrate', ...
        '12.5,Prediction from CataPro,,MSEQ,CCO', ...
        '3.2,Prediction from CataPro,,MSEQ,NCCO'});
    kcatList = kcatsFromOKP(model, 'method', 'CataPro', 'useStored', true, 'save', false, 'modelAdapter', adapter);
    verifyEqual(testCase, kcatList.rxns, {'Ra'; 'Rb'})
    verifyEqual(testCase, kcatList.substrates, {'metabolite a'; 'ATP'})
    verifyEqual(testCase, kcatList.kcats, [12.5; 3.2])
end

function testKcatsFromOKPInputHasOneRowPerPair_tc0866(testCase)
    % r1: A + B -> C and r2: A -> D with one enzyme: the pairs are (enzyme, A)
    % twice and (enzyme, B) once, so the input has two rows, in the order of
    % first occurrence.
    [adapter, model] = okpProject(testCase, 'duplicate');
    oldEnv = getenv('OKP_API_KEY');
    cleanupEnv = onCleanup(@() setenv('OKP_API_KEY', oldEnv));
    setenv('OKP_API_KEY', '');
    try
        evalc('kcatsFromOKP(model, ''method'', ''KinForm-H'', ''save'', false, ''modelAdapter'', adapter);');
    catch
    end
    verifyEqual(testCase, readLines(fullfile(adapter.params.path, 'data', 'OKP.csv')), ...
        {'Protein Sequence,Substrate'; 'MSEQ,CCO'; 'MSEQ,CCN'})
end

function testKcatsFromDLKcatDockerFailureKeepsOutput_tc0868(testCase)
    % A failed Docker run leaves the earlier predictions in data/DLKcat.tsv as
    % they were, and no input file behind.
    assumeTrue(testCase, isunix && ~ismac, 'The docker script needs Linux.')
    [adapter, model] = okpProject(testCase, 'duplicate');
    binDir = tempname;
    mkdir(binDir);
    testCase.addTeardown(@() rmdir(binDir, 's'));
    fid = fopen(fullfile(binDir, 'docker'), 'w');
    fprintf(fid, '%s\n', '#!/bin/bash', 'if [ "$1" = "--version" ]; then exit 0; fi', 'exit 1');
    fclose(fid);
    system(['chmod +x "' fullfile(binDir, 'docker') '"']);
    oldPath = getenv('PATH');
    cleanupPath = onCleanup(@() setenv('PATH', oldPath));
    setenv('PATH', [binDir pathsep oldPath]);
    earlier = {'r1', 'g1', 'metabolite a', 'CCO', 'MSEQ', '5'};
    outFile = fullfile(adapter.params.path, 'data', 'DLKcat.tsv');
    writeLines(outFile, {strjoin(earlier, sprintf('\t'))});
    failed = false;
    try
        evalc('kcatsFromDLKcat(model, ''via'', ''docker'', ''save'', false, ''modelAdapter'', adapter);');
    catch
        failed = true;
    end
    verifyTrue(testCase, failed)
    verifyEqual(testCase, readLines(outFile), {strjoin(earlier, sprintf('\t'))})
    verifyFalse(testCase, isfile(fullfile(adapter.params.path, 'data', 'DLKcat_input.tsv')))
end

function testKcatsFromDLKcatReadsFileWithoutHeader_tc0869(testCase)
    % The first line is a header only when its kcat field is not a number: a
    % file with two rows and no header gives two kcats, the same rows after a
    % header line give the same two.
    [adapter, model] = okpProject(testCase, 'duplicate');
    outFile = fullfile(adapter.params.path, 'data', 'DLKcat.tsv');
    rows = {sprintf('r1\tg1\tmetabolite a\tCCO\tMSEQ\t5'), sprintf('r2\tg1\tmetabolite a\tCCO\tMSEQ\t7')};
    header = sprintf('rxns\tgenes\tsubstrates\tsmiles\tsequence\tkcat');
    for lines = {rows, [{header}, rows]}
        writeLines(outFile, lines{1});
        [~, kcatList] = evalc('kcatsFromDLKcat(model, ''via'', ''file'', ''save'', false, ''modelAdapter'', adapter);');
        verifyEqual(testCase, kcatList.rxns, {'r1'; 'r2'})
        verifyEqual(testCase, kcatList.kcats, [5; 7])
    end
end

function [adapter, model] = okpProject(testCase, kind)
    % A project folder and a model with one enzyme (sequence MSEQ).
    % 'fanout': Ra: A + ATP -> B + ADP and Rb: ATP -> C.
    % 'duplicate': r1: A + B -> C and r2: A -> D.
    adapter = ModelAdapterManager.getAdapter(fullfile(findGECKOroot, 'test', 'unit_tests', 'ecTestGEM', 'TestGEMAdapter.m'));
    scratch = tempname;
    mkdir(fullfile(scratch, 'data'));
    testCase.addTeardown(@() rmdir(scratch, 's'));
    adapter.params.path = scratch;
    if strcmp(kind, 'fanout')
        model.mets = {'A'; 'ATP'; 'B'; 'ADP'; 'C'};
        model.metNames = {'metabolite a'; 'ATP'; 'metabolite b'; 'ADP'; 'metabolite c'};
        model.metSmiles = {'CCO'; 'NCCO'; 'CCC'; 'NCCN'; 'CCCC'};
        model.rxns = {'Ra'; 'Rb'};
        model.S = sparse([-1 0; -1 -1; 1 0; 1 0; 0 1]);
    else
        model.mets = {'A'; 'B'; 'C'; 'D'};
        model.metNames = {'metabolite a'; 'metabolite b'; 'metabolite c'; 'metabolite d'};
        model.metSmiles = {'CCO'; 'CCN'; 'CCC'; 'CCCC'};
        model.rxns = {'r1'; 'r2'};
        model.S = sparse([-1 -1; -1 0; 1 0; 0 1]);
    end
    model.ec.rxns = model.rxns;
    model.ec.geckoLight = false;
    model.ec.genes = {'g1'};
    model.ec.enzymes = {'g1'};
    model.ec.sequence = {'MSEQ'};
    model.ec.rxnEnzMat = sparse([1; 1]);
end

function writeLines(file, lines)
    fid = fopen(file, 'w');
    fprintf(fid, '%s\n', lines{:});
    fclose(fid);
end

function lines = readLines(file)
    lines = strsplit(strtrim(fileread(file)), newline)';
end

function testEcFSEOFKnocksOutTheGenesByTheirRules_tc0966(testCase)
    % The essentiality of a gene is determined by blocking the reactions whose rule
    % is false without it, in a full and in a light ecModel (which has no
    % usage_prot_* reactions). G5 is needed for growth (R5), and G4 for the
    % production target R3, which has a required flux in the test.
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    model.geneShortNames = model.genes;
    adapter.params.bioRxn = 'R5';
    for light = [false true]
        ecModel = makeEcModel(model, light, adapter);
        ecModel = getECfromGEM(ecModel);
        ecModel.ec.kcat(:) = 100;
        ecModel.ec.source(:) = {'manual'};
        ecModel = applyKcatConstraints(ecModel);
        ecModel = setProtPoolSize(ecModel, [], [], [], adapter);
        fseof = ecFSEOF(ecModel, 'R3', 'S1', 'nSteps', 6, 'modelAdapter', adapter);
        verifyEqual(testCase, sort(fseof.geneTargets(:,1)), {'G4';'G5'})
        verifyEqual(testCase, fseof.geneTargets(:,5), {'essential';'essential'})
    end
end

function testEcFSEOFReactionTablesHaveTheAction_tc0968(testCase)
    % The reaction tables have the action (OE, KD or KO) of each reaction as sixth
    % column, as the gene table has it. With R3 enforced, the flux of R5 falls as
    % the enzyme pool goes to R3 (KD), and the flux of R3 follows the enforced flux (OE).
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM', 'TestGEMAdapter.m'));
    model = getGeckoTestModel();
    model.geneShortNames = model.genes;
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R2_EXP_1')) = 50;
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R2_EXP_2')) = 10;
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R2_REV_EXP_1')) = 50;
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R2_REV_EXP_2')) = 10;
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R3')) = 20;
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns,'R5')) = 100;
    ecModel.ec.source(:) = {'manual'};
    ecModel = applyKcatConstraints(ecModel);
    ecModel = setProtPoolSize(ecModel, [], [], [], adapter);
    adapter.params.bioRxn = 'R5';
    fseof = ecFSEOF(ecModel, 'R3', 'S1', 'nSteps', 6, 'modelAdapter', adapter);
    verifyEqual(testCase, size(fseof.rxnTargets, 2), 6)
    verifyEqual(testCase, size(fseof.transportTargets, 2), 6)
    verifyTrue(testCase, all(ismember(fseof.rxnTargets(:,6), {'OE','KD','KO'})))
    verifyEqual(testCase, fseof.rxnTargets{strcmp(fseof.rxnTargets(:,1), 'R3'), 6}, 'OE')
    verifyTrue(testCase, any(ismember(fseof.rxnTargets{strcmp(fseof.rxnTargets(:,1), 'R5'), 6}, {'KD','KO'})))
end

function testGECKOInstallerOrdersPrereleases_tc0990(testCase)
    % Pre-releases of one release are ordered by type (a, then b, then rc)
    % and then by number, and all come before the release: 4.0.0b2 is
    % older than 4.0.0b10 (2 < 10, not "b10" < "b2" as text) and than
    % 4.0.0rc1, and a version is not older than itself.
    older = @GECKOInstaller.isOlderVersion;
    verifyTrue(testCase, older('4.0.0b2', '4.0.0b10'))
    verifyFalse(testCase, older('4.0.0b10', '4.0.0b2'))
    verifyTrue(testCase, older('4.0.0b10', '4.0.0rc1'))
    verifyFalse(testCase, older('4.0.0rc1', '4.0.0b10'))
    verifyTrue(testCase, older('4.0.0a5', '4.0.0b1'))
    verifyTrue(testCase, older('4.0.0rc1', '4.0.0'))
    verifyFalse(testCase, older('4.0.0', '4.0.0rc1'))
    verifyFalse(testCase, older('4.0.0b2', '4.0.0b2'))
    verifyTrue(testCase, older('3.9.9', '4.0.0a1'))
end

function testGECKOInstallerUpdateInstructions_tc0991(testCase)
    % A clone is updated with git pull; a downloaded copy is sent to the
    % installation page.
    verifySubstring(testCase, GECKOInstaller.updateInstructions(true), 'git pull')
    notClone = GECKOInstaller.updateInstructions(false);
    verifyFalse(testCase, contains(notClone, 'git pull'))
    verifySubstring(testCase, notClone, 'gecko-docs.readthedocs.io')
end

function testGECKOInstallerRecognisesAddOn(testCase)
    % MATLAB sets the path of an Add-On, so install and uninstall of
    % GECKOInstaller leave it unchanged; any other folder is no Add-On.
    verifyTrue(testCase, GECKOInstaller.isAddOnFolder( ...
        fullfile('home', 'MATLAB Add-Ons', 'Toolboxes', 'GECKO Toolbox')))
    verifyFalse(testCase, GECKOInstaller.isAddOnFolder(fullfile('home', 'GECKO')))
end

function testGECKOInstallerFilterIgnoresFoldersAboveGECKO_tc0992(testCase)
    % GECKO is in <tmp>/mydocs/GECKO: "doc" is in the name of a folder above
    % it, which must not remove every path. Below the root, the folders
    % .git, .github, doc and tutorials are left out with what they hold, and
    % root, src and src/a stay.
    base = tempname;
    root = fullfile(base, 'mydocs', 'GECKO');
    mkdir(fullfile(root, 'src', 'a'));
    for name = {'.git', '.github', 'tutorials', 'doc'}
        mkdir(fullfile(root, name{1}, 'sub'));
    end
    testCase.addTeardown(@() rmdir(base, 's'))
    paths = GECKOInstaller.GetFilteredSubPaths(root, GECKOInstaller.FILE_FILTER);
    expected = {root, fullfile(root, 'src'), fullfile(root, 'src', 'a')};
    verifyEqual(testCase, sort(strsplit(paths, pathsep)), sort(expected))
end
