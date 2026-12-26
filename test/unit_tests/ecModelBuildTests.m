%run this test case with the command
%results = runtests('ecModelBuildTests.m')

function tests = ecModelBuildTests
    tests = functiontests(localfunctions);
end

function testLightNestedGeneRuleExpandsToIsozymes_tc0210(testCase)
    % 'G1 and (G2 or G3)' is the two isozymes {G1,G2} and {G1,G3}; the
    % brackets must not be dropped, which would make the second one {G3}.
    adapter = getAdapter();
    model = getGeckoTestModel();
    model = changeGrRules(model, {'R2'}, {'G1 and (G2 or G3)'}, true);
    ecModel = makeEcModel(model, true, adapter);
    verifyEqual(testCase, sort(coupledGenes(ecModel, '001_R2')), {'G1';'G2'})
    verifyEqual(testCase, sort(coupledGenes(ecModel, '002_R2')), {'G1';'G3'})
    verifyEqual(testCase, sum(strcmp(ecModel.ec.rxns, '003_R2')), 0)
end

function testMakeEcModelRevIsDouble_tc0772(testCase)
    % RAVEN defines model.rev as double, and exportModel and writeYAMLmodel
    % refuse another class.
    adapter = getAdapter();
    for light = [false true]
        ecModel = makeEcModel(getGeckoTestModel(), light, adapter);
        verifyClass(testCase, ecModel.rev, 'double')
        verifyEqual(testCase, unique(ecModel.rev(startsWith(ecModel.rxns, 'R'))), 0)
    end
end

function testAddNewRxnsToECNestedRuleAndGeneIdWithOr_tc0211(testCase)
    % The gene ids of the rule are whole words, so 'orfX' is a gene and not
    % the operator 'or' followed by 'fX', and the nested rule is split into
    % one reaction per isozyme: 'orfX and GNEW2' and 'orfX and GNEW3'.
    adapter = getAdapter();
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);

    newRxns.rxns      = {'RNEWA'};
    newRxns.rxnNames  = {'RNEWA'};
    newRxns.equations = {'m1[c] => e2[e]'};
    newRxns.grRules   = {'orfX and (GNEW2 or GNEW3)'};
    newEnzymes.enzymes = {'ENEW1';'ENEW2';'ENEW3'};
    newEnzymes.genes   = {'orfX';'GNEW2';'GNEW3'};
    newEnzymes.mw      = [15000;16000;17000];

    ecModel = addNewRxnsToEC(ecModel, newRxns, newEnzymes, adapter);
    verifyEqual(testCase, ecModel.grRules(strcmp(ecModel.rxns, 'RNEWA_EXP_1')), {'orfX and GNEW2'})
    verifyEqual(testCase, ecModel.grRules(strcmp(ecModel.rxns, 'RNEWA_EXP_2')), {'orfX and GNEW3'})
end

function testMakeEcModelCouplesTheKnownSubunitsOfAComplex_tc0212(testCase)
    % GX is in neither database: the reaction is still coupled to the enzyme
    % of G4, as the databases know it.
    adapter = getAdapter();
    model = getGeckoTestModel();
    model = changeGrRules(model, {'R3'}, {'G4 and GX'}, true);
    ecModel = makeEcModel(model, false, adapter);
    verifyEqual(testCase, coupledGenes(ecModel, 'R3'), {'G4'})
end

function testMapRxnsToConvStripsOnlyTheSuffixes_tc0213(testCase)
    % R_REVX is a conventional reaction whose id contains _REV; its reverse
    % variant R_REVX_REV carries flux that maps back to it with the opposite sign.
    adapter = getAdapter();
    model = getGeckoTestModel();
    model.rxns{strcmp(model.rxns, 'R1')} = 'R_REVX';
    ecModel = makeEcModel(model, false, adapter);
    fluxVect = zeros(numel(ecModel.rxns), 1);
    fluxVect(strcmp(ecModel.rxns, 'R_REVX')) = 5;
    fluxVect(strcmp(ecModel.rxns, 'R_REVX_REV')) = 2;
    mappedFlux = mapRxnsToConv(ecModel, model, fluxVect);
    verifyEqual(testCase, mappedFlux(strcmp(model.rxns, 'R_REVX')), 3)
end

function testEcFVAStripsOnlyTheSuffixes_tc0214(testCase)
    % The same reaction id in ecFVA, which groups the variants of each
    % conventional reaction by id.
    adapter = getAdapter();
    model = getGeckoTestModel();
    model.rxns{strcmp(model.rxns, 'R1')} = 'R_REVX';
    ecModel = makeEcModel(model, false, adapter);
    [minFlux, maxFlux] = ecFVA(ecModel, model, 'runParallel', false);
    verifySize(testCase, minFlux, [numel(model.rxns) 1])
    verifySize(testCase, maxFlux, [numel(model.rxns) 1])
end

function testApplyKcatConstraintsLightSkipsIsozymeWithoutEnzymes_tc0215(testCase)
    % R2 has two isozymes; the second one has no enzyme but a kcat. It cannot
    % be the cheapest isozyme: the cost of R2 is the one of the first.
    adapter = getAdapter();
    model = getGeckoTestModel();
    lecModel = makeEcModel(model, true, adapter);
    lecModel.ec.kcat(:) = 10;
    first  = strcmp(lecModel.ec.rxns, '001_R2');
    second = strcmp(lecModel.ec.rxns, '002_R2');
    lecModel.ec.rxnEnzMat(second,:) = 0;
    lecModel = applyKcatConstraints(lecModel);
    expected = -(lecModel.ec.rxnEnzMat(first,:) * lecModel.ec.mw) / 10 / 3600;
    actual = full(lecModel.S(strcmp(lecModel.mets, 'prot_pool'), strcmp(lecModel.rxns, 'R2')));
    verifyGreaterThan(testCase, abs(expected), 0)
    verifyEqual(testCase, actual, expected, 'AbsTol', 1e-10)
end


function testAddNewRxnsToECGeneIdsContainingAnd_tc0232(testCase)
    % Gene ids that contain 'and' (Sand1, andA, GandH) are whole words: the
    % new reaction is coupled to exactly the enzymes of the genes in its rule.
    adapter = getAdapter();
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);

    newRxns.rxns      = {'RNEWB'};
    newRxns.rxnNames  = {'RNEWB'};
    newRxns.equations = {'m1[c] => e2[e]'};
    newRxns.grRules   = {'Sand1 and (andA or GandH)'};
    newEnzymes.enzymes = {'ENEWA';'ENEWB';'ENEWC'};
    newEnzymes.genes   = {'Sand1';'andA';'GandH'};
    newEnzymes.mw      = [15000;16000;17000];

    ecModel = addNewRxnsToEC(ecModel, newRxns, newEnzymes, adapter);
    verifyEqual(testCase, sort(coupledGenes(ecModel, 'RNEWB_EXP_1')), {'Sand1';'andA'})
    verifyEqual(testCase, sort(coupledGenes(ecModel, 'RNEWB_EXP_2')), {'GandH';'Sand1'})
end

function testAddNewRxnsToECUpperCaseOperators_tc0237(testCase)
    % 'AND' and 'OR' are operators like 'and' and 'or', also in a rule with a
    % single clause and on a reversible reaction, where the rule is copied as
    % it is to the reverse reaction.
    adapter = getAdapter();
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);

    newRxns.rxns      = {'RNEWC';'RNEWD'};
    newRxns.rxnNames  = {'RNEWC';'RNEWD'};
    newRxns.equations = {'m1[c] <=> e2[e]';'m1[c] => e2[e]'};
    newRxns.grRules   = {'Sand1 AND andA';'Sand1 OR andA'};
    newEnzymes.enzymes = {'ENEWA';'ENEWB'};
    newEnzymes.genes   = {'Sand1';'andA'};
    newEnzymes.mw      = [15000;16000];

    ecModel = addNewRxnsToEC(ecModel, newRxns, newEnzymes, adapter);
    verifyEqual(testCase, ecModel.grRules(strcmp(ecModel.rxns, 'RNEWC')), {'Sand1 and andA'})
    verifyEqual(testCase, sort(coupledGenes(ecModel, 'RNEWC')), {'Sand1';'andA'})
    verifyEqual(testCase, sort(coupledGenes(ecModel, 'RNEWC_REV')), {'Sand1';'andA'})
    verifyEqual(testCase, coupledGenes(ecModel, 'RNEWD_EXP_1'), {'Sand1'})
    verifyEqual(testCase, coupledGenes(ecModel, 'RNEWD_EXP_2'), {'andA'})
end

function testLightGeneRuleOperatorsAreCaseInsensitive_tc0233(testCase)
    % 'AND' and 'OR' are operators like 'and' and 'or'.
    adapter = getAdapter();
    model = getGeckoTestModel();
    model.grRules{strcmp(model.rxns, 'R2')} = 'G1 AND (G2 OR G3)';
    ecModel = makeEcModel(model, true, adapter);
    verifyEqual(testCase, sort(coupledGenes(ecModel, '001_R2')), {'G1';'G2'})
    verifyEqual(testCase, sort(coupledGenes(ecModel, '002_R2')), {'G1';'G3'})
end

function testLightReactionWithEmptyRuleKeepsOneRow_tc0234(testCase)
    % A reaction that has gene entries but an empty gene rule keeps one row
    % in ec.rxns, without enzymes.
    adapter = getAdapter();
    model = getGeckoTestModel();
    model.grRules{strcmp(model.rxns, 'R2')} = '';
    ecModel = makeEcModel(model, true, adapter);
    row = strcmp(ecModel.ec.rxns, '001_R2');
    verifyEqual(testCase, sum(row), 1)
    verifyEmpty(testCase, coupledGenes(ecModel, '001_R2'))
end

function testApplyKcatConstraintsLightSkipsNonPositiveKcat_tc0235(testCase)
    % A negative kcat is not a usable kcat: the cost of R2 is the one of the
    % isozyme with a positive kcat.
    adapter = getAdapter();
    model = getGeckoTestModel();
    lecModel = makeEcModel(model, true, adapter);
    lecModel.ec.kcat(:) = 10;
    first  = strcmp(lecModel.ec.rxns, '001_R2');
    second = strcmp(lecModel.ec.rxns, '002_R2');
    lecModel.ec.kcat(first) = -5;
    lecModel = applyKcatConstraints(lecModel);
    expected = -(lecModel.ec.rxnEnzMat(second,:) * lecModel.ec.mw) / 10 / 3600;
    actual = full(lecModel.S(strcmp(lecModel.mets, 'prot_pool'), strcmp(lecModel.rxns, 'R2')));
    verifyGreaterThan(testCase, abs(expected), 0)
    verifyEqual(testCase, actual, expected, 'AbsTol', 1e-10)
end

function testApplyKcatConstraintsLightSkipsEnzymeWithoutMass_tc0238(testCase)
    % An isozyme whose enzymes have no mass gives a cost of 0, which is not a
    % usable cost: the cost of R2 is the one of the isozyme with a mass.
    adapter = getAdapter();
    model = getGeckoTestModel();
    lecModel = makeEcModel(model, true, adapter);
    lecModel.ec.kcat(:) = 10;
    first  = strcmp(lecModel.ec.rxns, '001_R2');
    second = strcmp(lecModel.ec.rxns, '002_R2');
    onlyFirst = find(full(lecModel.ec.rxnEnzMat(first,:)) > 0 & full(lecModel.ec.rxnEnzMat(second,:)) == 0);
    verifyNotEmpty(testCase, onlyFirst)
    lecModel.ec.mw(onlyFirst) = 0;
    lecModel = applyKcatConstraints(lecModel);
    expected = -full(lecModel.ec.rxnEnzMat(second,:) * lecModel.ec.mw) / 10 / 3600;
    actual = full(lecModel.S(strcmp(lecModel.mets, 'prot_pool'), strcmp(lecModel.rxns, 'R2')));
    verifyGreaterThan(testCase, abs(expected), 0)
    verifyEqual(testCase, actual, expected, 'AbsTol', 1e-10)
end

function testMakeEcModelTurnsRoundAReactionWithTwoNegativeBounds_tc0800(testCase)
    % R3 is m1 => m2 with bounds [-10 -1]: it carries between 1 and 10 of
    % flux from m2 to m1. The ecModel has one forward reaction R3 with the
    % stoichiometry negated (m1 +1, m2 -1) and bounds [1 10], and no R3_REV.
    adapter = getAdapter();
    model = getGeckoTestModel();
    i = strcmp(model.rxns, 'R3');
    model.lb(i) = -10;
    model.ub(i) = -1;
    ecModel = makeEcModel(model, false, adapter);
    j = strcmp(ecModel.rxns, 'R3');
    verifyEqual(testCase, sum(startsWith(ecModel.rxns, 'R3')), 1)
    verifyEqual(testCase, [ecModel.lb(j) ecModel.ub(j)], [1 10])
    verifyEqual(testCase, full(ecModel.S(strcmp(ecModel.mets, 'm1c'), j)), 1)
    verifyEqual(testCase, full(ecModel.S(strcmp(ecModel.mets, 'm2c'), j)), -1)
end

function testGetSubsetEcModelLightDropsIsozymeThatLostASubunit_tc0801(testCase)
    % R2 is 'G1 and G2 or G3': the light ecModel has the isozyme rows {G1,G2}
    % and {G3}. A context model without G1 has the isozyme {G3} only, so the
    % row {G1,G2} is removed and one row of R2 remains.
    adapter = getAdapter();
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, true, adapter);
    smallGEM = struct('rxns', {model.rxns}, 'genes', {setdiff(model.genes, {'G1'})});
    small = getSubsetEcModel(ecModel, smallGEM);
    rows = find(strcmp(extractAfter(small.ec.rxns, 4), 'R2'));
    verifyEqual(testCase, numel(rows), 1)
    verifyEqual(testCase, small.ec.genes(small.ec.rxnEnzMat(rows,:) ~= 0), {'G3'})
    verifyEqual(testCase, size(small.ec.rxnEnzMat, 1), numel(small.ec.rxns))
end

function testGetReactionsFromEnzymeLightModel_tc0802(testCase)
    % P4 is the enzyme of G4, which catalyses R3. The light ecModel names the
    % row 001_R3; the function returns the reaction R3 with its name and rule.
    adapter = getAdapter();
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, true, adapter);
    [rxns, kcat, idx, rxnNames, grRules] = getReactionsFromEnzyme(ecModel, 'P4');
    verifyEqual(testCase, rxns, {'R3'})
    verifyEqual(testCase, idx, find(strcmp(ecModel.ec.rxns, '001_R3')))
    verifyEqual(testCase, kcat, ecModel.ec.kcat(idx))
    verifyEqual(testCase, rxnNames, ecModel.rxnNames(strcmp(ecModel.rxns, 'R3')))
    verifyEqual(testCase, grRules, {'G4'})
end

function testAddNewRxnsToECWithoutGrRules_tc0803(testCase)
    % grRules is optional: a transport reaction is added without a gene rule
    % and without a row in ec.rxns.
    adapter = getAdapter();
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    nEc = numel(ecModel.ec.rxns);
    newRxns.rxns      = {'N1'};
    newRxns.rxnNames  = {'new transport'};
    newRxns.equations = {'m2[c] => m1[c]'};
    ecModel2 = addNewRxnsToEC(ecModel, newRxns, 'modelAdapter', adapter);
    verifyEqual(testCase, sum(strcmp(ecModel2.rxns, 'N1')), 1)
    verifyEqual(testCase, numel(ecModel2.ec.rxns), nEc)
end

function testAddNewRxnsToECStopsForGeneWithoutEnzyme_tc0804(testCase)
    % G6 is in the model but has no UniProt entry, so it has no enzyme. The
    % function stops with an error that names G6.
    adapter = getAdapter();
    model = getGeckoTestModel();
    x.rxns = {'X1'}; x.rxnNames = {'X1'}; x.equations = {'m1[c] => m2[c]'}; x.grRules = {'G6'};
    model = addRxns(model, x, 3, '', true, true);
    ecModel = makeEcModel(model, false, adapter);
    verifyFalse(testCase, ismember('G6', ecModel.ec.genes))
    newRxns.rxns      = {'N1'};
    newRxns.rxnNames  = {'new'};
    newRxns.equations = {'m2[c] => m1[c]'};
    newRxns.grRules   = {'G6'};
    try
        addNewRxnsToEC(ecModel, newRxns, 'modelAdapter', adapter);
        msg = '';
    catch ME
        msg = ME.message;
    end
    verifyTrue(testCase, contains(msg, 'G6'))
    verifyFalse(testCase, contains(msg, 'Index'))
end

function testGetSubsetEcModelReactionIdWithRevInside_tc0805(testCase)
    % R5_REVX is a conventional reaction whose id contains _REV. Only a suffix
    % is stripped, so the context model that holds every reaction of the model
    % keeps it.
    adapter = getAdapter();
    model = getGeckoTestModel();
    model.rxns{strcmp(model.rxns, 'R5')} = 'R5_REVX';
    ecModel = makeEcModel(model, false, adapter);
    smallGEM = struct('rxns', {model.rxns}, 'genes', {model.genes});
    small = getSubsetEcModel(ecModel, smallGEM);
    verifyTrue(testCase, any(strcmp(small.rxns, 'R5_REVX')))
end

function testSaveEcModelSbmlKeepsTextInNames_tc0806(testCase)
    % Only the exponents of numbers are rewritten ('1e-005' to '1e-05'). A
    % reaction name that contains '-001' is written as it is.
    adapter = getAdapter();
    model = getGeckoTestModel();
    ecModel = makeEcModel(model, false, adapter);
    ecModel.rxnNames{strcmp(ecModel.rxns, 'R3')} = 'abc-001xyz';
    tmp = tempname;
    mkdir(fullfile(tmp, 'models'));
    adapter.params.path = tmp;
    cleaner = onCleanup(@() rmdir(tmp, 's'));
    saveEcModel(ecModel, 'x.xml', adapter);
    txt = fileread(fullfile(tmp, 'models', 'x.xml'));
    verifyTrue(testCase, contains(txt, 'abc-001xyz'))
    verifyFalse(testCase, contains(txt, 'abc-01xyz'))
end

function testMapRxnsToConvTurnsBackAReactionThatOnlyRunsBackwards_tc0960(testCase)
    % R3 (m1 => m2) can only run backwards in the conventional model (lb -10, ub 0).
    % makeEcModel stores it with negated stoichiometry and bounds [0, 10], so a flux
    % of 5 in the ecModel changes m1 and m2 as a flux of -5 does in model. R1 (flux 3)
    % is not turned round. The fourth output marks R3 only.
    adapter = getAdapter();
    model = getGeckoTestModel();
    model.lb(strcmp(model.rxns, 'R3')) = -10;
    model.ub(strcmp(model.rxns, 'R3')) = 0;
    ecModel = makeEcModel(model, false, adapter);
    fluxVect = zeros(numel(ecModel.rxns), 1);
    fluxVect(strcmp(ecModel.rxns, 'R3')) = 5;
    fluxVect(strcmp(ecModel.rxns, 'R1')) = 3;
    [mappedFlux, ~, ~, flipped] = mapRxnsToConv(ecModel, model, fluxVect);
    verifyEqual(testCase, mappedFlux(strcmp(model.rxns, 'R3')), -5)
    verifyEqual(testCase, mappedFlux(strcmp(model.rxns, 'R1')), 3)
    verifyEqual(testCase, model.rxns(flipped), {'R3'})
    % A model without such a reaction is mapped as before.
    plain = getGeckoTestModel();
    plainEc = makeEcModel(plain, false, adapter);
    [~, ~, ~, none] = mapRxnsToConv(plainEc, plain, zeros(numel(plainEc.rxns), 1));
    verifyFalse(testCase, any(none))
end

function testEcFVAGivesTheRangeOfAReactionThatOnlyRunsBackwards_tc0961(testCase)
    % S1 has the range [-10, 0] in model, and is stored as [0, 10] in the ecModel.
    % The range in model is the negative of the range of the ecModel, with minimum and
    % maximum swapped: min(S1) = -max(ecModel S1) and max(S1) = -min(ecModel S1).
    adapter = getAdapter();
    model = getGeckoTestModel();
    model.lb(strcmp(model.rxns, 'S1')) = -10;
    model.ub(strcmp(model.rxns, 'S1')) = 0;
    ecModel = makeEcModel(model, false, adapter);
    ecModel = getECfromGEM(ecModel);
    ecModel.ec.kcat(:) = 1000;
    ecModel = applyKcatConstraints(ecModel);
    ecModel = setProtPoolSize(ecModel, [], [], [], adapter);
    ecModel.ub(strcmp(ecModel.rxns, 'prot_pool_exchange')) = 1e6;
    [minFlux, maxFlux] = ecFVA(ecModel, model, 'runParallel', false);
    i = strcmp(model.rxns, 'S1');
    j = strcmp(ecModel.rxns, 'S1');
    ecModel.c = double(j);
    maxEc = solveLP(ecModel).x(j);
    ecModel.c = -double(j);
    minEc = solveLP(ecModel).x(j);
    verifyGreaterThan(testCase, maxEc, 1e-6)
    verifyEqual(testCase, minFlux(i), -maxEc, 'AbsTol', 1e-6)
    verifyEqual(testCase, maxFlux(i), -minEc, 'AbsTol', 1e-6)
    verifyLessThanOrEqual(testCase, maxFlux(i), 1e-9)
end

function adapter = getAdapter()
geckoPath = findGECKOroot;
adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM','TestGEMAdapter.m'));
end

function genes = coupledGenes(ecModel, ecRxn)
% The genes of the enzymes that ec reaction ecRxn is coupled to.
row = strcmp(ecModel.ec.rxns, ecRxn);
genes = ecModel.ec.genes(logical(ecModel.ec.rxnEnzMat(row,:)));
end
