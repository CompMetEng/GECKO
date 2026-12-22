%run this test case with the command
%results = runtests('sharedAccessionTests.m')

% The toy model: A is taken up (EXA, at most 10), B is secreted (EXB). R1
% (rule G1), R2 (G2), R3 (G1 and G2), R5 (G1 or G2) and R4 (G3) turn A into B.
% G1 and G2 are the genes of the UniProt accession P (mass 50000), G3 is the
% gene of the accession Q (mass 20000). With a kcat of 10 1/s the cost of one
% copy of P is 50000/(10*3600) = 1.3889 mg per mmol/gDCW/h and that of Q is
% 20000/(10*3600) = 0.5556. The protein pool holds 5 mg/gDCW.

function tests = sharedAccessionTests
    tests = functiontests(localfunctions);
end

function testMakeEcModelHasOneEnzymePerAccession_tc1010(testCase)
    % P has the genes G1 and G2, Q the gene G3: ec.enzymes is {P;Q} and ec.genes
    % {'G1;G2';'G3'}, in the order of the first gene. There is one prot_P and one
    % usage_prot_P, with the rule 'G1 or G2'. The copies of P are 1 in R1, R2 and
    % the two isozymes of R5 (G1 or G2), and 2 in R3 (G1 and G2); R4 has Q once.
    m = buildToy(testCase, false);
    verifyEqual(testCase, m.ec.enzymes, {'P';'Q'})
    verifyEqual(testCase, m.ec.genes, {'G1;G2';'G3'})
    verifyEqual(testCase, m.ec.mw, [50000; 20000])
    verifyEqual(testCase, m.ec.concs, [NaN; NaN])
    verifyEqual(testCase, sum(strcmp(m.mets, 'prot_P')), 1)
    verifyEqual(testCase, sum(strcmp(m.rxns, 'usage_prot_P')), 1)
    verifyEqual(testCase, m.grRules{strcmp(m.rxns, 'usage_prot_P')}, 'G1 or G2')
    verifyEqual(testCase, m.grRules{strcmp(m.rxns, 'usage_prot_Q')}, 'G3')
    verifyEqual(testCase, copies(m, 'R1'), [1 0])
    verifyEqual(testCase, copies(m, 'R2'), [1 0])
    verifyEqual(testCase, copies(m, 'R3'), [2 0])
    verifyEqual(testCase, copies(m, 'R4'), [0 1])
    verifyEqual(testCase, copies(m, 'R5_EXP_1'), [1 0])
    verifyEqual(testCase, copies(m, 'R5_EXP_2'), [1 0])
    g = m.rxnGeneMat(strcmp(m.rxns, 'usage_prot_P'), :);
    verifyEqual(testCase, sort(m.genes(logical(g))), {'G1';'G2'})
end

function testSharedAccessionCostsAddUpInTheProteinPool_tc1011(testCase)
    % Only R1 open: v = 5/1.3889 = 3.6. Only R3 open (two copies of P): cost
    % 2.7778, v = 1.8. R1 and R2 open: they share the one enzyme, v1 + v2 = 3.6.
    m = withKcat(buildToy(testCase, false));
    verifyEqual(testCase, full(m.S(strcmp(m.mets, 'prot_P'), strcmp(m.rxns, 'R1'))), -50000/36000, 'AbsTol', 1e-12)
    verifyEqual(testCase, full(m.S(strcmp(m.mets, 'prot_P'), strcmp(m.rxns, 'R3'))), -2*50000/36000, 'AbsTol', 1e-12)
    verifyEqual(testCase, maxProduct(m, {'R2','R3','R4','R5_EXP_1','R5_EXP_2'}), 3.6, 'AbsTol', 1e-6)
    verifyEqual(testCase, maxProduct(m, {'R1','R2','R4','R5_EXP_1','R5_EXP_2'}), 1.8, 'AbsTol', 1e-6)
    verifyEqual(testCase, maxProduct(m, {'R3','R4','R5_EXP_1','R5_EXP_2'}), 3.6, 'AbsTol', 1e-6)
end

function testSharedAccessionConcentrationIsOneValue_tc1012(testCase)
    % A measured P of 1.0 mg/gDCW caps usage_prot_P at 1.0, whichever gene was
    % measured: R1 and R2 together give at most 1.0/1.3889 = 0.72.
    m = withKcat(buildToy(testCase, false));
    protData = struct('uniprotIDs', {{'P'}}, 'abundances', 1.0);
    m = fillEnzConcs(m, protData);
    verifyEqual(testCase, m.ec.concs, [1; NaN])
    m = constrainEnzConcs(m);
    verifyEqual(testCase, m.ub(strcmp(m.rxns, 'usage_prot_P')), 1)
    verifyEqual(testCase, maxProduct(m, {'R3','R4','R5_EXP_1','R5_EXP_2'}), 0.72, 'AbsTol', 1e-6)
end

function testGetSubsetEcModelKeepsTheEnzymeOfTheRemainingGene_tc1013(testCase)
    m = withKcat(buildToy(testCase, false));
    % Without G1: R1, R3 (needs G1) and the isozyme R5_EXP_1 go; the enzyme P
    % stays for G2, its entry is 'G2' and its usage rule 'G2'. R2 gives 3.6.
    smallGEM = struct('rxns', {{'EXA';'EXB';'R2';'R4';'R5'}}, 'genes', {{'G2';'G3'}});
    s = getSubsetEcModel(m, smallGEM);
    verifyFalse(testCase, any(ismember({'R1','R3','R5_EXP_1'}, s.rxns)))
    verifyTrue(testCase, all(ismember({'R2','R4','R5_EXP_2','usage_prot_P'}, s.rxns)))
    verifyEqual(testCase, s.grRules{strcmp(s.rxns, 'usage_prot_P')}, 'G2')
    verifyEqual(testCase, s.ec.enzymes, {'P';'Q'})
    verifyEqual(testCase, s.ec.genes, {'G2';'G3'})
    verifyEqual(testCase, sort(s.ec.rxns), {'R2';'R4';'R5_EXP_2'})
    verifyEqual(testCase, size(s.ec.rxnEnzMat), [3 2])
    verifyEqual(testCase, maxProduct(s, {'R4','R5_EXP_2'}), 3.6, 'AbsTol', 1e-6)
    % Without G2: R2, R3 and R5_EXP_2 go, the entry is 'G1', and R1 gives 3.6.
    smallGEM = struct('rxns', {{'EXA';'EXB';'R1';'R4';'R5'}}, 'genes', {{'G1';'G3'}});
    s = getSubsetEcModel(m, smallGEM);
    verifyFalse(testCase, any(ismember({'R2','R3','R5_EXP_2'}, s.rxns)))
    verifyEqual(testCase, s.ec.genes, {'G1';'G3'})
    verifyEqual(testCase, s.grRules{strcmp(s.rxns, 'usage_prot_P')}, 'G1')
    verifyEqual(testCase, maxProduct(s, {'R4','R5_EXP_1'}), 3.6, 'AbsTol', 1e-6)
    % Without G1 and G2: the enzyme P, prot_P and usage_prot_P are removed.
    smallGEM = struct('rxns', {{'EXA';'EXB';'R4'}}, 'genes', {{'G3'}});
    s = getSubsetEcModel(m, smallGEM);
    verifyEqual(testCase, s.ec.enzymes, {'Q'})
    verifyEqual(testCase, s.ec.genes, {'G3'})
    verifyEqual(testCase, s.ec.rxns, {'R4'})
    verifyEqual(testCase, size(s.ec.rxnEnzMat), [1 1])
    verifyFalse(testCase, any(strcmp(s.rxns, 'usage_prot_P')))
    verifyFalse(testCase, any(strcmp(s.mets, 'prot_P')))
end

function testEcFSEOFKnockOutOfOneGeneOfAnAccession_tc1014(testCase)
    % G1 and G2 (accession P) both make A into B, G1 with kcat 11 and G2 with kcat
    % 10; B goes to growth (BIO) or, through R3 (G3, accession Q), to the product
    % (EXC). The pool is 5. R1 is the cheaper route, so R1 carries the flux and
    % R2 none: the production is scanned from 0 to 0.9*2.75 = 2.475. The knock-out
    % of G1 blocks R1 only: R2 still gives 0.135 growth at production 2.475, so G1 is
    % not essential, and usage_prot_P stays open with the rule 'G2'.
    % The knock-out of G3 blocks R3, so no production is possible: essential.
    [m, adapter] = buildFseofToy(testCase);
    adapter.params.bioRxn = 'BIO';
    fseof = ecFSEOF(m, 'EXC', 'EXA', 'nSteps', 6, 'modelAdapter', adapter);
    g1 = strcmp(fseof.geneTargets(:,1), 'G1');
    g3 = strcmp(fseof.geneTargets(:,1), 'G3');
    verifyEqual(testCase, sum(g1), 1)
    verifyEqual(testCase, fseof.geneTargets{g1,4}, 'KD')
    verifyEmpty(testCase, fseof.geneTargets{g1,5})
    verifyEqual(testCase, fseof.geneTargets{g3,5}, 'essential')
end

function testGetReactionsFromEnzymeOfASharedAccession_tc1015(testCase)
    % P is used by R1, R2, R3 and the two isozymes of R5, no crash and no
    % missing reaction.
    m = buildToy(testCase, false);
    rxns = getReactionsFromEnzyme(m, 'P');
    verifyEqual(testCase, sort(rxns), {'R1';'R2';'R3';'R5_EXP_1';'R5_EXP_2'})
end

function testGetEnzymeUsageHasOneRowForASharedAccession_tc1016(testCase)
    % R1 and R2 carry 1 each: P is used for 2*1.3889 = 2.7778 mg/gDCW of a cap
    % of 3.0, so the capacity usage is 0.9259. There is one row for P (and one
    % for Q), not one for each gene.
    m = withKcat(buildToy(testCase, false));
    m = fillEnzConcs(m, struct('uniprotIDs', {{'P'}}, 'abundances', 3.0));
    m = constrainEnzConcs(m);
    m = setParam(m, 'ub', {'R3','R4','R5_EXP_1','R5_EXP_2'}, 0);
    m = setParam(m, 'eq', {'R1','R2'}, 1);
    m = setParam(m, 'obj', 'EXB', 1);
    sol = solveLP(m);
    usageData = getEnzymeUsage(m, sol.x);
    verifyEqual(testCase, usageData.protID, {'P';'Q'})
    verifyEqual(testCase, usageData.absUsage(1), 2*50000/36000, 'AbsTol', 1e-6)
    verifyEqual(testCase, usageData.capUsage(1), 2*50000/36000/3.0, 'AbsTol', 1e-6)
end

function testIsozymeCoverageOfAnAccessionWithTwoGenes_tc1017(testCase)
    % R5 is 'G1 or G2': two isozymes with the same enzyme P. P is measured, so
    % both are measured and there is no partial coverage. zeroUnmeasuredIsozymes
    % leaves usage_prot_P at its cap of 1.0.
    m = buildToy(testCase, false);
    m = fillEnzConcs(m, struct('uniprotIDs', {{'P'}}, 'abundances', 1.0));
    m = constrainEnzConcs(m);
    [coverage, zeroable] = getIsozymeCoverage(m);
    verifyEqual(testCase, height(coverage), 0)
    verifyEmpty(testCase, zeroable)
    [m, changed] = zeroUnmeasuredIsozymes(m);
    verifyEqual(testCase, height(changed), 0)
    verifyEqual(testCase, m.ub(strcmp(m.rxns, 'usage_prot_P')), 1)
end

function testApplyComplexDataOneAccessionIsOneSubunit_tc1018(testCase)
    % R3 has two copies of P (G1 and G2). Complex Portal lists P x 2, x 4 and x 1:
    % the stoichiometry replaces the number of copies, also when it is lower, and
    % the S coefficient of prot_P follows (-4*1.3889 = -5.5556 for 4 copies).
    adapter = toyAdapter(testCase);
    ec.geckoLight = false;
    ec.rxns = {'R3'};
    ec.genes = {'G1;G2'; 'G3'};
    ec.enzymes = {'P'; 'Q'};
    ec.rxnEnzMat = [2 0];
    for stoich = [2 4 1]
        cd = struct('complexID', 'C1', 'name', 'c', 'species', 's', 'geneName', {{'G1','G2'}}, ...
            'protID', {{'P'}}, 'stochiometry', stoich, 'defined', 1);
        model.ec = ec;
        model = applyComplexData(model, 'complexInfo', cd, 'modelAdapter', adapter, 'verbose', false);
        verifyEqual(testCase, model.ec.rxnEnzMat, [stoich 0])
    end
    m = buildToy(testCase, false);
    cd = struct('complexID', 'C1', 'name', 'c', 'species', 's', 'geneName', {{'G1','G2'}}, ...
        'protID', {{'P'}}, 'stochiometry', 4, 'defined', 1);
    m = applyComplexData(m, 'complexInfo', cd, 'modelAdapter', adapter, 'verbose', false);
    verifyEqual(testCase, copies(m, 'R3'), [4 0])
    m = withKcat(m);
    verifyEqual(testCase, full(m.S(strcmp(m.mets, 'prot_P'), strcmp(m.rxns, 'R3'))), -4*50000/36000, 'AbsTol', 1e-12)
end

function testAddNewRxnsToECNewGeneOfAnExistingAccessionJoinsIt_tc1019(testCase)
    % G9 has the accession P: it joins the enzyme (entry 'G1;G2;G9', usage rule
    % 'G1 or G2 or G9'), no enzyme, metabolite or usage reaction is added, and the
    % new reaction R6 is coupled to P once: its S coefficient is -1.3889.
    [m, adapter] = buildToy(testCase, false);
    nRxns = numel(m.rxns);
    newRxns.rxns = {'R6'}; newRxns.rxnNames = {'R6'};
    newRxns.equations = {'A[e] => B[c]'}; newRxns.grRules = {'G9'};
    newEnzymes.enzymes = {'P'}; newEnzymes.genes = {'G9'}; newEnzymes.mw = 50000;
    [m, ~, enzAdded] = addNewRxnsToEC(m, newRxns, newEnzymes, adapter);
    verifyEmpty(testCase, enzAdded)
    verifyEqual(testCase, m.ec.enzymes, {'P';'Q'})
    verifyEqual(testCase, m.ec.genes, {'G1;G2;G9';'G3'})
    verifyEqual(testCase, m.ec.mw, [50000; 20000])
    verifyEqual(testCase, size(m.ec.rxnEnzMat, 2), 2)
    verifyEqual(testCase, sum(strcmp(m.mets, 'prot_P')), 1)
    verifyEqual(testCase, numel(m.rxns), nRxns + 1)
    verifyEqual(testCase, m.grRules{strcmp(m.rxns, 'usage_prot_P')}, 'G1 or G2 or G9')
    verifyTrue(testCase, any(strcmp(m.genes, 'G9')))
    verifyEqual(testCase, copies(m, 'R6'), [1 0])
    m = withKcat(m);
    verifyEqual(testCase, full(m.S(strcmp(m.mets, 'prot_P'), strcmp(m.rxns, 'R6'))), -50000/36000, 'AbsTol', 1e-12)
    % A different mass gives a warning and the mass of the model stays
    newRxns.rxns = {'R7'}; newRxns.rxnNames = {'R7'}; newRxns.grRules = {'G8'};
    newEnzymes.genes = {'G8'}; newEnzymes.mw = 60000;
    m = verifyWarning(testCase, @() addNewRxnsToEC(m, newRxns, newEnzymes, adapter), 'addNewRxnsToEC:mw');
    verifyEqual(testCase, m.ec.mw, [50000; 20000])
    verifyEqual(testCase, m.ec.genes{1}, 'G1;G2;G8;G9')
end

function testAddNewRxnsToECTwoNewGenesOfOneNewAccessionAreOneEnzyme_tc1020(testCase)
    % G7 and G8 have the new accession N: one enzyme with the entry 'G7;G8', one
    % prot_N, one usage reaction with the rule 'G7 or G8'. R7 (G7 and G8) has 2
    % copies of N.
    [m, adapter] = buildToy(testCase, false);
    newRxns.rxns = {'R7'}; newRxns.rxnNames = {'R7'};
    newRxns.equations = {'A[e] => B[c]'}; newRxns.grRules = {'G7 and G8'};
    newEnzymes.enzymes = {'N';'N'}; newEnzymes.genes = {'G8';'G7'}; newEnzymes.mw = [30000; 30000];
    [m, ~, enzAdded] = addNewRxnsToEC(m, newRxns, newEnzymes, adapter);
    verifyEqual(testCase, enzAdded, {'N'})
    verifyEqual(testCase, m.ec.enzymes, {'P';'Q';'N'})
    verifyEqual(testCase, m.ec.genes, {'G1;G2';'G3';'G7;G8'})
    verifyEqual(testCase, m.ec.mw, [50000; 20000; 30000])
    verifyEqual(testCase, sum(strcmp(m.mets, 'prot_N')), 1)
    verifyEqual(testCase, sum(strcmp(m.rxns, 'usage_prot_N')), 1)
    verifyEqual(testCase, m.grRules{strcmp(m.rxns, 'usage_prot_N')}, 'G7 or G8')
    verifyEqual(testCase, copies(m, 'R7'), [0 0 2])
end

function testSaveAndLoadKeepTheSharedAccession_tc1021(testCase)
    % The entry 'G1;G2' and the two copies of P in R3 survive saveEcModel and
    % loadEcModel without a warning, and a second save gives the same model.
    [m, adapter] = buildToy(testCase, false);
    m = withKcat(m);
    saveEcModel(m, 'a.yml', adapter);
    loaded = verifyWarningFree(testCase, @() loadEcModel('a.yml', adapter));
    verifyEqual(testCase, loaded.ec.enzymes, {'P';'Q'})
    verifyEqual(testCase, loaded.ec.genes, {'G1;G2';'G3'})
    verifyEqual(testCase, full(loaded.ec.rxnEnzMat), full(m.ec.rxnEnzMat))
    verifyEqual(testCase, full(loaded.S), full(m.S), 'AbsTol', 1e-8)
    saveEcModel(loaded, 'b.yml', adapter);
    models = fullfile(adapter.params.path, 'models');
    % The metaData of the toy model gets default bounds from loadEcModel
    content = @(name) extractAfter(fileread(fullfile(models, name)), '- metabolites:');
    verifyEqual(testCase, content('a.yml'), content('b.yml'))
end

function testMergeSharedEnzymesMergesAnOldModel_tc1022(testCase)
    % A model with one enzyme per gene has P twice (G1, G2), R3 as [1 1] and the
    % usage rule of the first gene. The merge gives the model of makeEcModel, with
    % the S matrix and the bounds unchanged.
    m = withKcat(buildToy(testCase, false));
    old = unmerge(m);
    merged = verifyWarning(testCase, @() mergeSharedEnzymes(old), 'mergeSharedEnzymes:merged');
    verifyEqual(testCase, merged.ec.enzymes, m.ec.enzymes)
    verifyEqual(testCase, merged.ec.genes, m.ec.genes)
    verifyEqual(testCase, merged.ec.mw, m.ec.mw)
    verifyEqual(testCase, merged.ec.sequence, m.ec.sequence)
    verifyEqual(testCase, merged.ec.concs, m.ec.concs)
    verifyEqual(testCase, full(merged.ec.rxnEnzMat), full(m.ec.rxnEnzMat))
    verifyEqual(testCase, merged.grRules{strcmp(merged.rxns, 'usage_prot_P')}, 'G1 or G2')
    g = merged.rxnGeneMat(strcmp(merged.rxns, 'usage_prot_P'), :);
    verifyEqual(testCase, sort(merged.genes(logical(g))), {'G1';'G2'})
    verifyEqual(testCase, merged.S, old.S)
    verifyEqual(testCase, [merged.lb merged.ub], [old.lb old.ub])
    % upgradeEcModel merges as well
    up = upgradeEcModel(old);
    verifyEqual(testCase, up.ec.enzymes, {'P';'Q'})
    verifyEqual(testCase, up.ec.genes, {'G1;G2';'G3'})
end

function testMergeSharedEnzymesRecoversTheCopies_tc1023(testCase)
    % A reader of YAML files keeps one of two equal keys, so R3 is [1 0 0] in the
    % file. The copies come from S: -S*kcat*3600/mw = 2.7778*10*3600/50000 = 2.
    % For R3 with kcat 0 and no S coefficient they come from the rule 'G1 and G2':
    % 2 genes of P. The rows of a light model are tested in tc1037.
    m = withKcat(buildToy(testCase, false));
    old = unmerge(m);
    old.ec.rxnEnzMat(strcmp(old.ec.rxns, 'R3'), :) = [1 0 0];
    merged = mergeSharedEnzymes(old);
    verifyEqual(testCase, copies(merged, 'R3'), [2 0])
    verifyEqual(testCase, copies(merged, 'R1'), [1 0])
    verifyEqual(testCase, copies(merged, 'R5_EXP_2'), [1 0])
    old.ec.kcat(strcmp(old.ec.rxns, 'R3')) = 0;
    old.S(strcmp(old.mets, 'prot_P'), strcmp(old.rxns, 'R3')) = 0;
    merged = mergeSharedEnzymes(old);
    verifyEqual(testCase, copies(merged, 'R3'), [2 0])
end

function testMergeSharedEnzymesConcentrationsAndMasses_tc1024(testCase)
    % One measured entry: its value. Two different values: the highest, with a
    % warning that names P. Masses within 1e-3 (50000 and 50010) give no warning,
    % masses further apart (50000 and 50100) one that names P.
    m = withKcat(buildToy(testCase, false));
    old = unmerge(m);
    old.ec.concs = [NaN; 2; NaN];
    merged = mergeSharedEnzymes(old);
    verifyEqual(testCase, merged.ec.concs, [2; NaN])
    old.ec.concs = [1; 3; NaN];
    verifyTrue(testCase, raisesWarning(@() mergeSharedEnzymes(old), 'mergeSharedEnzymes:concs'))
    merged = mergeSharedEnzymes(old);
    verifyEqual(testCase, merged.ec.concs, [3; NaN])
    old.ec.mw = [50000; 50010; 20000];
    verifyFalse(testCase, raisesWarning(@() mergeSharedEnzymes(old), 'mergeSharedEnzymes:mw'))
    merged = mergeSharedEnzymes(old);
    verifyEqual(testCase, merged.ec.mw, [50000; 20000])
    old.ec.mw = [50000; 50100; 20000];
    verifyTrue(testCase, raisesWarning(@() mergeSharedEnzymes(old), 'mergeSharedEnzymes:mw'))
end

function testLoadAndSaveEcModelMergeAnOldFile_tc1025(testCase)
    % A file with the accession P twice loads with one enzyme P, the entry 'G1;G2', and 2 copies in R3 (from S), with the
    % warning that names the number of merged accessions. saveEcModel merges an
    % old model before it writes it, and leaves the model of the caller alone.
    [m, adapter] = buildToy(testCase, false);
    m = withKcat(m);
    old = unmerge(m);
    writeYAMLmodel(old, fullfile(adapter.params.path, 'models', 'old.yml'));
    loaded = verifyWarning(testCase, @() loadEcModel('old.yml', adapter), 'mergeSharedEnzymes:merged');
    verifyEqual(testCase, loaded.ec.enzymes, {'P';'Q'})
    verifyEqual(testCase, loaded.ec.genes, {'G1;G2';'G3'})
    verifyEqual(testCase, copies(loaded, 'R3'), [2 0])
    verifyEqual(testCase, full(loaded.S), full(old.S), 'AbsTol', 1e-8)
    verifyEqual(testCase, loaded.grRules{strcmp(loaded.rxns, 'usage_prot_P')}, 'G1 or G2')
    saveEcModel(old, 'saved.yml', adapter);
    verifyEqual(testCase, old.ec.enzymes, {'P';'P';'Q'})
    saved = readYAMLmodel(fullfile(adapter.params.path, 'models', 'saved.yml'));
    verifyEqual(testCase, saved.ec.enzymes, {'P';'Q'})
end

function testMergeSharedEnzymesLeavesAModelWithoutRepeatsAlone_tc1026(testCase)
    % Every gene has its own accession: ec.enzymes and ec.genes are the three
    % genes in order, the usage rules are the gene ids, R3 has [1 1 0], and the
    % merge returns the model as it is, without a warning and without output.
    uniprot = sprintf('P\tG1\t\t50000\tMAAA\nQ\tG2\t\t20000\tMBBB\nR\tG3\t\t30000\tMCCC\n');
    m = buildToy(testCase, false, uniprot);
    verifyEqual(testCase, m.ec.enzymes, {'P';'Q';'R'})
    verifyEqual(testCase, m.ec.genes, {'G1';'G2';'G3'})
    verifyEqual(testCase, m.ec.mw, [50000; 20000; 30000])
    verifyEqual(testCase, m.grRules{strcmp(m.rxns, 'usage_prot_Q')}, 'G2')
    verifyEqual(testCase, copies(m, 'R3'), [1 1 0])
    verifyEqual(testCase, copies(m, 'R5_EXP_2'), [0 1 0])
    lastwarn('');
    output = evalc('again = mergeSharedEnzymes(m);');
    verifyEqual(testCase, again, m)
    verifyEmpty(testCase, output)
    verifyEmpty(testCase, lastwarn)
end

function testMakeEcModelGeneOrderInTheDatabaseDoesNotMatter_tc1027(testCase)
    % The entry of P lists its genes as 'G2; G1': ec.genes is still 'G1;G2'
    % and the model is the one of the order 'G1; G2'.
    a = buildToy(testCase, false);
    b = buildToy(testCase, false, sprintf('P\tG2; G1\t\t50000\tMAAA\nQ\tG3\t\t20000\tMBBB\n'));
    verifyEqual(testCase, b.ec, a.ec)
    verifyEqual(testCase, b.S, a.S)
    verifyEqual(testCase, b.grRules, a.grRules)
end

function testMakeEcModelUniprotMassBeforeKeggMass_tc1028(testCase)
    % G2 is in UniProt (50000, MAAA), G1 only in KEGG with the same accession P
    % (49000, MKEG): the UniProt value counts although G1 comes first. When both
    % genes only come from KEGG, the value of the first gene counts.
    uniprot = sprintf('P\tG2\t\t50000\tMAAA\nQ\tG3\t\t20000\tMBBB\n');
    kegg = sprintf('P,G1,G1,,49000,"",MKEG\n');
    m = buildToy(testCase, false, uniprot, kegg);
    verifyEqual(testCase, m.ec.genes, {'G1;G2';'G3'})
    verifyEqual(testCase, m.ec.mw, [50000; 20000])
    verifyEqual(testCase, m.ec.sequence, {'MAAA';'MBBB'})
    uniprot = sprintf('Q\tG3\t\t20000\tMBBB\n');
    kegg = sprintf('P,G2,G2,,48000,"",MKE2\nP,G1,G1,,49000,"",MKE1\n');
    m = buildToy(testCase, false, uniprot, kegg);
    verifyEqual(testCase, m.ec.genes, {'G1;G2';'G3'})
    verifyEqual(testCase, m.ec.mw, [49000; 20000])
    verifyEqual(testCase, m.ec.sequence, {'MKE1';'MBBB'})
end

function testMakeEcModelAccessionWithThreeGenes_tc1029(testCase)
    % P has G1, G2 and G3: one enzyme with the entry 'G1;G2;G3', the usage rule
    % 'G1 or G2 or G3', 2 copies in R3 (G1 and G2) and 1 in R4 (G3).
    m = buildToy(testCase, false, sprintf('P\tG1;G2;G3\t\t50000\tMAAA\n'));
    verifyEqual(testCase, m.ec.enzymes, {'P'})
    verifyEqual(testCase, m.ec.genes, {'G1;G2;G3'})
    verifyEqual(testCase, m.grRules{strcmp(m.rxns, 'usage_prot_P')}, 'G1 or G2 or G3')
    verifyEqual(testCase, copies(m, 'R3'), 2)
    verifyEqual(testCase, copies(m, 'R4'), 1)
    verifyEqual(testCase, sum(strcmp(m.mets, 'prot_P')), 1)
end

function testMakeEcModelGeneIdWithSemicolonStops_tc1030(testCase)
    % KEGG lists the gene 'G1;X', which has an enzyme: ec.genes could not tell it
    % from the genes G1 and X of one enzyme.
    model = toyModel({'G1;X';'G2';'G3'}, {'EXA';'R2';'R4';'EXB'}, {'';'G2';'G3';''}, ...
        {'=> A[e]';'A[e] => B[c]';'A[e] => B[c]';'B[c] =>'});
    uniprot = sprintf('P\tG2\t\t50000\tMAAA\nQ\tG3\t\t20000\tMBBB\n');
    kegg = sprintf('PK,G1;X,G1;X,,1000,"",MKKK\n');
    adapter = toyAdapter(testCase, uniprot, kegg);
    verifyError(testCase, @() makeEcModel(model, false, adapter), 'makeEcModel:geneIdWithSemicolon')
    [m, adapter] = buildToy(testCase, false);
    newRxns.rxns = {'R6'}; newRxns.rxnNames = {'R6'};
    newRxns.equations = {'A[e] => B[c]'}; newRxns.grRules = {'G9'};
    newEnzymes.enzymes = {'P'}; newEnzymes.genes = {'G9;x'}; newEnzymes.mw = 50000;
    verifyError(testCase, @() addNewRxnsToEC(m, newRxns, newEnzymes, adapter), 'addNewRxnsToEC:geneIdWithSemicolon')
end

function testGetECfromDatabaseLooksUpAllGenesOfAnEnzyme_tc1031(testCase)
    % The entry 'G4;G5' is one enzyme; only G5 is in UniProt (EC 1.1.2.1). The
    % reaction gets the one EC number, and an entry with both genes in the
    % database gives it once.
    uniprot = sprintf('Entry\tGene Names\tEC number\tMass\tSequence\nP4\tG5\t1.1.2.1\t40000\tMDFM\n');
    adapter = projectAdapter(testCase, {'uniprot.tsv', uniprot; 'kegg.tsv', sprintf('PX,GX,GX,,1000,"",M\n')});
    model.genes = {'G4';'G5'};
    model.ec.geckoLight = false;
    model.ec.rxns = {'R3'};
    model.ec.genes = {'G4;G5'};
    model.ec.enzymes = {'P4'};
    model.ec.rxnEnzMat = 1;
    model.ec.eccodes = {''};
    model = getECfromDatabase(model, 'modelAdapter', adapter, 'action', 'ignore');
    verifyEqual(testCase, model.ec.eccodes, {'1.1.2.1'})
    uniprot = sprintf('Entry\tGene Names\tEC number\tMass\tSequence\nP4\tG4; G5\t1.1.2.1\t40000\tMDFM\n');
    adapter = projectAdapter(testCase, {'uniprot.tsv', uniprot; 'kegg.tsv', sprintf('PX,GX,GX,,1000,"",M\n')});
    model.ec.eccodes = {''};
    model = getECfromDatabase(model, 'modelAdapter', adapter, 'action', 'ignore');
    verifyEqual(testCase, model.ec.eccodes, {'1.1.2.1'})
end

function testLightModelWithASharedAccession_tc1032(testCase)
    % Light model: R5 (G1 or G2) has two isozyme rows with P once each, R3 (G1 and
    % G2) one row with P twice. The pool coefficient is the cheapest isozyme:
    % -50000/(10*3600) = -1.3889 for R5 and -2*50000/(10*3600) = -2.7778 for R3.
    m = buildToy(testCase, true);
    verifyEqual(testCase, m.ec.enzymes, {'P';'Q'})
    verifyEqual(testCase, m.ec.genes, {'G1;G2';'G3'})
    verifyEqual(testCase, copies(m, '001_R5'), [1 0])
    verifyEqual(testCase, copies(m, '002_R5'), [1 0])
    verifyEqual(testCase, copies(m, '001_R3'), [2 0])
    m = withKcat(m);
    pool = strcmp(m.mets, 'prot_pool');
    verifyEqual(testCase, full(m.S(pool, strcmp(m.rxns, 'R5'))), -50000/36000, 'AbsTol', 1e-12)
    verifyEqual(testCase, full(m.S(pool, strcmp(m.rxns, 'R3'))), -2*50000/36000, 'AbsTol', 1e-12)
    verifyEqual(testCase, maxProduct(m, {'R1','R2','R4','R5'}), 1.8, 'AbsTol', 1e-6)
end

function testGetSubsetEcModelLightRowOfAnIsozymeThatNeedsARemovedGene_tc1033(testCase)
    % The light rows of P: R1 and R5 (isozyme 1) need G1, R2 and R5 (isozyme 2)
    % need G2, R3 needs both. Without G1 the rows 001_R1, 001_R5 and 001_R3 go,
    % the entry of P is 'G2', and 002_R5 and R2 stay.
    m = buildToy(testCase, true);
    smallGEM = struct('rxns', {m.rxns}, 'genes', {{'G2';'G3'}});
    s = getSubsetEcModel(m, smallGEM);
    verifyEqual(testCase, s.ec.genes, {'G2';'G3'})
    verifyFalse(testCase, any(ismember({'001_R1','001_R5','001_R3'}, s.ec.rxns)))
    verifyTrue(testCase, all(ismember({'001_R2','002_R5','001_R4'}, s.ec.rxns)))
    verifyEqual(testCase, size(s.ec.rxnEnzMat, 1), numel(s.ec.rxns))
end

function testLightTutorialModelMergesItsSharedAccessions_tc1034(testCase)
    % The shipped light human ecModel has 2422 enzymes; P0DUB6 has 3 genes and
    % P12532 has 2. The merge gives 2419 enzymes, the genes joined and sorted, and
    % an unchanged S matrix.
    file = fullfile(findGECKOroot, 'tutorials', 'light_ecModel', 'models', 'ecModel.yml');
    model = readYAMLmodel(file);
    verifyEqual(testCase, numel(model.ec.enzymes), 2422)
    merged = verifyWarning(testCase, @() mergeSharedEnzymes(model), 'mergeSharedEnzymes:merged');
    verifyEqual(testCase, numel(merged.ec.enzymes), 2419)
    verifyEqual(testCase, numel(unique(merged.ec.enzymes)), 2419)
    verifyEqual(testCase, merged.S, model.S)
    genes = strsplit(merged.ec.genes{strcmp(merged.ec.enzymes, 'P0DUB6')}, ';');
    verifyEqual(testCase, numel(genes), 3)
    verifyEqual(testCase, genes, sort(genes))
    verifyEqual(testCase, numel(strsplit(merged.ec.genes{strcmp(merged.ec.enzymes, 'P12532')}, ';')), 2)
end

function testGetSubsetEcModelTwiceOfALightModel_tc1035(testCase)
    % R has the rule 'G3 or G1 or G2': rows 001_R (Q), 002_R (P by G1) and 003_R (P
    % by G2). Without G3 the rows 002_R and 003_R are left and the rule has two
    % isozymes, so the number of a row is no longer the position in the rule.
    % Without G1 in the second step 003_R is left.
    m = lightToy(testCase, 'G3 or G1 or G2');
    verifyEqual(testCase, m.ec.rxns, {'001_R';'002_R';'003_R'})
    first = getSubsetEcModel(m, struct('rxns', {{'EXA';'R';'EXB'}}, 'genes', {{'G1';'G2'}}));
    verifyEqual(testCase, first.ec.rxns, {'002_R';'003_R'})
    second = getSubsetEcModel(first, struct('rxns', {{'EXA';'R';'EXB'}}, 'genes', {{'G2'}}));
    verifyEqual(testCase, second.ec.rxns, {'003_R'})
    verifyEqual(testCase, second.ec.genes, {'G2'})
    verifyEqual(testCase, copies(second, '003_R'), 1)
end

function testGetSubsetEcModelLightIsozymeWithoutAnEnzyme_tc1036(testCase)
    % G9 has no entry in the databases, so the row 002_R of 'G1 or G9' has no
    % enzyme, and 002_R of 'G1 or (G1 and G9)' has P only. Both rows need G9 and go
    % with it; 001_R stays.
    for rule = {'G1 or G9', 'G1 or (G1 and G9)'}
        m = lightToy(testCase, rule{1});
        verifyEqual(testCase, m.ec.rxns, {'001_R';'002_R'})
        s = getSubsetEcModel(m, struct('rxns', {{'EXA';'R';'EXB'}}, 'genes', {{'G1'}}));
        verifyEqual(testCase, s.ec.rxns, {'001_R'})
    end
end

function testMergeSharedEnzymesLightCopiesFromTheRule_tc1037(testCase)
    % A reader keeps one value of P for a row that lists it twice. The row 001_R3
    % (G1 and G2) gets 2 copies from its isozyme, the other rows keep 1. The pool
    % coefficient of R3 is then 2*50000/36000 when the kcats are applied again.
    m = withKcat(buildToy(testCase, true));
    old = unmerge(m);
    old.ec.rxnEnzMat(strcmp(old.ec.rxns, '001_R3'), :) = [1 0 0];
    merged = mergeSharedEnzymes(old);
    verifyEqual(testCase, full(merged.ec.rxnEnzMat), full(m.ec.rxnEnzMat))
    merged = applyKcatConstraints(merged);
    verifyEqual(testCase, full(merged.S(strcmp(merged.mets, 'prot_pool'), strcmp(merged.rxns, 'R3'))), ...
        -2*50000/36000, 'AbsTol', 1e-12)
end

function testMergeSharedEnzymesTakesTheFirstKnownMassAndSequence_tc1038(testCase)
    % The first entry of P has no molecular weight and no sequence: those of the
    % second entry are used, without a warning.
    old = unmerge(withKcat(buildToy(testCase, false)));
    old.ec.mw(1) = NaN;
    old.ec.sequence{1} = '';
    verifyFalse(testCase, raisesWarning(@() mergeSharedEnzymes(old), 'mergeSharedEnzymes:mw'))
    merged = mergeSharedEnzymes(old);
    verifyEqual(testCase, merged.ec.mw, [50000; 20000])
    verifyEqual(testCase, merged.ec.sequence, {'MAAA';'MBBB'})
    verifyEqual(testCase, copies(merged, 'R3'), [2 0])
end

function testEcFSEOFOfALightModel_tc1039(testCase)
    % The model of tc1014 as a light ecModel, without usage reactions: G3 is needed
    % for the product and is essential, G1 is not, as R2 (G2) replaces R1.
    [m, adapter] = buildFseofToy(testCase, true);
    adapter.params.bioRxn = 'BIO';
    fseof = ecFSEOF(m, 'EXC', 'EXA', 'nSteps', 6, 'modelAdapter', adapter);
    g1 = strcmp(fseof.geneTargets(:,1), 'G1');
    g3 = strcmp(fseof.geneTargets(:,1), 'G3');
    verifyEqual(testCase, sum(g1), 1)
    verifyEqual(testCase, sum(g3), 1)
    verifyEmpty(testCase, fseof.geneTargets{g1,5})
    verifyEqual(testCase, fseof.geneTargets{g3,5}, 'essential')
end

%% Helpers

function m = lightToy(testCase, rule)
    % Light ecModel with one reaction R (A -> B) with the rule; G9 has no enzyme
    model = toyModel({'G1';'G2';'G3';'G9'}, {'EXA';'R';'EXB'}, {'';rule;''}, ...
        {'=> A[e]';'A[e] => B[c]';'B[c] =>'});
    m = withKcat(makeEcModel(model, true, toyAdapter(testCase)));
end

function [m, adapter] = buildToy(testCase, light, uniprot, kegg)
    % The ecModel of the toy model, without kcats
    if nargin < 3
        uniprot = sprintf('P\tG1;G2\t\t50000\tMAAA\nQ\tG3\t\t20000\tMBBB\n');
    end
    if nargin < 4
        kegg = sprintf('PX,GX,GX,,1000,"",MKKK\n');
    end
    adapter = toyAdapter(testCase, uniprot, kegg);
    model = toyModel({'G1';'G2';'G3'}, {'EXA';'R1';'R2';'R3';'R4';'R5';'EXB'}, ...
        {'';'G1';'G2';'G1 and G2';'G3';'G1 or G2';''}, ...
        {'=> A[e]';'A[e] => B[c]';'A[e] => B[c]';'A[e] => B[c]';'A[e] => B[c]';'A[e] => B[c]';'B[c] =>'});
    m = makeEcModel(model, light, adapter);
end

function [m, adapter] = buildFseofToy(testCase, light)
    % A -> B by R1 (G1) or R2 (G2); B -> growth (BIO) or B -> C by R3 (G3), C -> EXC
    if nargin < 2
        light = false;
    end
    adapter = toyAdapter(testCase);
    model = toyModel({'G1';'G2';'G3'}, {'EXA';'R1';'R2';'R3';'BIO';'EXC'}, ...
        {'';'G1';'G2';'G3';'';''}, ...
        {'=> A[e]';'A[e] => B[c]';'A[e] => B[c]';'B[c] => C[c]';'B[c] =>';'C[c] =>'}, ...
        {'A';'B';'C'}, [1;2;2]);
    m = makeEcModel(model, light, adapter);
    m.ec.kcat(:) = 10;
    m.ec.kcat(ismember(m.ec.rxns, {'R1';'001_R1'})) = 11;
    m.ec.source(:) = {'manual'};
    m = applyKcatConstraints(m);
    m.ub(strcmp(m.rxns, 'prot_pool_exchange')) = 5;
end

function model = toyModel(genes, rxns, grRules, equations, metNames, metComps)
    % A RAVEN model with the reactions, in the form of getGeckoTestModel
    if nargin < 5
        metNames = {'A';'B'};
        metComps = [1;2];
    end
    model = struct();
    model.id = 'toy';
    model.name = 'toy';
    model.annotation.defaultLB = -Inf;
    model.annotation.defaultUB = Inf;
    model.date = datestr(now,29);
    model.description = '';
    model.version = '';
    model.rxns = {};
    model.S = [];
    model.rev = [];
    model.metNames = metNames;
    model.comps = {'e';'c'};
    model.compNames = model.comps;
    model.metComps = metComps;
    model.mets = strcat(model.metNames, model.comps(model.metComps));
    model.grRules = {};
    model.rxnGeneMat = [];
    model.genes = genes;
    model.ub = [];
    model.lb = [];
    toAdd.rxns = rxns;
    toAdd.grRules = grRules;
    toAdd.equations = equations;
    model = addRxns(model, toAdd, 3);
    model.geneShortNames = model.genes;
    model.c = zeros(numel(model.rxns),1);
    model.rxnNames = model.rxns;
    model.b = zeros(numel(model.mets),1);
    model.lb = zeros(numel(model.rxns),1);
    model.ub = repmat(1000, numel(model.rxns), 1);
    model.ub(strcmp(model.rxns,'EXA')) = 10;
end

function adapter = toyAdapter(testCase, uniprot, kegg)
    % The test adapter with a temporary project: data/uniprot.tsv (rows without
    % the header), data/kegg.tsv and a models folder
    if nargin < 2
        uniprot = sprintf('P\tG1;G2\t\t50000\tMAAA\nQ\tG3\t\t20000\tMBBB\n');
    end
    if nargin < 3
        kegg = sprintf('PX,GX,GX,,1000,"",MKKK\n');
    end
    addpath(fullfile(findGECKOroot,'test','unit_tests','ecTestGEM'));
    adapter = ModelAdapterManager.getAdapter(fullfile(findGECKOroot,'test','unit_tests','ecTestGEM','TestGEMAdapter.m'));
    project = tempname;
    mkdir(fullfile(project,'data'));
    mkdir(fullfile(project,'models'));
    testCase.addTeardown(@() rmdir(project,'s'))
    writeText(fullfile(project,'data','uniprot.tsv'), [sprintf('Entry\tGene Names\tEC number\tMass\tSequence\n') uniprot]);
    writeText(fullfile(project,'data','kegg.tsv'), kegg);
    adapter.params.path = project;
end

function adapter = projectAdapter(testCase, files)
    % Temporary project folder with data/<name> files; files is an n-by-2 cell array {name, text}
    addpath(fullfile(findGECKOroot,'test','unit_tests','ecTestGEM'));
    adapter = ModelAdapterManager.getAdapter(fullfile(findGECKOroot,'test','unit_tests','ecTestGEM','TestGEMAdapter.m'));
    project = tempname;
    mkdir(fullfile(project,'data'));
    testCase.addTeardown(@() rmdir(project,'s'))
    for k = 1:size(files,1)
        writeText(fullfile(project,'data',files{k,1}), files{k,2});
    end
    adapter.params.path = project;
end

function writeText(file, text)
    fid = fopen(file,'w');
    fprintf(fid,'%s',text);
    fclose(fid);
end

function m = withKcat(m)
    % kcat 10 1/s for every reaction, applied; a protein pool of 5 mg/gDCW
    m.ec.kcat(:) = 10;
    m.ec.source(:) = {'manual'};
    m = applyKcatConstraints(m);
    m.ub(strcmp(m.rxns, 'prot_pool_exchange')) = 5;
end

function v = maxProduct(m, closed)
    % The highest flux of EXB when the reactions in closed have the upper bound 0
    m = setParam(m, 'ub', closed, 0);
    m = setParam(m, 'obj', 'EXB', 1);
    sol = solveLP(m);
    v = sol.x(strcmp(m.rxns, 'EXB'));
end

function c = copies(m, ecRxn)
    % The row of ec.rxnEnzMat of an ec reaction, as a full vector
    c = full(m.ec.rxnEnzMat(strcmp(m.ec.rxns, ecRxn), :));
end

function tf = raisesWarning(fcn, id)
    % True when fcn gives the warning id (the warning is turned into an error)
    state = warning('error', id);
    cleanup = onCleanup(@() warning(state));
    try
        fcn();
        tf = false;
    catch ME
        tf = strcmp(ME.identifier, id);
    end
    clear cleanup
end

function old = unmerge(m)
    % The structure with one enzyme per gene. P is split in P (G1)
    % and P (G2), and the rows are coupled by their rule; the usage rule is the
    % first gene. For a light model the rows are the ec rows of the model.
    old = m;
    old.ec.enzymes  = {'P';'P';'Q'};
    old.ec.genes    = {'G1';'G2';'G3'};
    old.ec.mw       = [50000; 50000; 20000];
    old.ec.sequence = {'MAAA';'MAAA';'MBBB'};
    old.ec.concs    = nan(3,1);
    ids  = {'R1','R2','R3','R4','R5_EXP_1','R5_EXP_2','001_R1','001_R2','001_R3','001_R4','001_R5','002_R5'};
    rows = [1 0 0; 0 1 0; 1 1 0; 0 0 1; 1 0 0; 0 1 0; 1 0 0; 0 1 0; 1 1 0; 0 0 1; 1 0 0; 0 1 0];
    mat = zeros(numel(m.ec.rxns), 3);
    for r = 1:numel(m.ec.rxns)
        mat(r,:) = rows(strcmp(ids, m.ec.rxns{r}), :);
    end
    old.ec.rxnEnzMat = mat;
    usage = strcmp(m.rxns, 'usage_prot_P');
    if any(usage)
        old.grRules{usage} = 'G1';
        old.rxnGeneMat(usage,:) = 0;
        old.rxnGeneMat(usage, strcmp(m.genes, 'G1')) = 1;
    end
end
