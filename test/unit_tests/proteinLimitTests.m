%run this test case with the command
%results = runtests('proteinLimitTests.m')

function tests = proteinLimitTests
    tests = functiontests(localfunctions);
end

function testRelaxProteomicsGreedyModelWithoutSolution_tc1041(testCase)
    % Growth is forced to at least 8, which needs 0.8 mg/gDCW of E1, and E1
    % is limited to 0.5: there is no solution, so nothing is ranked or
    % relaxed. relaxEnzConcs raises E1 to 0.8.
    model = chainModel(0.5, 1000);
    model.lb(2) = 8;
    [result, relaxed] = verifyWarning(testCase, ...
        @() relaxProteomicsGreedy(model, 'minimalGrowth', 8), 'relaxProteomicsGreedy:infeasible');
    verifyFalse(testCase, result.converged)
    verifyEqual(testCase, result.finalGrowth, -Inf)
    verifyEmpty(testCase, fieldnames(result.relaxed))
    verifyEmpty(testCase, result.trace)
    verifyEqual(testCase, relaxed.ub, model.ub)
    [~, relaxed] = evalc('relaxEnzConcs(model, ''expGrowth'', 8, ''bioRxn'', ''growth'')');
    verifyEqual(testCase, relaxed.ub(3), 0.8, 'AbsTol', 1e-6)
    % Also for an expGrowth below the lower bound of the biomass reaction
    [~, relaxed] = evalc('relaxEnzConcs(model, ''expGrowth'', 5, ''bioRxn'', ''growth'')');
    verifyEqual(testCase, relaxed.ub(3), 0.8, 'AbsTol', 1e-6)
end

function testRelaxEnzConcsWithoutPoolLimit_tc1042(testCase)
    % With an infinite protein pool, growth 8 needs E1 raised from 0.5 to
    % 0.8 and the pool stays infinite, with either weight.
    model = chainModel(0.5, Inf); %#ok<NASGU>
    for weight = {'relative', 'absolute'}
        [~, relaxed, flexEnz] = evalc(['relaxEnzConcs(model, ''expGrowth'', 8, ''bioRxn'', ''growth'', ' ...
            '''weight'', ''' weight{1} ''')']);
        verifyEqual(testCase, flexEnz.uniprotIDs, {'E1'})
        verifyEqual(testCase, relaxed.ub(3), 0.8, 'AbsTol', 1e-6)
        verifyEqual(testCase, relaxed.ub(4), Inf)
    end
end

function testLoadProtDataEmptyOptionTakesItsDefault_tc1043(testCase)
    adapter = getTestAdapter();
    source.uniprotIDs = cellstr(strcat('P', string(1:40)))';
    source.abundances = [(1:40)', (1:40)'*1.1, (1:40)'*1.2];
    expected = loadProtData(3, 'protDataFile', source, 'modelAdapter', adapter);
    verifyNumElements(testCase, expected.uniprotIDs, 38)
    for option = {'filterData','minVal','maxRSD','maxMissing','cutLowest','addStdevs','zerosAsMeasured'}
        verifyEqual(testCase, loadProtData(3, 'protDataFile', source, 'modelAdapter', adapter, ...
            option{1}, []), expected, option{1})
    end
end

function testLoadProtDataStructColumnsMustMatchReplicates_tc1044(testCase)
    % The abundances of a loaded structure have one column per condition, so
    % the replicate numbers of the file do not apply to it.
    adapter = getTestAdapter();
    source.uniprotIDs = {'P1';'P2'};
    source.abundances = [1; 2];
    for replPerCond = {3, [1 1]}
        verifyError(testCase, @() loadProtData(replPerCond{1}, 'protDataFile', source, ...
            'modelAdapter', adapter), 'loadProtData:replicateMismatch')
    end
    source.abundances = [1 1; 2 2];
    verifyError(testCase, @() loadProtData(1, 'protDataFile', source, 'modelAdapter', adapter), ...
        'loadProtData:replicateMismatch')
end

function testCalculateFfactorPaxDBRows_tc1045(testCase)
    % f is 10*M1/(10*M1 + 30*M2) for the genes G1 and G2 with P1 in the
    % model; NA is not measured. A decimal comma, other text or a missing
    % column is an error.
    adapter = getTestAdapter();
    uniprotDB = loadDatabases('uniprot', adapter).uniprot;
    mw = uniprotDB.MW(1:2);
    folder = tempname; mkdir(folder);
    cleanup = onCleanup(@() rmdir(folder, 's'));
    file = fullfile(folder, 'paxDB.tsv');
    g = uniprotDB.genes(1:3);
    head = sprintf('#name: test\n#internal_id\tgene\tlevel\n');
    writeText(file, sprintf('%s1\t9.%s\t10\r\n2\t9.%s\t30\r\n3\t9.%s\tNA\r\n', head, g{:}));
    f = calculateFfactor([], 'protData', file, 'enzymes', uniprotDB.ID(1), 'modelAdapter', adapter);
    verifyEqual(testCase, f, 10*mw(1)/(10*mw(1) + 30*mw(2)), 'RelTol', 1e-12)
    % A file saved with a byte order mark and a quoted header line
    writeText(file, sprintf('%s"#description: a, b"\n1\t9.%s\t10\n2\t9.%s\t30\n', [char(65279) head], g{1:2}));
    verifyEqual(testCase, calculateFfactor([], 'protData', file, 'enzymes', uniprotDB.ID(1), ...
        'modelAdapter', adapter), f, 'RelTol', 1e-12)
    for row = {sprintf('2\t9.%s\t2,5', g{2}), sprintf('2\t9.%s\t<0.1', g{2}), sprintf('2\t9.%s', g{2})}
        writeText(file, sprintf('%s1\t9.%s\t10\n%s\n', head, g{1}, row{1}));
        verifyError(testCase, @() calculateFfactor([], 'protData', file, 'enzymes', ...
            uniprotDB.ID(1), 'modelAdapter', adapter), 'calculateFfactor:invalidRow')
    end
end

function testLevelComplexConcsReportsSmallConcentrations_tc1046(testCase)
    % A and B of 50 kDa with 1e-4 and 4e-4 mg/gDCW are both set to 2.5e-4
    model.rxns = {'R1'}; model.mets = {'m'};
    model.ec.geckoLight = false;
    model.ec.rxns = {'R1'};
    model.ec.enzymes = {'A';'B'};
    model.ec.genes = {'A';'B'};
    model.ec.mw = [5e4; 5e4];
    model.ec.concs = [1e-4; 4e-4];
    model.ec.rxnEnzMat = [1 1];
    [levelled, result] = levelComplexConcs(model);
    verifyEqual(testCase, levelled.ec.concs, [2.5e-4; 2.5e-4], 'RelTol', 1e-9)
    verifyEqual(testCase, sort(result.adjusted), {'A';'B'})
end

function testFillEnzConcsWarnsWithoutMatch_tc1047(testCase)
    model.ec.enzymes = {'P12345';'Q67890'};
    model.ec.concs = [1; 1];
    protData.uniprotIDs = {'P12345-2';'Q67890;P12345'};
    protData.abundances = [5; 6];
    filled = verifyWarning(testCase, @() fillEnzConcs(model, protData), 'fillEnzConcs:noMatch');
    verifyEqual(testCase, filled.ec.concs, [NaN; NaN])
    protData.uniprotIDs{2} = 'Q67890';
    filled = verifyWarningFree(testCase, @() fillEnzConcs(model, protData));
    verifyEqual(testCase, filled.ec.concs, [NaN; 6])
end

function testLightModelRaisesInFunctionsThatNeedUsageReactions_tc1048(testCase)
    adapter = getTestAdapter();
    model = makeEcModel(getGeckoTestModel(), true, adapter);
    model.ec.concs(:) = 1;
    verifyError(testCase, @() constrainEnzConcs(model), 'constrainEnzConcs:geckoLight')
    verifyError(testCase, @() relaxEnzConcs(model, 'expGrowth', 1, 'bioRxn', 'R5'), 'relaxEnzConcs:geckoLight')
    verifyError(testCase, @() flexibilizeEnzConcs(model, 'expGrowth', 1, 'modelAdapter', adapter), ...
        'flexibilizeEnzConcs:geckoLight')
    verifyError(testCase, @() getConcControlCoeffs(model), 'getConcControlCoeffs:geckoLight')
end

function testSetProtPoolSizeRefusesNegativeAndNaN_tc1049(testCase)
    model = chainModel(0.5, 100);
    for values = {-0.5, 0.5, 0.5; 0.5, NaN, 0.5; 0.5, 0.5, -1; Inf, 0, 0.5}'
        verifyError(testCase, @() setProtPoolSize(model, 'Ptot', values{1}, 'f', values{2}, ...
            'sigma', values{3}), 'setProtPoolSize:invalidValue')
    end
    model = setProtPoolSize(model, 'Ptot', Inf, 'f', 0.5, 'sigma', 0.5);
    verifyEqual(testCase, model.ub(4), Inf)
end

function model = chainModel(capE1, pool)
    % uptake -> A -> growth; one unit of growth takes 0.1 mg/gDCW of E1
    model.rxns = {'uptake';'growth';'usage_prot_E1';'prot_pool_exchange'};
    model.mets = {'A';'prot_E1';'prot_pool'};
    model.S = sparse([1 -1 0 0; 0 -0.1 1 0; 0 0 -1 1]);
    model.lb = zeros(4, 1);
    model.ub = [10; 1000; capE1; pool];
    model.c = [0; 1; 0; 0];
    model.b = zeros(3, 1);
    model.ec.enzymes = {'E1'};
    model.ec.concs = capE1;
    model.ec.geckoLight = false;
end

function adapter = getTestAdapter()
    adapter = ModelAdapterManager.getAdapter(fullfile(findGECKOroot,'test','unit_tests','ecTestGEM','TestGEMAdapter.m'));
end

function writeText(file, text)
    fid = fopen(file, 'w', 'n', 'UTF-8');
    fprintf(fid, '%s', text);
    fclose(fid);
end
