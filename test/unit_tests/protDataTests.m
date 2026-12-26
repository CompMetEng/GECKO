%run this test case with the command
%results = runtests('protDataTests.m')

function tests = protDataTests
    tests = functiontests(localfunctions);
end

function testLoadProtDataRsdFilterDropsWholeRow_tc0101(testCase)
    % A protein that exceeds maxRSD is discarded in every replicate, not
    % only in the first one.
    adapter = getTestAdapter();
    file = writeProteomics({'X1','X2','X3'}, [1 1 10; 5 5 5; 6 6 6]);
    protData = loadProtData(3, 'protDataFile', file, 'modelAdapter', adapter, ...
        'maxRSD', 1, 'addStdevs', 0, 'cutLowest', 0);
    verifyEqual(testCase, sort(protData.uniprotIDs), {'X2';'X3'})
    verifyEqual(testCase, sort(protData.abundances), [5;6])
end

function testLoadProtDataCutLowestIsUsed_tc0102(testCase)
    % The lowest cutLowest percent of the values of a condition is discarded.
    adapter = getTestAdapter();
    ids = strcat('P', string(1:40));
    values = repmat((1:40)', 1, 3);
    file = writeProteomics(cellstr(ids), values);
    p0  = loadProtData(3, 'protDataFile', file, 'modelAdapter', adapter, 'addStdevs', 0, 'cutLowest', 0);
    p5  = loadProtData(3, 'protDataFile', file, 'modelAdapter', adapter, 'addStdevs', 0);
    p20 = loadProtData(3, 'protDataFile', file, 'modelAdapter', adapter, 'addStdevs', 0, 'cutLowest', 20);
    verifyEqual(testCase, numel(p0.uniprotIDs), 40)
    verifyEqual(testCase, numel(p5.uniprotIDs), 38)
    verifyEqual(testCase, numel(p20.uniprotIDs), 32)
    verifyEqual(testCase, min(p20.abundances), 9)
end

function testLoadProtDataReplicateCountMustMatchColumns_tc0260(testCase)
    % replPerCond has to add up to the replicate columns of the file; columns
    % beyond the sum are not read silently.
    adapter = getTestAdapter();
    file = writeProteomics({'X1','X2'}, [1 2 3; 4 5 6]);
    verifyError(testCase, @() loadProtData(2, 'protDataFile', file, 'modelAdapter', adapter), ...
        'loadProtData:replicateMismatch')
    verifyError(testCase, @() loadProtData(4, 'protDataFile', file, 'modelAdapter', adapter), ...
        'loadProtData:replicateMismatch')
    protData = loadProtData(3, 'protDataFile', file, 'modelAdapter', adapter, ...
        'addStdevs', 0, 'cutLowest', 0);
    verifyEqual(testCase, protData.uniprotIDs, {'X1';'X2'})
end

function testCalculateFfactorAveragesOverMeasuredSamples_tc0261(testCase)
    % A protein measured in one of two samples counts with that measurement
    % in both sums of the f factor instead of dropping out of them.
    adapter = getTestAdapter();
    protData.uniprotIDs = {'A';'B';'C'};
    protData.abundances = [10 NaN; 20 20; 30 30];
    f = calculateFfactor([], 'protData', protData, 'enzymes', {'A';'B'}, 'modelAdapter', adapter);
    verifyEqual(testCase, f, 0.5, 'AbsTol', 1e-12)
end

function testApplyComplexDataStoichiometryByProteinId_tc0103(testCase)
    % The complex lists its proteins in another order than model.ec.enzymes;
    % each protein receives its own stoichiometry.
    adapter = getTestAdapter();
    ecModel = makeEcModel(getGeckoTestModel(), false, adapter);
    complexInfo = struct('complexID', 'R2Compl', 'name', 'R2Compl', ...
        'specie', 'Testus testus; 000000', 'geneName', {{'G2';'G1'}}, ...
        'protID', {{'P2';'P1'}}, 'stochiometry', [2;1]);
    ecModel = applyComplexData(ecModel, complexInfo, adapter, false);
    rxn = find(strcmp(ecModel.ec.rxns, 'R2_EXP_1'));
    p1 = strcmp(ecModel.ec.enzymes, 'P1');
    p2 = strcmp(ecModel.ec.enzymes, 'P2');
    verifyEqual(testCase, full(ecModel.ec.rxnEnzMat(rxn, p1)), 1)
    verifyEqual(testCase, full(ecModel.ec.rxnEnzMat(rxn, p2)), 2)
end

function adapter = getTestAdapter()
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM','TestGEMAdapter.m'));
end

function file = writeProteomics(ids, values)
    file = [tempname '.tsv'];
    fid = fopen(file, 'w');
    fprintf(fid, 'uniprot\tr1\tr2\tr3\n');
    for i = 1:numel(ids)
        fprintf(fid, '%s\t%g\t%g\t%g\n', ids{i}, values(i,:));
    end
    fclose(fid);
end

function testLoadProtDataReadsZeroAsNotMeasuredByDefault_tc0298(testCase)
    % Z1 is 0 in every replicate; Z2 is 0 in one replicate. Both are read as
    % not measured: Z1 is dropped, and the mean of Z2 is over the two values.
    adapter = getTestAdapter();
    file = writeProteomics({'Z1','Z2','Z3'}, [0 0 0; 0 4 6; 5 5 5]);
    for filterData = [true false]
        protData = loadProtData(3, 'protDataFile', file, 'modelAdapter', adapter, ...
            'filterData', filterData, 'addStdevs', 0, 'cutLowest', 0);
        verifyEqual(testCase, protData.uniprotIDs, {'Z2';'Z3'})
        verifyEqual(testCase, protData.abundances, [5;5], 'AbsTol', 1e-12)
    end
end

function testLoadProtDataKeepsMeasuredZeroWithOption_tc0299(testCase)
    % With zerosAsMeasured Z1 stays 0 and the 0 of Z2 enters its mean
    adapter = getTestAdapter();
    file = writeProteomics({'Z1','Z2','Z3'}, [0 0 0; 0 4 6; 5 5 5]);
    for filterData = [true false]
        protData = loadProtData(3, 'protDataFile', file, 'modelAdapter', adapter, ...
            'filterData', filterData, 'addStdevs', 0, 'cutLowest', 0, 'zerosAsMeasured', true);
        verifyEqual(testCase, protData.uniprotIDs, {'Z1';'Z2';'Z3'})
        verifyEqual(testCase, protData.abundances, [0; 10/3; 5], 'AbsTol', 1e-12)
    end
end

function testLoadProtDataMeasuredZeroIsExemptFromMinValAndCutLowest_tc0313(testCase)
    % P1 is 0; P2 to P10 are 2 to 10. minVal 2.5 removes P2, then cutLowest
    % 20 percent removes one of the eight positive values (P3) and not P1.
    adapter = getTestAdapter();
    ids = strcat('P', string(1:10));
    values = repmat([0; (2:10)'], 1, 3);
    file = writeProteomics(cellstr(ids), values);
    protData = loadProtData(3, 'protDataFile', file, 'modelAdapter', adapter, ...
        'addStdevs', 0, 'minVal', 2.5, 'cutLowest', 20, 'zerosAsMeasured', true);
    verifyEqual(testCase, protData.uniprotIDs, cellstr(strcat('P', string([1 4:10])))')
    verifyEqual(testCase, protData.abundances, [0; (4:10)'], 'AbsTol', 1e-12)
    protData = loadProtData(3, 'protDataFile', file, 'modelAdapter', adapter, ...
        'addStdevs', 0, 'minVal', 2.5, 'cutLowest', 20);
    verifyEqual(testCase, protData.uniprotIDs, cellstr(strcat('P', string(4:10)))')
end

function testLoadProtDataRejectsCellsThatAreNotNumbers_tc0933(testCase)
    % A decimal comma or other text in a cell raises an error with the row
    % and the column of the first such cell (P2 is row 2, its second
    % replicate is column 3). The tokens NA, na, NaN, #VALUE! and an empty
    % cell stay missing values: P2 has none left and is dropped, P1 has the
    % mean of 1, 2 and 3 and P3 the mean of its one value 4.
    adapter = getTestAdapter();
    file = [tempname '.tsv'];
    cleanupFile = onCleanup(@() delete(file));
    writeText(file, sprintf('uniprot\tr1\tr2\tr3\nP1\t1\t2\t3\nP2\t1\t1,5\t3\n'));
    try
        loadProtData(3, 'protDataFile', file, 'filterData', false, 'modelAdapter', adapter);
        error('loadProtData did not raise an error')
    catch ME
        verifyEqual(testCase, ME.identifier, 'loadProtData:invalidCell')
        verifySubstring(testCase, ME.message, 'Row 2')
        verifySubstring(testCase, ME.message, 'column 3')
        verifySubstring(testCase, ME.message, 'decimal comma')
    end
    writeText(file, sprintf('uniprot\tr1\tr2\tr3\nP1\t1\t2\t3\nP2\tn.d.\t1\t3\n'));
    verifyError(testCase, @() loadProtData(3, 'protDataFile', file, 'filterData', false, ...
        'modelAdapter', adapter), 'loadProtData:invalidCell')
    writeText(file, sprintf('uniprot\tr1\tr2\tr3\nP1\t1\t2\t3\nP2\tNA\tna\tNaN\nP3\t#VALUE!\t\t4\n'));
    protData = loadProtData(3, 'protDataFile', file, 'filterData', false, 'modelAdapter', adapter);
    verifyEqual(testCase, protData.uniprotIDs, {'P1';'P3'})
    verifyEqual(testCase, protData.abundances, [2; 4], 'AbsTol', 1e-12)
end

function testFillEnzConcsMissingValueDoesNotReplaceMeasured_tc0934(testCase)
    % P1 is in two rows. A NaN in either row leaves the measured value 5.
    % Two measured values 5 and 6 give the last one, 6, and a warning that
    % names P1.
    model.ec.enzymes = {'P1'; 'P2'};
    model.ec.concs = [NaN; NaN];
    protData.uniprotIDs = {'P1'; 'P1'};
    protData.abundances = [5; NaN];
    filled = fillEnzConcs(model, protData);
    verifyEqual(testCase, filled.ec.concs, [5; NaN])
    protData.abundances = [NaN; 5];
    filled = fillEnzConcs(model, protData);
    verifyEqual(testCase, filled.ec.concs, [5; NaN])
    protData.abundances = [5; 6];
    filled = verifyWarning(testCase, @() fillEnzConcs(model, protData), 'fillEnzConcs:differentValues');
    verifyEqual(testCase, filled.ec.concs, [6; NaN])
    lastwarn('');
    fillEnzConcs(model, protData);
    verifySubstring(testCase, lastwarn, 'P1')
end

function writeText(file, text)
    fid = fopen(file, 'w');
    fprintf(fid, '%s', text);
    fclose(fid);
end
