%run this test case with the command
%results = runtests('fluxAnalysisChecksTests.m')

function tests = fluxAnalysisChecksTests
    tests = functiontests(localfunctions);
end

function testEnzymeUsageTakesARowOfFluxes_tc1073(testCase)
    % The usages of a row vector of fluxes are those of a column vector.
    ecModel = analysisModel();
    sol = solveLP(ecModel);
    byColumn = getEnzymeUsage(ecModel, sol.x);
    byRow = getEnzymeUsage(ecModel, sol.x');
    verifyEqual(testCase, byRow, byColumn)
    verifyEqual(testCase, size(byColumn.capUsage), size(byColumn.UB))
end

function testEcFSEOFMakesTheOutputFolder_tc1074(testCase)
    % The output folder is made before the solves, so the result of a long run
    % is not lost on a folder that does not exist yet.
    [ecModel, adapter] = analysisModel();
    folder = fullfile(tempname, 'output');
    testCase.addTeardown(@() rmdir(fileparts(folder), 's'))
    evalc(['ecFSEOF(ecModel, ''R3'', ''S1'', ''nSteps'', 6, ''outputFile'', true, ' ...
        '''filePath'', folder, ''modelAdapter'', adapter)']);
    verifyTrue(testCase, isfile(fullfile(folder, 'ecFSEOF_genes.tsv')))
end

function testBottlenecksWithoutShadowPrices_tc1075(testCase)
    % A solver that returns no shadow prices, such as SCIP, gives NaN in the
    % shadowPrice column and the other columns as with one that does.
    ecModel = analysisModel();
    [~, expected] = evalc('getEnzymeBottlenecks(ecModel)');
    stubSolveLP(testCase, {'sol.sPrice = [];'});
    [~, without] = evalc('getEnzymeBottlenecks(ecModel)');
    verifyTrue(testCase, all(isnan(without.shadowPrice)))
    verifyEqual(testCase, without.uniprot, expected.uniprot)
    verifyEqual(testCase, without.flux, expected.flux)
end

function testEcFvaChecksTheModelBeforeTheSolves_tc1076(testCase)
    % A model that the ecModel is not derived from stops ecFVA before the
    % first solve, so a long run is not spent on a result that is discarded.
    [ecModel, ~, model] = analysisModel();
    model.rxns{1} = 'notInTheEcModel';
    failSolveLP(testCase);
    verifyError(testCase, @() ecFVA(ecModel, model, 'runParallel', false), 'ecFVA:notDerived')
end

function [ecModel, adapter, model] = analysisModel()
% The test model as a full ecModel, with the kcats of the ecFSEOF tests.
adapter = ModelAdapterManager.getAdapter(fullfile(findGECKOroot, 'test', 'unit_tests', ...
    'ecTestGEM', 'TestGEMAdapter.m'));
adapter.params.bioRxn = 'R5';
model = getGeckoTestModel();
model.geneShortNames = model.genes;
ecModel = makeEcModel(model, false, adapter);
ecModel = getECfromGEM(ecModel);
kcats = {'R2_EXP_1', 50; 'R2_EXP_2', 10; 'R2_REV_EXP_1', 50; 'R2_REV_EXP_2', 10; ...
    'R3', 20; 'R5', 100};
for i = 1:size(kcats, 1)
    ecModel.ec.kcat(strcmp(ecModel.ec.rxns, kcats{i, 1})) = kcats{i, 2};
end
ecModel.ec.source(:) = {'manual'};
ecModel = applyKcatConstraints(ecModel);
ecModel = setProtPoolSize(ecModel, [], [], [], adapter);
end

function stubSolveLP(testCase, after)
% A solveLP on the path that calls the real one and then runs the lines of
% after on its solution.
dir = stubDir(testCase);
text = fileread(which('solveLP'));
text = regexprep(text, 'function\s+\[([^\]]*)\]\s*=\s*solveLP', 'function [$1] = realSolveLP', 'once');
fid = fopen(fullfile(dir, 'realSolveLP.m'), 'w');
fwrite(fid, text);
fclose(fid);
writeLines(fullfile(dir, 'solveLP.m'), [{ ...
    'function [sol, hsSol] = solveLP(varargin)', ...
    '[sol, hsSol] = realSolveLP(varargin{:});'}, after(:)', {'end'}]);
rehash path
end

function failSolveLP(testCase)
% A solveLP on the path that says that it was called.
dir = stubDir(testCase);
writeLines(fullfile(dir, 'solveLP.m'), { ...
    'function [sol, hsSol] = solveLP(varargin) %#ok<STOUT>', ...
    'error(''solveLP:stub'', ''solveLP was called.'')', ...
    'end'});
rehash path
end

function dir = stubDir(testCase)
dir = tempname;
mkdir(dir);
addpath(dir);
testCase.addTeardown(@() rmdir(dir, 's'))
testCase.addTeardown(@() rmpath(dir))
end

function writeLines(file, lines)
fid = fopen(file, 'w');
fprintf(fid, '%s\n', lines{:});
fclose(fid);
end
