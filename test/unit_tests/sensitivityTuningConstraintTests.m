%run this test case with the command
%results = runtests('sensitivityTuningConstraintTests.m')

function tests = sensitivityTuningConstraintTests
    tests = functiontests(localfunctions);
end

function testZeroFluxIsTunedAround_tc0765(testCase)
    % R4 is a route without enzyme that bypasses the enzyme-limited R3. With R4
    % at zero, growth is limited by the kcat of R3, which the tuning raises.
    % The returned model has the bounds of the input model.
    for light = [false true]
        [ecModel, adapter] = tuningModel(light);
        free = solveLP(ecModel);
        constrained = ecModel;
        constrained.ub(strcmp(ecModel.rxns, 'R4')) = 0;
        target = 50 * solveLP(constrained).f;
        verifyLessThan(testCase, solveLP(constrained).f, target)
        [~, noTuning] = sensitivityTuning(ecModel, 'desiredGrowthRate', target, 'modelAdapter', adapter, 'verbose', false, 'flag', false);
        verifyEmpty(testCase, noTuning.rxns)
        verifyGreaterThan(testCase, free.f, target)
        [out, tuned] = sensitivityTuning(ecModel, 'desiredGrowthRate', target, 'zeroFlux', {'R4'}, ...
            'modelAdapter', adapter, 'verbose', false, 'flag', false);
        verifyEqual(testCase, tuned.rxns, {'R3'})
        verifyEqual(testCase, tuned.newKcat, 5, 'AbsTol', 1e-12)
        verifyTrue(testCase, tuned.reached)
        verifyGreaterThanOrEqual(testCase, tuned.growth, target)
        verifyEqual(testCase, tuned.constraints.rxns, {'R4'})
        verifyEqual(testCase, [tuned.constraints.lb tuned.constraints.ub], [0 0])
        verifyEqual(testCase, out.lb, ecModel.lb)
        verifyEqual(testCase, out.ub, ecModel.ub)
        outConstrained = out;
        outConstrained.ub(strcmp(out.rxns, 'R4')) = 0;
        verifyGreaterThanOrEqual(testCase, solveLP(outConstrained).f, target * (1 - 1e-9))
        % The output model equals the one that applyKcatConstraints gives.
        expected = ecModel;
        expected.ec.kcat = out.ec.kcat;
        expected = applyKcatConstraints(expected);
        verifyEqual(testCase, full(out.S), full(expected.S), 'AbsTol', 1e-12)
    end
end

function testMaxFluxLimitsAFlux_tc0766(testCase)
    [ecModel, adapter] = tuningModel(false);
    target = 50 * solveLP(setBounds(ecModel, 'R4', 0, 0)).f;
    [~, tuned] = sensitivityTuning(ecModel, 'desiredGrowthRate', target, 'maxFlux', struct('rxns', {{'R4'}}, 'ub', 0), ...
        'modelAdapter', adapter, 'verbose', false, 'flag', false);
    verifyEqual(testCase, tuned.rxns, {'R3'})
    verifyEqual(testCase, tuned.constraints.ub, 0)
    % A cap below the target growth is a constraint on growth that tuning reaches.
    [~, capped] = sensitivityTuning(ecModel, 'desiredGrowthRate', 100, 'maxFlux', struct('rxns', {{'R5'}}, 'ub', 20), ...
        'modelAdapter', adapter, 'verbose', false, 'flag', false);
    verifyFalse(testCase, capped.reached)
    verifyEqual(testCase, capped.growth, 20, 'AbsTol', 1e-6)
    verifyEqual(testCase, capped.constraints.ub, 20)
    % A reaction that the ecModel splits cannot be limited from above.
    verifyError(testCase, @() sensitivityTuning(ecModel, 'desiredGrowthRate', 1, 'maxFlux', struct('rxns', {{'R2'}}, 'ub', 1), ...
        'modelAdapter', adapter, 'verbose', false), 'sensitivityTuning:maxFluxSplitReaction')
    verifyError(testCase, @() sensitivityTuning(ecModel, 'desiredGrowthRate', 1, 'maxFlux', struct('rxns', {{'R4'}}), ...
        'modelAdapter', adapter, 'verbose', false), 'sensitivityTuning:maxFlux')
    verifyError(testCase, @() sensitivityTuning(ecModel, 'desiredGrowthRate', 1, 'zeroFlux', {'nope'}, ...
        'modelAdapter', adapter, 'verbose', false), 'sensitivityTuning:missingReaction')
end

function testZeroFluxOfSplitReactionBindsAllPieces_tc0767(testCase)
    [ecModel, adapter] = tuningModel(false);
    ecModel.lb(startsWith(ecModel.rxns, 'R2')) = 0;
    ecModel.ub(startsWith(ecModel.rxns, 'R2')) = 1000;
    [~, tuned] = sensitivityTuning(ecModel, 'desiredGrowthRate', 1, 'zeroFlux', {'R2'}, ...
        'modelAdapter', adapter, 'verbose', false, 'flag', false);
    verifyEqual(testCase, sort(tuned.constraints.rxns), sort(ecModel.rxns(startsWith(ecModel.rxns, 'R2'))))
    verifyEqual(testCase, tuned.constraints.ub, zeros(numel(tuned.constraints.rxns), 1))
end

function testConditionOfTheFluxData_tc0768(testCase)
    % Condition 1 limits the uptake of the carbon source to 100 and the
    % export S2 to the measured 60, and has a growth rate of 50. The zero flux
    % reactions of the data (R4) are bound to zero only when zeroFlux names
    % them. The tuning needs the growth rate of the condition as its target.
    for light = [false true]
        [ecModel, adapter] = tuningModel(light);
        data = experimentData(50, 60);
        [out, tuned] = sensitivityTuning(ecModel, 'condition', 1, 'experimentData', data, ...
            'zeroFlux', data.zeroFlux, 'modelAdapter', adapter, 'verbose', false, 'flag', false);
        verifyEqual(testCase, tuned.rxns, {'R3'})
        verifyTrue(testCase, tuned.reached)
        verifyGreaterThanOrEqual(testCase, tuned.growth, 50)
        verifyEqual(testCase, sort(tuned.constraints.rxns), {'R4'; 'S1'; 'S2'})
        verifyEqual(testCase, tuned.constraints.lb(strcmp(tuned.constraints.rxns, 'S1')), -100)
        verifyEqual(testCase, tuned.constraints.ub(strcmp(tuned.constraints.rxns, 'S2')), 60)
        verifyEqual(testCase, out.lb, ecModel.lb)
        verifyEqual(testCase, out.ub, ecModel.ub)
        % The bound tolerance raises the upper bound of the measured flux.
        [~, loose] = sensitivityTuning(ecModel, 'condition', 1, 'experimentData', data, 'boundTolerance', 0.1, ...
            'modelAdapter', adapter, 'verbose', false, 'flag', false);
        verifyEqual(testCase, loose.constraints.ub(strcmp(loose.constraints.rxns, 'S2')), 66, 'AbsTol', 1e-12)
        % Without zeroFlux the zero flux reactions of the data are not bound.
        [~, none] = sensitivityTuning(ecModel, 'condition', 1, 'experimentData', data, ...
            'modelAdapter', adapter, 'verbose', false, 'flag', false);
        verifyEmpty(testCase, none.rxns)
        verifyFalse(testCase, ismember('R4', none.constraints.rxns))
        % A growth rate above the measured export cannot be reached.
        [~, unreachable] = sensitivityTuning(ecModel, 'condition', 1, 'experimentData', experimentData(80, 60), ...
            'modelAdapter', adapter, 'verbose', false, 'flag', false);
        verifyFalse(testCase, unreachable.reached)
        verifyEqual(testCase, unreachable.growth, 60, 'AbsTol', 1e-6)
        % desiredGrowthRate takes precedence over the growth rate of the condition.
        [~, explicit] = sensitivityTuning(ecModel, 'condition', 1, 'experimentData', data, 'desiredGrowthRate', 30, ...
            'modelAdapter', adapter, 'verbose', false, 'flag', false);
        verifyTrue(testCase, explicit.reached)
    end
end

function testGlpkSolverWarns_tc0771(testCase)
    global RAVENSOLVER
    previous = RAVENSOLVER;
    cleanup = onCleanup(@() assignSolver(previous));
    RAVENSOLVER = 'glpk';
    verifyWarning(testCase, @() warnOnGlpk('sensitivityTuning'), 'GECKO:glpkSolver')
    RAVENSOLVER = 'gurobi';
    verifyWarningFree(testCase, @() warnOnGlpk('sensitivityTuning'))
end

function testGlpkWarningNamesAnotherSolver_tc1003(testCase)
    % The warning says which solver to select instead of GLPK.
    global RAVENSOLVER
    previous = RAVENSOLVER;
    cleanup = onCleanup(@() assignSolver(previous));
    RAVENSOLVER = 'glpk';
    lastwarn('');
    warnOnGlpk('sensitivityTuning');
    [msg, id] = lastwarn;
    verifyEqual(testCase, id, 'GECKO:glpkSolver')
    verifySubstring(testCase, msg, 'Gurobi')
    verifySubstring(testCase, msg, 'setRavenSolver')
end

function assignSolver(value)
    global RAVENSOLVER
    RAVENSOLVER = value;
end

function testConditionErrors_tc0769(testCase)
    [ecModel, adapter] = tuningModel(false);
    data = experimentData(50, 60);
    call = @(varargin) sensitivityTuning(ecModel, 'experimentData', data, 'modelAdapter', adapter, 'verbose', false, varargin{:});
    verifyError(testCase, @() call('condition', 2), 'sensitivityTuning:condition')
    verifyError(testCase, @() call('condition', 0), 'sensitivityTuning:condition')
    data.fluxData.weight = 0;
    verifyError(testCase, @() sensitivityTuning(ecModel, 'condition', 1, 'experimentData', data, 'modelAdapter', adapter, 'verbose', false), 'sensitivityTuning:condition')
    data = experimentData(50, 60);
    data.fluxData = [];
    verifyError(testCase, @() sensitivityTuning(ecModel, 'condition', 1, 'experimentData', data, 'modelAdapter', adapter, 'verbose', false), 'sensitivityTuning:noData')
end

function testPositionalArguments_tc0770(testCase)
    % The positional order is desiredGrowthRate, modelAdapter, foldChange, protToIgnore, verbose.
    [ecModel, adapter] = tuningModel(false);
    target = 50 * solveLP(setBounds(ecModel, 'R4', 0, 0)).f;
    ecModel = setBounds(ecModel, 'R4', 0, 0);
    [~, byName] = sensitivityTuning(ecModel, 'desiredGrowthRate', target, 'modelAdapter', adapter, 'foldChange', 10, 'protToIgnore', {}, 'verbose', false, 'flag', false);
    [~, byPosition] = sensitivityTuning(ecModel, target, adapter, 10, {}, false, false, false);
    verifyEqual(testCase, byPosition.rxns, byName.rxns)
    verifyEqual(testCase, byPosition.newKcat, byName.newKcat)
    verifyNotEmpty(testCase, byPosition.rxns)
end

function testLightTuningIncreasesOnlyTheRowThatSetsTheCost_tc0969(testCase)
    % Only R2 carries flux (R3 and R4 are closed); it has the isozyme rows 001_R2 (G1 and
    % G2) and 002_R2 (G3). The enzyme cost of R2 is the lowest MW/kcat of the two rows,
    % which sets the constraint. One step increases the kcat of that row by 10 and leaves
    % the other row, and the reverse rows, as they were; the reaction is reported with the
    % row that changed.
    adapter = getAdapter();
    adapter.params.bioRxn = 'R5';
    model = loadConventionalGEM('modelAdapter', adapter);
    model = setBounds(model, 'R3', 0, 0);
    model = setBounds(model, 'R4', 0, 0);
    ecModel = makeEcModel(model, true, adapter);
    ecModel = getECfromGEM(ecModel);
    kcats = {'001_R2', 0.05; '002_R2', 0.08; '001_R2_REV', 0.05; '002_R2_REV', 0.08; '001_R5', 200};
    for k = 1:size(kcats, 1)
        j = strcmp(ecModel.ec.rxns, kcats{k,1});
        ecModel.ec.kcat(j) = kcats{k,2};
        ecModel.ec.source(j) = {'manual'};
    end
    ecModel = applyKcatConstraints(ecModel);
    ecModel = setProtPoolSize(ecModel, [], [], [], adapter);
    ecModel.c = double(strcmp(ecModel.rxns, 'R5'));
    growth = solveLP(ecModel).f;
    rows = [find(strcmp(ecModel.ec.rxns, '001_R2')), find(strcmp(ecModel.ec.rxns, '002_R2'))];
    cost = (ecModel.ec.rxnEnzMat(rows,:) * ecModel.ec.mw) ./ ecModel.ec.kcat(rows);
    [~, k] = min(cost);
    cheapest = rows(k);
    other = rows(3-k);
    [out, tuned] = sensitivityTuning(ecModel, 'desiredGrowthRate', growth*1.01, 'modelAdapter', adapter, ...
        'verbose', false, 'flag', false);
    verifyEqual(testCase, out.ec.kcat(cheapest), ecModel.ec.kcat(cheapest)*10, 'RelTol', 1e-12)
    verifyEqual(testCase, out.ec.kcat(other), ecModel.ec.kcat(other))
    verifyEqual(testCase, out.ec.kcat, [ecModel.ec.kcat(1:cheapest-1); ecModel.ec.kcat(cheapest)*10; ecModel.ec.kcat(cheapest+1:end)], 'RelTol', 1e-12)
    verifyEqual(testCase, tuned.rxns, {'R2'})
    verifyEqual(testCase, tuned.oldKcat, ecModel.ec.kcat(cheapest))
    verifyEqual(testCase, tuned.newKcat, ecModel.ec.kcat(cheapest)*10, 'RelTol', 1e-12)
end

function testConditionWithoutOxygenAndWithoutHookWarns_tc0967(testCase)
    % Condition 1 has an oxygen flux of 0, and the TOML adapter has no
    % make_model_anaerobic: the tuning warns, and the warning names the condition and the key.
    [ecModel, adapter] = tuningModel(false);
    folder = tempname; mkdir(folder);
    testCase.addTeardown(@() rmdir(folder, 's'));
    convertAdapterToToml(adapter, fullfile(folder, 'model_adapter.toml'));
    tomlAdapter = TomlAdapter(fullfile(folder, 'model_adapter.toml'));
    data = experimentData(50, 0);
    data.fluxData.exchMets = {'e1', 'oxygen'};
    lastwarn('');
    try
        sensitivityTuning(ecModel, 'condition', 1, 'experimentData', data, 'modelAdapter', tomlAdapter, ...
            'verbose', false, 'flag', false);
    catch
    end
    [msg, id] = lastwarn;
    verifyEqual(testCase, id, 'sensitivityTuning:noAnaerobicHook')
    verifySubstring(testCase, msg, 'condition 1 (e1)')
    verifySubstring(testCase, msg, 'make_model_anaerobic')

    % An adapter class that keeps the makeModelAnaerobic of ModelAdapter
    lastwarn('');
    try
        sensitivityTuning(ecModel, 'condition', 1, 'experimentData', data, 'modelAdapter', adapter, ...
            'verbose', false, 'flag', false);
    catch
    end
    [msg, id] = lastwarn;
    verifyEqual(testCase, id, 'sensitivityTuning:noAnaerobicHook')
    verifySubstring(testCase, msg, 'makeModelAnaerobic')
end

function testOneIdentifierAsText_tc1065(testCase)
    % zeroFlux takes one identifier as char or string, and a value that is
    % neither text nor a cell array of identifiers is an error.
    [ecModel, adapter] = tuningModel(false);
    target = 50 * solveLP(setBounds(ecModel, 'R4', 0, 0)).f;
    args = {'desiredGrowthRate', target, 'modelAdapter', adapter, 'verbose', false, 'flag', false};
    [~, byCell] = sensitivityTuning(ecModel, 'zeroFlux', {'R4'}, args{:});
    [~, byChar] = sensitivityTuning(ecModel, 'zeroFlux', 'R4', args{:});
    [~, byString] = sensitivityTuning(ecModel, 'zeroFlux', "R4", args{:});
    verifyEqual(testCase, byChar.constraints, byCell.constraints)
    verifyEqual(testCase, byChar.rxns, byCell.rxns)
    verifyEqual(testCase, byString.rxns, byCell.rxns)
    verifyError(testCase, @() sensitivityTuning(ecModel, 'zeroFlux', 4, args{:}), ...
        'sensitivityTuning:idList')
end

function testProtToIgnoreNamesAProteinThatIsNotUsed_tc1066(testCase)
    % A protein that no reaction of the model uses is an error in the full and
    % in the light model, and one protein may be given as text.
    for light = [false true]
        [ecModel, adapter] = tuningModel(light);
        target = 50 * solveLP(setBounds(ecModel, 'R4', 0, 0)).f;
        args = {'desiredGrowthRate', target, 'zeroFlux', {'R4'}, 'modelAdapter', adapter, ...
            'verbose', false, 'flag', false};
        verifyError(testCase, @() sensitivityTuning(ecModel, 'protToIgnore', {'P99999'}, args{:}), ...
            'sensitivityTuning:protToIgnore')
        enzyme = ecModel.ec.enzymes{1};
        [~, byCell] = sensitivityTuning(ecModel, 'protToIgnore', {enzyme}, args{:});
        [~, byChar] = sensitivityTuning(ecModel, 'protToIgnore', enzyme, args{:});
        verifyEqual(testCase, byChar.rxns, byCell.rxns)
        % [] is the documented default and ignores no protein.
        [~, byEmpty] = sensitivityTuning(ecModel, 'protToIgnore', [], args{:});
        verifyEqual(testCase, byEmpty.rxns, {'R3'})
    end
end

function testSigmaFitterFitsTheObjectiveValue_tc1067(testCase)
    % The growth rate of a sigma is the objective value of the model, as it is
    % in geckopy, so a weight on the objective reaction counts.
    [ecModel, adapter] = tuningModel(false);
    weighted = ecModel;
    weighted.c = 2 * weighted.c;
    % The growth of this sigma stays below the upper bound of 1000 that
    % sigmaFitter sets on the objective reaction
    weighted = setProtPoolSize(weighted, 0.5, 0.5, 0.1, adapter);
    target = solveLP(weighted).f;
    verifyGreaterThan(testCase, target, 0)
    [~, ~, sigma] = evalc(['sigmaFitter(weighted, ''growthRate'', target, ''Ptot'', 0.5, ' ...
        '''f'', 0.5, ''makePlot'', false, ''modelAdapter'', adapter)']);
    verifyEqual(testCase, sigma, 0.1, 'AbsTol', 0.011)
end

function data = experimentData(grRate, exportFlux)
% One condition whose carbon source is the metabolite e1 (exchange S1) with
% an uptake of 100, and a measured export of e2 (exchange S2).
data.fluxData = struct('conds', {{'e1'}}, 'Ptot', NaN, 'grRate', grRate, ...
    'exchFluxes', [-100 exportFlux], 'exchMets', {{'e1', 'e2'}}, 'exchRxnIDs', {{'S1', 'S2'}}, 'weight', 1);
data.maxGrowth = [];
data.zeroFlux = {'R4'};
end

function m = setBounds(m, id, lb, ub)
idx = strcmp(m.rxns, id);
m.lb(idx) = lb;
m.ub(idx) = ub;
end

function [ecModel, adapter] = tuningModel(light)
% R3 is an enzyme-limited route, R4 a route without enzyme that bypasses it
% (R2 is closed), and R5 the growth reaction.
adapter = getAdapter();
adapter.params.bioRxn = 'R5';
model = loadConventionalGEM('modelAdapter', adapter);
model = setBounds(model, 'R2', 0, 0);
ecModel = makeEcModel(model, light, adapter);
ecModel = getECfromGEM(ecModel);
kcats = struct('R3', 0.05, 'R5', 200);
for id = fieldnames(kcats)'
    j = endsWith(ecModel.ec.rxns, id{1});
    ecModel.ec.kcat(j) = kcats.(id{1});
    ecModel.ec.source(j) = {'manual'};
end
ecModel = applyKcatConstraints(ecModel);
ecModel = setProtPoolSize(ecModel, [], [], [], adapter);
ecModel.c = double(strcmp(ecModel.rxns, 'R5'));
end

function adapter = getAdapter()
geckoPath = findGECKOroot;
adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM','TestGEMAdapter.m'));
end
