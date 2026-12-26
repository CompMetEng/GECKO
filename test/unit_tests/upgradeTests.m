%run this test case with the command
%results = runtests('upgradeTests.m')

function tests = upgradeTests
    tests = functiontests(localfunctions);
end

function testConvertCustomKcats_tc0091(testCase)
    % The ecTestGEM customKcats.tsv: P3 200 and P1 + P2 100 (proteins only),
    % then R2_REV and R5 50 (reactions only), which replaces P1 + P2 on
    % R2_REV, as applyCustomKcats does. One row per reaction, keyed by
    % conventional reaction and enzyme set.
    [model, adapter, project] = buildProject();
    [file, report] = convertCustomKcats(model, 'modelAdapter', adapter);
    verifyEqual(testCase, file, fullfile(project, 'data', 'kcats', 'custom.tsv'))
    text = strsplit(strtrim(fileread(file)), newline);
    verifyTrue(testCase, any(strcmp(text, '# kind: curated')))
    verifyTrue(testCase, any(strcmp(text, '# source: custom')))
    [~, loaded] = loadKcatSource(model, file);
    rows = strcat(loaded.records.rxn, '|', loaded.records.enzymes, '|', ...
        cellstr(string(loaded.records.kcat)));
    verifyTrue(testCase, any(strcmp(rows, 'R2_REV|P1 + P2|50')))
    verifyTrue(testCase, any(strcmp(rows, 'R2|P1 + P2|100')))
    verifyEqual(testCase, report.rows, numel(rows))
    verifyError(testCase, @() convertCustomKcats(model, 'modelAdapter', adapter), 'convertCustomKcats:exists')
end

function testCollectKcatsNeedsConvertedCustomKcats_tc0092(testCase)
    % The ecTestGEM customKcats.tsv: collectKcats does not read
    % data/customKcats.tsv and raises an error naming convertCustomKcats;
    % with the converted data/kcats/custom.tsv it uses the custom kcats.
    [model, adapter, project] = buildProject();
    adapter.params.kcat_assignment = struct('preset', 'gecko_median');
    kcatsFromBrenda(model, 'modelAdapter', adapter);
    verifyError(testCase, @() collectKcats(model, 'modelAdapter', adapter, 'writeReport', false), ...
        'collectKcats:legacyCustomKcats')
    convertCustomKcats(model, 'modelAdapter', adapter);
    b = collectKcats(model, 'modelAdapter', adapter, 'writeReport', false);
    verifyTrue(testCase, any(strcmp(b.source, 'custom')))
    verifyTrue(testCase, isfile(fullfile(project, 'data', 'kcats', 'custom.tsv')))
end

function testUpgradeEcModel_tc0093(testCase)
    % A model with GECKO 3 protein reactions is turned forward; a GECKO 4
    % model is left as it is.
    [model] = buildProject();
    old = gecko3(model);
    verifyNotEqual(testCase, old.S, model.S)
    [up, changed] = upgradeEcModel(old);
    verifyEqual(testCase, up.S, model.S)
    verifyEqual(testCase, [up.lb up.ub], [model.lb model.ub])
    verifyEqual(testCase, up.c, model.c)
    verifyEqual(testCase, numel(changed), sum(startsWith(model.rxns, 'usage_prot_')) + 1)
    [again, changed] = upgradeEcModel(up);
    verifyEmpty(testCase, changed)
    verifyEqual(testCase, again.S, model.S)
end

function testUpgradeGECKOproject_tc0094(testCase)
    % A GECKO 3 project: adapter class, customKcats.tsv, a saved GECKO 3
    % ecModel and a script calling a renamed function.
    [model, ~, project] = buildProject();
    copyfile(fullfile(findGECKOroot, 'test', 'unit_tests', 'ecTestGEM', 'TestGEMAdapter.m'), project);
    mkdir(fullfile(project, 'models'));
    copyfile(fullfile(findGECKOroot, 'test', 'unit_tests', 'ecTestGEM', 'models', 'testModel.xml'), ...
        fullfile(project, 'models'));
    writeYAMLmodel(gecko3(model), fullfile(project, 'models', 'ecModel.yml'));
    writeLines(fullfile(project, 'run.m'), {'u = enzymeUsage(ecModel);', 'x = getEnzymeUsage(ecModel);'});
    % DLKcat output for the test model, as a stored prediction.
    writeLines(fullfile(project, 'data', 'DLKcat.tsv'), {sprintf('rxns\tgenes\tsubstrates\tsmiles\tsequence\tkcat'), ...
        sprintf('R2_EXP_1\tG1\tm1\tC\tMRAL\t12.5'), sprintf('R3\tG4\tm1\tC\tMDFM\t3.25')});

    dry = upgradeGECKOproject(project);
    verifyEqual(testCase, dry.step(1:5)', {'adapter', 'custom kcats', 'predictions', 'saved ecModel', 'project format'})
    verifyEqual(testCase, dry.status(1:5)', {'to do', 'skipped', 'skipped', 'to do', 'to do'})
    verifyFalse(testCase, isfile(fullfile(project, 'model_adapter.toml')))
    scripts = dry.note(strcmp(dry.step, 'script'));
    verifyEqual(testCase, scripts, {'run.m:1: enzymeUsage -> getEnzymeUsage'})

    done = upgradeGECKOproject(project, 'dryRun', false, 'ecModel', model);
    verifyEqual(testCase, done.status(strcmp(done.step, 'predictions')), {'done'})
    verifyTrue(testCase, isfile(fullfile(project, 'data', 'kcats', 'dlkcat.tsv')))
    verifyTrue(testCase, all(strcmp(done.status(strcmp(done.step, 'custom kcats')), 'done')))
    toml = fileread(fullfile(project, 'model_adapter.toml'));
    verifyTrue(testCase, startsWith(toml, 'project_format = 4'))
    verifyTrue(testCase, isfile(fullfile(project, 'data', 'kcats', 'custom.tsv')))
    legacy = fullfile(project, 'legacy', char(datetime('now', 'Format', 'yyyy-MM-dd')));
    verifyTrue(testCase, isfile(fullfile(legacy, 'data', 'customKcats.tsv')))
    verifyTrue(testCase, isfile(fullfile(legacy, 'models', 'ecModel.yml')))
    saved = readYAMLmodel(fullfile(project, 'models', 'ecModel.yml'));
    [~, changed] = upgradeEcModel(saved);
    verifyEmpty(testCase, changed)
    verifyEqual(testCase, saved.annotation.gecko_format, '4')
    verifyTrue(testCase, startsWith(saved.annotation.generator, 'GECKO '))
    params = loadAdapterParams(fullfile(project, 'model_adapter.toml'));
    verifyEqual(testCase, params.projectFormat, 4)

    again = upgradeGECKOproject(project);
    verifyTrue(testCase, all(ismember(again.status, {'by hand'})))
end

function testEcModelFormat_tc0099(testCase)
    % saveEcModel records the format and the release; loadEcModel upgrades
    % a GECKO 3 file without them and refuses a newer format.
    [model, adapter, project] = buildProject();
    testCase.addTeardown(@() rmdir(project, 's'));
    mkdir(fullfile(project, 'models'));
    saveEcModel(model, 'ecModel.yml', adapter);
    text = fileread(fullfile(project, 'models', 'ecModel.yml'));
    verifyNotEmpty(testCase, regexp(text, '- gecko_format: "4"', 'once'))
    verifyNotEmpty(testCase, regexp(text, '- generator: GECKO \S+', 'once'))
    loaded = verifyWarningFree(testCase, @() loadEcModel('ecModel.yml', adapter));
    verifyEqual(testCase, loaded.S, model.S)

    writeYAMLmodel(gecko3(model), fullfile(project, 'models', 'gecko3.yml'));
    up = verifyWarning(testCase, @() loadEcModel('gecko3.yml', adapter), 'loadEcModel:upgraded');
    verifyEqual(testCase, up.S, model.S)
    verifyEqual(testCase, [up.lb up.ub], [model.lb model.ub])
    verifyEqual(testCase, up.annotation.gecko_format, '4')

    writeLines(fullfile(project, 'models', 'newer.yml'), ...
        strsplit(strrep(text, '- gecko_format: "4"', '- gecko_format: "5"'), newline));
    verifyError(testCase, @() loadEcModel('newer.yml', adapter), 'loadEcModel:format')
    newer = readYAMLmodel(fullfile(project, 'models', 'newer.yml'));
    verifyEqual(testCase, getfield(upgradeEcModel(newer), 'annotation', 'gecko_format'), '5')
    report = upgradeGECKOproject(project);
    verifyEqual(testCase, report.status(contains(report.note, 'newer.yml')), {'failed'})
end

function testUpgradeGECKOprojectRelativePath_tc0994(testCase)
    % The project is given as a relative path, with and without a trailing
    % separator, from its parent folder. The script row is run.m:1 in both
    % forms, and with 'dryRun', false the ecModel file goes to
    % legacy/<date>/models/ecModel.yml, keeping its place in the project.
    [model, ~, project] = buildProject();
    testCase.addTeardown(@() rmdir(project, 's'))
    mkdir(fullfile(project, 'models'));
    writeYAMLmodel(gecko3(model), fullfile(project, 'models', 'ecModel.yml'));
    writeLines(fullfile(project, 'run.m'), {'u = enzymeUsage(ecModel);'});
    here = pwd;
    restore = onCleanup(@() cd(here));
    [parent, name] = fileparts(project);
    cd(parent)
    for form = {name, [name filesep]}
        report = upgradeGECKOproject(form{1});
        verifyEqual(testCase, report.note(strcmp(report.step, 'script')), ...
            {'run.m:1: enzymeUsage -> getEnzymeUsage'})
    end
    upgradeGECKOproject(name, 'dryRun', false);
    legacy = fullfile(project, 'legacy', char(datetime('now', 'Format', 'yyyy-MM-dd')));
    verifyTrue(testCase, isfile(fullfile(legacy, 'models', 'ecModel.yml')))
    verifyTrue(testCase, isfile(fullfile(project, 'models', 'ecModel.yml')))
    clear restore
end

function testUpgradeGECKOprojectLineNumbers_tc0995(testCase)
    % run.m has a call of enzymeUsage on line 5, after three empty lines;
    % the row says line 5 (the empty lines count), and a call of the
    % replaced getKcatAcrossIsozymes on line 6 is listed too.
    project = tempname; mkdir(project);
    testCase.addTeardown(@() rmdir(project, 's'))
    fid = fopen(fullfile(project, 'run.m'), 'w');
    fprintf(fid, 'x = 1;\n\n\n\nu = enzymeUsage(x);\nm = getKcatAcrossIsozymes(x);\n');
    fclose(fid);
    report = upgradeGECKOproject(project);
    verifyEqual(testCase, report.note(strcmp(report.step, 'script')), ...
        {'run.m:5: enzymeUsage -> getEnzymeUsage'; ...
        'run.m:6: getKcatAcrossIsozymes -> fillKcatsFromIsozymes'})
end

function testUpgradeGECKOprojectFailedWriteKeepsEcModel_tc0996(testCase)
    % The upgraded ecModel is written next to the original, which is moved
    % only afterwards. A writer that fails leaves models/ecModel.yml as it
    % was, nothing in legacy/ and no .new.yml file.
    [model, ~, project] = buildProject();
    testCase.addTeardown(@() rmdir(project, 's'))
    mkdir(fullfile(project, 'models'));
    file = fullfile(project, 'models', 'ecModel.yml');
    writeYAMLmodel(gecko3(model), file);
    before = fileread(file);
    stub = tempname; mkdir(stub);
    fid = fopen(fullfile(stub, 'writeYAMLmodel.m'), 'w');
    fprintf(fid, 'function writeYAMLmodel(~, ~)\nerror(''test:diskFull'', ''disk full'');\nend\n');
    fclose(fid);
    testCase.addTeardown(@() rmdir(stub, 's'))
    addpath(stub);
    testCase.addTeardown(@() rmpath(stub))
    verifyError(testCase, @() upgradeGECKOproject(project, 'dryRun', false), 'test:diskFull')
    verifyEqual(testCase, fileread(file), before)
    verifyFalse(testCase, isfolder(fullfile(project, 'legacy')))
    left = dir(fullfile(project, 'models', '*.yml'));
    verifyEqual(testCase, {left.name}, {'ecModel.yml'})
end

function testCreateGECKOprojectIsCurrentLayout_tc0997(testCase)
    % A project from createGECKOproject has project_format = 4: the upgrade
    % lists no step for it.
    here = pwd;
    restore = onCleanup(@() cd(here));
    root = tempname; mkdir(root);
    testCase.addTeardown(@() rmdir(root, 's'))
    createGECKOproject('name', 'newProject', 'path', root);
    cd(here)
    report = upgradeGECKOproject(fullfile(root, 'newProject'));
    verifyEqual(testCase, height(report), 0)
    params = loadAdapterParams(fullfile(root, 'newProject'));
    verifyEqual(testCase, params.projectFormat, 4)
    clear restore
end

function testUpgradeKeepsOneCopyOfOkpKcats_tc1080(testCase)
    % The stored result of an OKP job becomes a source file, and the files of
    % the job go to legacy. So do the files of a tagged query that has its
    % source file. A job that is not fetched stays.
    [model, ~, project] = buildProject();
    delete(fullfile(project, 'data', 'customKcats.tsv'))
    copyfile(fullfile(findGECKOroot, 'test', 'unit_tests', 'ecTestGEM', 'TestGEMAdapter.m'), project);
    model.metSmiles = repmat({''}, numel(model.mets), 1);
    model.metSmiles(strcmp(model.mets, 'm1c')) = {'C(C1C)O'};
    data = fullfile(project, 'data');
    mkdir(fullfile(data, 'kcats'));
    writeLines(fullfile(data, 'OKP_output_catapro.csv'), { ...
        'kcat (1/s),Source kcat,Extra Info kcat,Protein Sequence,Substrate', ...
        '12.5,Prediction from CataPro,,MRAL,C(C1C)O'});
    writeLines(fullfile(data, 'OKP_job_catapro.txt'), {'jobId: a', 'method: CataPro', 'resultOf: a'});
    writeLines(fullfile(data, 'OKP.csv'), {'input'});
    writeLines(fullfile(data, 'OKP_output_catapro__query.csv'), {'x'});
    writeLines(fullfile(data, 'OKP_job_catapro__query.txt'), {'jobId: b', 'method: CataPro'});
    writeLines(fullfile(data, 'kcats', 'okp_catapro__query.tsv'), {'x'});
    writeLines(fullfile(data, 'OKP_job_unikp.txt'), {'jobId: c', 'method: UniKP'});

    dry = upgradeGECKOproject(project);
    verifyEqual(testCase, dry.status(strcmp(dry.step, 'OKP files')), {'to do'})
    verifyEqual(testCase, numel(dir(fullfile(data, 'OKP*'))), 6)
    done = upgradeGECKOproject(project, 'dryRun', false, 'ecModel', model);
    okp = ismember(done.step, {'predictions', 'OKP files'});
    verifyEqual(testCase, unique(done.status(okp)), {'done'})
    verifyTrue(testCase, isfile(fullfile(data, 'kcats', 'okp_catapro.tsv')))
    left = dir(fullfile(data, 'OKP*'));
    verifyEqual(testCase, {left.name}, {'OKP_job_unikp.txt'})
    verifyEqual(testCase, numel(dir(fullfile(project, 'legacy', '**', 'OKP*'))), 5)
    verifyEqual(testCase, height(upgradeGECKOproject(project)), 0)
end

function old = gecko3(model)
    % The model as GECKO 3 defined it: usage and pool exchange reversed.
    r = startsWith(model.rxns, 'usage_prot_') | strcmp(model.rxns, 'prot_pool_exchange');
    old = model;
    old.S(:, r) = -model.S(:, r);
    old.lb(r) = -model.ub(r);
    old.ub(r) = -model.lb(r);
    old.c(r) = -model.c(r);
end

function [model, adapter, project] = buildProject()
    geckoPath = findGECKOroot;
    adapter = ModelAdapterManager.getAdapter(fullfile(geckoPath,'test','unit_tests','ecTestGEM','TestGEMAdapter.m'));
    project = tempname;
    copyfile(fullfile(adapter.params.path, 'data'), fullfile(project, 'data'));
    adapter.params.path = project;
    model = makeEcModel(getGeckoTestModel(), false, adapter);
    model = getECfromGEM(model);
end

function writeLines(file, lines)
    fid = fopen(file, 'w');
    fprintf(fid, '%s\n', lines{:});
    fclose(fid);
end
