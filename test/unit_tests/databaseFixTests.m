%run this test case with the command
%results = runtests('databaseFixTests.m')

function tests = databaseFixTests
    tests = functiontests(localfunctions);
end

function testGetECfromDatabaseTwoGenesOfOneEntryBothFindIt_tc0830(testCase)
    % uniprotConversion.tsv maps G4 and G5 to the entry P4, which has EC
    % 1.1.2.1. The accession is one enzyme with the genes G4;G5, and both
    % reactions get the EC number.
    files = {'uniprot.tsv', sprintf('Entry\tGene Names\tEC number\tMass\tSequence\nP4\tG4\t1.1.2.1\t40000\tMDFM\n'); ...
             'kegg.tsv', sprintf('PX,GX,GX,,1000,"",M\n'); ...
             'uniprotConversion.tsv', sprintf('genes\tgeneUniProtID\nG4\tP4\nG5\tP4\n')};
    adapter = projectAdapter(testCase, files);
    model.genes = {'G4';'G5'};
    model.ec.geckoLight = false;
    model.ec.rxns = {'R3';'R5'};
    model.ec.genes = {'G4;G5'};
    model.ec.enzymes = {'P4'};
    model.ec.rxnEnzMat = [1; 1];
    model.ec.eccodes = {'';''};
    model = getECfromDatabase(model,'modelAdapter',adapter,'action','ignore');
    verifyEqual(testCase, model.ec.eccodes, {'1.1.2.1';'1.1.2.1'})
end

function testApplyKcatConstraintsLightEnzymeWithoutMwIsLeftOut_tc0831(testCase)
    % G1 has no molecular weight (NaN), kcat is 10 /s everywhere. R3 uses
    % G4 only: its pool coefficient is -MW(G4)/(10*3600).
    adapter = projectAdapter(testCase, cell(0,2));
    copyfile(fullfile(findGECKOroot,'test','unit_tests','ecTestGEM','data'), fullfile(adapter.params.path,'data'));
    model = makeEcModel(getGeckoTestModel(), true, adapter);
    model.ec.kcat(:) = 10;
    model.ec.mw(strcmp(model.ec.genes,'G1')) = NaN;
    model = applyKcatConstraints(model);
    poolIdx = find(strcmp(model.mets,'prot_pool'));
    mw = @(g) model.ec.mw(strcmp(model.ec.genes,g));
    verifyEqual(testCase, full(model.S(poolIdx,strcmp(model.rxns,'R3'))), -mw('G4')/(10*3600), 'AbsTol', 1e-12)
end

function testApplyKcatConstraintsFullEnzymeWithoutMwIsLeftOut_tc0832(testCase)
    % Full model, G1 without molecular weight: the prot_ coefficient of the
    % enzyme of G1 in its reactions is 0 (no NaN in S); R3 (G4) keeps
    % -MW(G4)/(10*3600).
    adapter = projectAdapter(testCase, cell(0,2));
    copyfile(fullfile(findGECKOroot,'test','unit_tests','ecTestGEM','data'), fullfile(adapter.params.path,'data'));
    model = makeEcModel(getGeckoTestModel(), false, adapter);
    model.ec.kcat(:) = 10;
    g1 = strcmp(model.ec.genes,'G1');
    model.ec.mw(g1) = NaN;
    model = applyKcatConstraints(model);
    verifyFalse(testCase, any(isnan(full(model.S(:)))))
    protRow = strcmp(model.mets, ['prot_' model.ec.enzymes{g1}]);
    verifyEqual(testCase, nnz(model.S(protRow,ismember(model.rxns,model.ec.rxns))), 0)
    g4 = strcmp(model.ec.genes,'G4');
    verifyEqual(testCase, full(model.S(strcmp(model.mets,['prot_' model.ec.enzymes{g4}]),strcmp(model.rxns,'R3'))), ...
        -model.ec.mw(g4)/(10*3600), 'AbsTol', 1e-12)
end

function testGetECfromDatabaseUsesKeggCompatibleGenes_tc0833(testCase)
    % UniProt has no EC for G5. KEGG lists the gene as K5 (the adapter maps
    % G5 to K5 for KEGG), with EC 1.1.1.3.
    folder = tempname; mkdir(folder);
    testCase.addTeardown(@() rmdir(folder,'s'))
    fid = fopen(fullfile(folder,'DbKeggAdapter.m'),'w');
    fprintf(fid,'%s\n','classdef DbKeggAdapter < TestGEMAdapter','methods','function genes = getKeggCompatibleGenes(obj,inGenes)','genes = strrep(inGenes,''G'',''K'');','end','end','end');
    fclose(fid);
    addpath(folder);
    testCase.addTeardown(@() rmpath(folder))
    addpath(fullfile(findGECKOroot,'test','unit_tests','ecTestGEM'));
    adapter = DbKeggAdapter();
    project = tempname; mkdir(fullfile(project,'data'));
    testCase.addTeardown(@() rmdir(project,'s'))
    fid = fopen(fullfile(project,'data','uniprot.tsv'),'w'); fprintf(fid,'Entry\tGene Names\tEC number\tMass\tSequence\nP5\tG5\t\t35073\tMDGE\n'); fclose(fid);
    fid = fopen(fullfile(project,'data','kegg.tsv'),'w'); fprintf(fid,'P5,K5,K5,1.1.1.3,35073,"",MDGE\n'); fclose(fid);
    adapter.params.path = project;
    model.genes = {'G5'};
    model.ec.geckoLight = false;
    model.ec.rxns = {'R5'};
    model.ec.genes = {'G5'};
    model.ec.enzymes = {'P5'};
    model.ec.rxnEnzMat = 1;
    model.ec.eccodes = {''};
    model = getECfromDatabase(model,'modelAdapter',adapter,'action','ignore');
    verifyEqual(testCase, model.ec.eccodes{1}, '1.1.1.3')
end

function testGetComplexDataPairsSubComplexesWithTheirStoichiometry_tc0834(testCase)
    % CPX-C holds 2 x CPX-B (PB1) and 3 x CPX-A (PA1), listed in that order
    % while the data lists CPX-A before CPX-B: PA1 3, PB1 2.
    complexStub(testCase, {'CPX-A';'CPX-B';'CPX-C'})
    adapter = projectAdapter(testCase, cell(0,2));
    ci = getComplexData('taxonomicID',1,'modelAdapter',adapter);
    c = ci(strcmp({ci.complexID},'CPX-C'));
    [prots,o] = sort(c.protID);
    st = c.stochiometry(:).';
    verifyEqual(testCase, prots(:).', {'PA1','PB1'})
    verifyEqual(testCase, st(o), [3 2])
end

function testGetComplexDataSkipsSubComplexNotInData_tc0835(testCase)
    % CPX-C holds 2 x CPX-B and 3 x CPX-A, but CPX-A is not in the data: the
    % complex has PB1 with stoichiometry 2, and the file is written.
    complexStub(testCase, {'CPX-B';'CPX-C'})
    adapter = projectAdapter(testCase, cell(0,2));
    ci = getComplexData('taxonomicID',1,'modelAdapter',adapter);
    c = ci(strcmp({ci.complexID},'CPX-C'));
    verifyEqual(testCase, c.protID(:).', {'PB1'})
    verifyEqual(testCase, c.stochiometry(:).', 2)
    verifyTrue(testCase, isfile(fullfile(adapter.params.path,'data','ComplexPortal.json')))
end

function testGetComplexDataComplexWithOnlyLigandsHasNoProteins_tc0836(testCase)
    % CPX-L has an RNA and a ligand only: it is not a complex of complexes
    % and has no proteins.
    complexStub(testCase, {'CPX-L';'CPX-B'})
    adapter = projectAdapter(testCase, cell(0,2));
    ci = getComplexData('taxonomicID',1,'modelAdapter',adapter);
    c = ci(strcmp({ci.complexID},'CPX-L'));
    verifyEmpty(testCase, c.protID)
    verifyEqual(testCase, c.defined, 0)
    verifyEqual(testCase, ci(strcmp({ci.complexID},'CPX-B')).protID(:).', {'PB1'})
end

function testApplyComplexDataMatchesIsoformAndChainIds_tc0837(testCase)
    % Complex P1-PRO_0000000001 x 1, P2-2 x 2 on the enzymes P1 and P2: the
    % row [1 1] becomes [1 2]. The two chains of P3 are cut from one
    % protein, 2 and 1 times: 2 subunits. P4 has 2 isoforms, 2 + 1 = 3
    % subunits. P5 is a complex of 2 copies of one chain. protID_complex keeps the listed ids.
    adapter = projectAdapter(testCase, cell(0,2));
    model.ec.geckoLight = false;
    model.ec.rxns = {'R2';'R3';'R4';'R5'};
    model.ec.genes = {'G1';'G2';'G3';'G4';'G5'};
    model.ec.enzymes = {'P1';'P2';'P3';'P4';'P5'};
    model.ec.rxnEnzMat = [1 1 0 0 0; 0 0 1 0 0; 0 0 0 1 0; 0 0 0 0 1];
    cd1 = struct('complexID',{'C1';'C2';'C3';'C4'},'name',{'c';'d';'e';'f'},'species',{'s';'s';'s';'s'}, ...
        'geneName',{{'G1','G2'};{'G3','G3'};{'G4','G4'};{'G5'}}, ...
        'protID',{{'P1-PRO_0000000001','P2-2'};{'P3-PRO_0000000001','P3-PRO_0000000002'};{'P4-1','P4-2'};{'P5-PRO_0000000001'}}, ...
        'stochiometry',{[1 2];[2 1];[2 1];2},'defined',{1;1;1;1});
    [model,found] = applyComplexData(model,'complexInfo',cd1,'modelAdapter',adapter,'verbose',false);
    verifyEqual(testCase, model.ec.rxnEnzMat, [1 2 0 0 0; 0 0 2 0 0; 0 0 0 3 0; 0 0 0 0 2])
    verifyEqual(testCase, found.protID_complex{1}, {'P1-PRO_0000000001','P2-2'})
end

function testGetComplexDataOtherErrorIsNotHidden_tc0838(testCase)
    % A search request that fails with a server error raises that error.
    stubDir = tempname; mkdir(stubDir);
    writeLines(fullfile(stubDir,'webread.m'), {'function out = webread(url, varargin)'
        'error(''MATLAB:webservices:HTTP500StatusCodeError'',''Server error 500'');'
        'end'})
    addpath(stubDir)
    testCase.addTeardown(@() rmpath(stubDir))
    testCase.addTeardown(@() rmdir(stubDir,'s'))
    adapter = projectAdapter(testCase, cell(0,2));
    verifyError(testCase, @() getComplexData('taxonomicID',1,'modelAdapter',adapter), ...
        'MATLAB:webservices:HTTP500StatusCodeError')
end

function testGetComplexDataReportsFailedDetailRequests_tc0839(testCase)
    % The detail request of CPX-X fails with a 429: the warning lists it and
    % the complex is not in the result or in the file.
    complexStub(testCase, {'CPX-B';'CPX-X'})
    adapter = projectAdapter(testCase, cell(0,2));
    lastwarn('')
    ci = getComplexData('taxonomicID',1,'modelAdapter',adapter);
    [~,warningID] = lastwarn;
    verifyEqual(testCase, warningID, 'getComplexData:missingComplexes')
    verifyEqual(testCase, {ci.complexID}, {'CPX-B'})
    json = jsondecode(fileread(fullfile(adapter.params.path,'data','ComplexPortal.json')));
    verifyEqual(testCase, numel(json), 1)
end

function testGetECfromGEMHelpDescribesEcRxns_tc0840(testCase)
    % ecRxns marks the entries that are populated; the others are kept.
    model.rxns = {'R1';'R2'};
    model.eccodes = {'1.1.1.1';'2.2.2.2'};
    model.ec.rxns = model.rxns;
    model.ec.geckoLight = false;
    model.ec.eccodes = {'9.9.9.9';'9.9.9.9'};
    model = getECfromGEM(model,'ecRxns',[true;false]);
    verifyEqual(testCase, model.ec.eccodes, {'1.1.1.1';'9.9.9.9'})
    h = help('getECfromGEM');
    verifyTrue(testCase, contains(h,'is populated by this function. Entries'))
    verifyFalse(testCase, contains(h,'should be kept'))
end

function testApplyECcodesLightModelJoinsIsozymeRows_tc0841(testCase)
    % 001_R1 has 1.1.1.1;2.2.2.2 and 002_R1 has 2.2.2.2;3.3.3.3: R1 gets
    % 1.1.1.1;2.2.2.2;3.3.3.3.
    model.rxns = {'R1';'R2'};
    model.eccodes = {'';''};
    model.ec.rxns = {'001_R1';'002_R1'};
    model.ec.eccodes = {'1.1.1.1;2.2.2.2';'2.2.2.2;3.3.3.3'};
    model.ec.geckoLight = true;
    model = applyECcodes(model);
    verifyEqual(testCase, model.eccodes, {'1.1.1.1;2.2.2.2;3.3.3.3';''})
end

function testDownloadUniProtWithoutProteinsRaisesAndKeepsTheFile_tc0842(testCase)
    % The response of a query without a hit is the header line only: no file
    % is written, and an existing file is kept.
    stubDir = tempname; mkdir(stubDir);
    writeLines(fullfile(stubDir,'urlwrite.m'), {'function varargout = urlwrite(url, filePath, varargin)'
        'fid = fopen(filePath,''w''); fprintf(fid,''Entry\tGene Names (ordered locus)\tEC number\tMass\tSequence\n''); fclose(fid);'
        'varargout{1} = filePath;'
        'end'})
    addpath(stubDir)
    testCase.addTeardown(@() rmpath(stubDir))
    testCase.addTeardown(@() rmdir(stubDir,'s'))
    f = [tempname '.tsv'];
    verifyError(testCase, @() downloadUniProt(55929, f), 'downloadUniProt:noProteins')
    verifyFalse(testCase, isfile(f))
    writeLines(f, {'existing'})
    testCase.addTeardown(@() delete(f))
    verifyError(testCase, @() downloadUniProt(55929, f), 'downloadUniProt:noProteins')
    verifyEqual(testCase, strtrim(fileread(f)), 'existing')
end

function testDownloadKEGGKeepsEntriesWhenKeggReturnsFewer_tc0843(testCase)
    % KEGG returns G1 but not G2 for a batch of two: the file has the row of
    % G1 and a warning gives the number of missing genes.
    stubDir = tempname; mkdir(stubDir);
    writeLines(fullfile(stubDir,'webread.m'), {'function out = webread(url, varargin)'
        'if contains(url,''/list/'')'
        '    out = sprintf(''tst:G1\tdesc\ntst:G2\tdesc\n'');'
        'else'
        '    out = sprintf([''ENTRY       G1                CDS       T01\nNAME        a\nORTHOLOGY   K00001  alcohol dehydrogenase [EC:1.1.1.1]\n'' ...'
        '        ''DBLINKS     UniProt: P1\nAASEQ       4\n            MKKV\nNTSEQ       12\n            atgaaaaaagtt\n///\n'']);'
        'end'
        'end'})
    addpath(stubDir)
    testCase.addTeardown(@() rmpath(stubDir))
    testCase.addTeardown(@() rmdir(stubDir,'s'))
    f = [tempname '.csv'];
    testCase.addTeardown(@() delete(f))
    verifyWarning(testCase, @() downloadKEGG('tst',f,'kegg'), 'downloadKEGG:missingGenes')
    lines = strsplit(strtrim(fileread(f)),newline);
    verifyNumElements(testCase, lines, 1)
    verifyTrue(testCase, startsWith(lines{1},'P1,G1,G1,1.1.1.1'))
end

function testGetECfromDatabaseKeepsUniprotConflictWhenKeggFindsNothing_tc0844(testCase)
    % G1 has two UniProt proteins with different EC numbers, the first one
    % has the incomplete EC 1.1.1.-, so KEGG is searched and has no entry: the
    % conflict is still reported.
    files = {'uniprot.tsv', sprintf('Entry\tGene Names\tEC number\tMass\tSequence\nPA\tG1\t1.1.1.-\t10000\tM\nPB\tG1\t2.2.2.2\t20000\tM\n'); ...
             'kegg.tsv', sprintf('PX,GX,GX,,1000,"",M\n')};
    adapter = projectAdapter(testCase, files);
    model.genes = {'G1'};
    model.ec.geckoLight = false;
    model.ec.rxns = {'R1'};
    model.ec.genes = {'G1'};
    model.ec.enzymes = {'PA'};
    model.ec.rxnEnzMat = 1;
    model.ec.eccodes = {''};
    verifyWarning(testCase, @() getECfromDatabase(model,'modelAdapter',adapter,'action','display'), ...
        'getECfromDatabase:conflicts');
end

function adapter = projectAdapter(testCase, files)
    % Temporary project folder with data/<name> files; files is an n-by-2
    % cell array {name, text}.
    addpath(fullfile(findGECKOroot,'test','unit_tests','ecTestGEM'));
    adapter = ModelAdapterManager.getAdapter(fullfile(findGECKOroot,'test','unit_tests','ecTestGEM','TestGEMAdapter.m'));
    project = tempname; mkdir(fullfile(project,'data'));
    testCase.addTeardown(@() rmdir(project,'s'))
    for k = 1:size(files,1)
        fid = fopen(fullfile(project,'data',files{k,1}),'w'); fprintf(fid,'%s',files{k,2}); fclose(fid);
    end
    adapter.params.path = project;
end

function writeLines(file, lines)
    fid = fopen(file,'w'); fprintf(fid,'%s\n',lines{:}); fclose(fid);
end

function complexStub(testCase, ids)
    % Replaces webread by a stub of the Complex Portal. The search returns
    % ids. CPX-A holds protein PA1, CPX-B protein PB1, CPX-C 2 x CPX-B and
    % 3 x CPX-A, CPX-L an RNA and a ligand, CPX-X answers with a 429 error.
    stubDir = tempname; mkdir(stubDir);
    quoted = strjoin(strcat('''',ids,''''),';');
    writeLines(fullfile(stubDir,'webread.m'), {'function out = webread(url, varargin)'
        'if contains(url,''/search/'')'
        ['    ids = {' quoted '};']
        '    out.size = numel(ids);'
        '    out.elements = struct(''complexAC'',ids(:));'
        '    return'
        'end'
        'id = extractAfter(url,''complex/'');'
        'mk = @(t,n,i,s) struct(''interactorType'',t,''name'',n,''identifier'',i,''stochiometry'',s);'
        'out.complexAc = id; out.name = id; out.species = ''s'';'
        'switch id'
        '    case ''CPX-A'', out.participants = mk(''protein'',''GA'',''PA1'',''minValue: 1, maxValue: 1'');'
        '    case ''CPX-B'', out.participants = mk(''protein'',''GB'',''PB1'',''minValue: 1, maxValue: 1'');'
        '    case ''CPX-C'', out.participants = [mk(''stable complex'',''CPX-B'',''CPX-B'',''minValue: 2, maxValue: 2''), mk(''stable complex'',''CPX-A'',''CPX-A'',''minValue: 3, maxValue: 3'')];'
        '    case ''CPX-L'', out.participants = [mk(''ribonucleic acid'',''r'',''URS0000000001'',''minValue: 1, maxValue: 1''), mk(''small molecule'',''l'',''CHEBI:15377'',''minValue: 1, maxValue: 1'')];'
        '    otherwise, error(''MATLAB:webservices:HTTP429StatusCodeError'',''Too many requests'');'
        'end'
        'end'})
    addpath(stubDir)
    testCase.addTeardown(@() rmpath(stubDir))
    testCase.addTeardown(@() rmdir(stubDir,'s'))
end
