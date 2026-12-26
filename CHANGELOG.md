# Changelog

## Unreleased

### Breaking changes

* Assign the standard pseudoenzyme in `getStandardKcat` to a reaction whose rows in `model.ec` all have no enzyme, which happens when none of its genes is in `uniprot.tsv` or `kegg.tsv`, and remove those rows, so that the reaction has one row (was: the row without an enzyme stayed, `fillZeroKcat` wrote the standard kcat and the source `standard` into it, and `applyKcatConstraints` gave it no protein cost, so the reaction was unconstrained under a source that says it is constrained).
* Keep the kcat and the source of a row without an enzyme in `getStandardKcat` with `fillZeroKcat` true, as for a spontaneous reaction, which the filters keep out of the standard pseudoenzyme (was: the standard kcat and the source `standard`, which constrain nothing).
* Refuse an OKP method without parameters in `kcatCombineParams.tsv` (CatRange) when `model_adapter.toml` is read and a stage combines it, with a message that lists the methods that can be combined (was: an error when the kcats were assigned).
* Raise `kcatAssignment:config` for a select stage that lists `brenda`, `sabio_rk` or an unknown `database_` tier; the BRENDA rows are read through `database_exact`, `database_top` and `database_bottom` (was: the stage selected nothing, without a message).
* Raise `collectKcats:noKcat`, which names the `data/kcats` folder, when `standard` is true and no source file gave a kcat for any reaction (was: every kcat was NaN with the source `standard`).
* Raise `applyKcatConstraints:unknownReaction` for an identifier in `updateRxns` that is not in `model.ec.rxns` of a full model (was: the identifier was ignored).
* Stop `cmaesKcatTuning` and `tunePriorPenaltyWeight` with an error when the screen finds no kcat with an effect, and return an empty mask with a warning from `selectTunableMask` (was: every kcat became tunable).
* Raise an error in `bestParsimonious` when every RMSE is NaN (was: an empty structure).
* Add the action (OE, KD or KO) as sixth column of `fseof.rxnTargets` and `fseof.transportTargets` of `ecFSEOF`, and as column `action` of `ecFSEOF_rxns.tsv` and `ecFSEOF_transporter.tsv` (was: five columns).
* Raise an error in `loadAdapterParams` that names the key when a value in `model_adapter.toml` has the wrong type, such as text for a number (was: accepted, so `reviewed = "false"` counted as true).
* Raise an error in `loadAdapterParams` when `conv_gem` or `org_name` is missing (was: an error of a later function).
* Give a UniProt accession one enzyme in `model.ec`: `ec.enzymes`, `ec.mw`, `ec.sequence`, `ec.concs` and the columns of `ec.rxnEnzMat` have one entry per accession, `ec.genes` holds the model genes of the accession sorted and joined with `;` (`G1;G2`; the gene id for one gene), and `ec.rxnEnzMat` is the number of copies (2 for `G1 and G2`, 1 in two rows for `G1 or G2`) (was: one enzyme per gene with the accession repeated, so `ec.genes` held one gene id per entry). `makeEcModel` takes the molecular weight and sequence of an entry from UniProt before one from KEGG, then of the first gene, and stops with `makeEcModel:geneIdWithSemicolon` for a gene id with `;` that has an enzyme. A model without shared accessions is the same as before. `splitEcGenes` splits an entry.
* Merge the repeated accessions of a model with the new `mergeSharedEnzymes` in `loadEcModel`, `upgradeEcModel` and `saveEcModel`, with the warning `mergeSharedEnzymes:merged`, so that the shipped light human ecModel loads with 2419 enzymes (was: 2422, with `P0DUB6` three times and `P12532` twice). A model read with `readYAMLmodel` should be passed through it.
* Add a new gene of `addNewRxnsToEC` whose accession is in `model.ec.enzymes` to that enzyme, and give two new genes with one new accession one enzyme; `enzAdded` lists the new enzymes only (was: the gene was dropped from `model.ec`, with a warning). A gene id with `;` in `newEnzymes` stops with `addNewRxnsToEC:geneIdWithSemicolon`. A gene that the entry of the enzyme already holds changes nothing (was: a warning).
* Block the reactions whose gene rule is false without the gene to find the essentiality of a gene in `ecFSEOF`, also in a light ecModel (was: only the usage reaction of the enzyme of the gene was blocked, and a light ecModel, which has none, gave no essential gene). The result of a gene with its own accession in a full ecModel is the same, except that its reactions without a kcat are blocked as well.
* Raise `loadProtData:replicateMismatch` in `loadProtData` when a `protData` structure has another number of columns than `replPerCond` sums to (was: an index error for fewer columns, and additional columns were ignored).
* Raise `calculateFfactor:invalidRow` in `calculateFfactor` for a row of `paxDB.tsv` with a level that is not a number, such as one with a decimal comma, or with fewer than three columns (was: reading stopped at that row or continued in the wrong column, and f was calculated from what was read). A level of `NA` or `NaN` or an empty one counts as not measured (was: reading stopped at `NA`).
* Raise `setProtPoolSize:invalidValue` in `setProtPoolSize` for a negative or NaN `Ptot`, `f` or `sigma`, or an infinite value combined with 0 (was: the bound of the protein pool became negative or NaN).
* Apply the filters of `loadProtData` when `filterData` is given as `[]`, as when it is left out (was: no filtering, so the abundances of such a call change).
* Use the EC number whose deepest class with measurements is deepest in `ecTreeEstimate` when none of the EC numbers of a reaction has measurements of its own (was: the first EC number, also when its class had no measurement and that of another had). This changes the estimate of `kcatsFromECTree` for such reactions.
* Leave out the rows whose kcat or specific activity is not above 0 in `loadBRENDAdata`, a value that is not a number included (was: with `kcatAggregation` `'median'` such a row could be the match of a reaction, with a kcat of 0 or NaN).
* Report a source file that was gathered for some of the reactions only (`ecRxns`) as outdated in `updateKcatSources`, which gathers the file of `brenda` and `ec_tree` again (was: current).
* Leave a `dlkcat` or `okp_<method>` file that was gathered for some of the reactions only out of the files that `updateKcatSources` gathers again, because gathering it reads the prediction of the same job, and give in its note the call that runs the method for all reactions (was: the file was reported as current).
* Raise `kcatsFromHomologs:k` in `kcatsFromHomologs` for a `k` that is not a finite whole number of 1 or higher (was: an index error or a kcat of NaN; `Inf` used every homolog and was recorded as the `k` of the source file).
* Take `ecRxns` of `kcatsFromECTree` as a logical vector, as indices or as names of `model.ec.rxns`, and raise `kcatsFromECTree:ecRxns` for a logical vector of another length than `model.ec.rxns`, an index outside it, or a name it does not hold (was: names and indices outside the rows stopped with an indexing error of MATLAB, and a logical vector shorter than `model.ec.rxns` selected the reactions it covered).
* Raise `kcatsFromECTree:ecRxns` for an `ecRxns` that is given and selects no reaction, such as `[]` or a logical vector without a true entry (was: kcats were estimated for no reaction and an empty source file was written).
* Raise `kcatsFromDLKcat:ecRxns` for an `ecRxns` that is given and selects no reaction (was: with `via` `'okp'` the error `kcatsFromOKP:ecRxns`, with `via` `'docker'` a run for all reactions, and with `via` `'file'` no error).
* Raise `kcatsFromOKP:ecRxns` for a logical `ecRxns` without a true entry, as for `[]` (was: accepted, and the job covered no reaction).
* Take `ecRxns` of `kcatsFromDLKcat` as a logical vector, as indices or as names of `model.ec.rxns`, as `kcatsFromECTree` and `kcatsFromOKP` do (was: a logical vector only, and another form stopped with "ecRxns should be provided as logical vector").
* Raise `kcatsFromDLKcat:noSequence` in `kcatsFromDLKcat` when none of the enzyme and substrate pairs has a protein sequence (was: an input file of rows with an empty sequence, which gave no kcat).
* Raise `ecFVA:notDerived` in `ecFVA` before the solves when a reaction of `model.rxns` is not in the ecModel (was: the same message without an identifier, after all solves, so the whole analysis was lost).
* Make the folder of `filePath` in `ecFSEOF` with `outputFile` true before the solves, and raise `ecFSEOF:filePath` when it cannot be made (was: `writetable` stopped with "Unable to open file" after the analysis, and the result was lost).
* Raise `reviewKcatAssignment:include` in `reviewKcatAssignment` for an `include` name other than `standard-fallback` and `tied-isozymes` (was: the name had no effect).
* Raise `sensitivityTuning:protToIgnore` in `sensitivityTuning` for a protein that no reaction of the model uses, in the full and in the light ecModel (was: an error about a non-scalar uniform output in the full ecModel, and the protein was ignored in the light one).
* Use the objective value of the model as the growth rate of a sigma in `sigmaFitter`, as `sigma_fitter` of geckopy does (was: the flux of the objective reaction, so a weight on it was left out, and a model with more than one objective reaction fitted the wrong sigma or stopped with an index error).
* Rank the enzymes in `relaxProteomicsGreedy` by the effect of their usage bound on growth, the reduced cost of the usage reaction (was: the largest absolute shadow price of the protein, which an enzyme below its bound also has when the protein pool limits growth) (#35).
* Stop `relaxProteomicsGreedy` with the warning `relaxProteomicsGreedy:notLimiting` and `converged` false when no remaining enzyme bound limits growth (was: the other enzymes were relaxed one by one, until none was left or `maxIterations` raised an error) (#35).
* Keep the kcats of an OpenKineticsPredictor job only in `data/kcats/okp_<method>.tsv`; `kcatsFromOKP` removes the job and its input when it writes that file (was: `OKP_job_<method>.txt`, `OKP.csv` and `OKP_output_<method>.csv` stayed in `data/`).
* Read `data/kcats/okp_<method>.tsv` in `kcatsFromOKP` when no job is waiting; `'resubmit', true` submits a new job (was: the result was fetched again).
* Move the job, input and result files of earlier versions to `legacy` in `upgradeGECKOproject` when their kcats are in `data/kcats`.

### Fixes

* Take one identifier as char or string for `zeroFlux` and `protToIgnore` of `sensitivityTuning`, and raise `sensitivityTuning:idList` for a value that is neither text nor a cell array of identifiers (was: a char `zeroFlux` bound no reaction and gave no message, and a char or `[]` `protToIgnore` stopped with a type error).
* State in the help of `sigmaFitter` that sigma is fitted to the objective of the model, and that the bounds of the objective reaction are `[0, 1000]` in the returned model.
* Name the column of `fluxData.tsv` that holds the oxygen flux in the help of `condition` of `sensitivityTuning`, and keep the help of `maxFlux` on its own line.

* Turn a reaction with both bounds negative round in `makeEcModel`, as one forward reaction with bounds `[-ub, -lb]` (was: split into a forward reaction with bounds `[0 0]` and a `_REV` reaction).
* Remove the rows of an isozyme that lost a subunit from the `ec` structure in `getSubsetEcModel` of a light ecModel (was: the row stayed, with the remaining subunits only).
* Return the reaction ids and names of a light ecModel in `getReactionsFromEnzyme` (was: an index error).
* Accept `newRxns` without `grRules` in `addNewRxnsToEC` (was: an error about a missing field).
* Stop `addNewRxnsToEC` before the model is changed, with an error that lists the genes of `grRules` that have no enzyme (was: an index error).
* Strip `_REV` and `_EXP_<n>` only at the end of a reaction id in `getSubsetEcModel` (was: anywhere in the id, so `R5_REVX` was not found).
* Change only the exponents of numbers (`e-005` to `e-05`) when `saveEcModel` writes SBML, keep the temporary copy outside the current folder and close only its own files (was: every `-00` in a line with `-00` followed by a digit, in names and notes too, the copy `backup.xml` in the current folder, and `fclose('all')`).
* Document `newEnzymes.mw` of `addNewRxnsToEC` as a numeric vector in Da (was: a cell array).
* Read `fluxes` of `getEnzymeUsage` as a column vector, so a row vector gives the same usages (was: `capUsage` was a matrix of enzymes by enzymes, which gave wrong enzymes or an index error in `reportEnzymeUsage`).
* Give the enzymes a shadow price of NaN in `getEnzymeBottlenecks` when the solver returns no dual values, such as SCIP (was: an index error, so no ranking was returned).
* Make `model.rev` of `makeEcModel` double (was: logical), so `saveEcModel` works with the current RAVEN.
* Leave the gene names of `ecFSEOF` empty for a model without `geneShortNames` (was: an error).
* Report a missing `gr_exp` in `sensitivityTuning` before the model is changed.
* Run `checkRaven` in `GECKOInstaller.install`, which downloads the binaries of RAVEN that are missing, such as those of libSBML, and tests them and the solvers (was: only the version of RAVEN was checked).
* Run all test classes of `test/unit_tests` as GitHub Actions (was: `geckoCoreFunctionTests` only).
* Take the DIAMOND executable from the folder that `downloadRavenBinaries` reports, so `kcatsFromHomologs` also works when RAVEN's `src/external` cannot be written, and stop with a message that names the remedy when DIAMOND is not found.
* Fall back to the MATLAB preferences folder, then the temporary folder, for the BRENDA files of `fetchBrendaAsset` when the `databases` folder of GECKO cannot be written.
* Say in the error for RAVEN 2 that RAVEN 3 is a separate installation and that GECKO 3 works with RAVEN 2 (was: advice to upgrade).
* Fix `GECKOInstaller` giving the update advice for git to installations without git, and the other way round.
* Look up genes in `getECfromDatabase` for KEGG with `getKeggCompatibleGenes` of the adapter (was: `getUniprotCompatibleGenes`, so an adapter that changes the KEGG gene names gave no KEGG EC number).
* Give every model gene that `uniprotConversion.tsv` maps to one UniProt entry the EC number of that entry in `getECfromDatabase` (was: only the last gene of the entry).
* Keep the conflicts of the UniProt search in `getECfromDatabase` when the KEGG search for an incomplete EC number finds nothing (was: the conflicts were lost).
* Leave an enzyme without molecular weight out of the cost of its reactions in `applyKcatConstraints`, with a warning (was: with `geckoLight` no reaction got a `prot_pool` coefficient, and a full model got NaN coefficients).
* Pair the sub-complexes of a complex of complexes with their stoichiometries by identifier in `getComplexData`, skip a sub-complex that is not in the data, and give a complex with only ligands or nucleic acids no proteins (was: stoichiometries exchanged between sub-complexes, or an index error that stopped the download).
* Raise the error of a failing Complex Portal search in `getComplexData`, and list the complexes whose request failed in the warning `getComplexData:missingComplexes`, leaving them out of `ComplexPortal.json` (was: an unrelated error for the search; an empty row without message for a failing complex).
* Match isoform and chain identifiers of Complex Portal (`P12345-2`, `P12345-PRO_0000033763`) on the accession in `applyComplexData`, and add the stoichiometries of subunits with the same accession; different chains of one accession count with the highest of their stoichiometries (was: such complexes never matched; the last of several equal identifiers was used).
* Describe `ecRxns` of `getECfromGEM` as the entries that are populated (was: the entries that are kept).
* Copy the EC numbers of a light ecModel in `applyECcodes`, joining those of the isozyme rows of one reaction (was: nothing was copied, as `ec.rxns` have the prefix `001_`).
* Stop `downloadUniProt` with the error `downloadUniProt:noProteins` when the query returns no protein, and keep an existing file (was: a header-only file that later runs reused).
* Keep the genes that KEGG returns in `downloadKEGG` and warn with `downloadKEGG:missingGenes` for the genes it leaves out (was: an error that stopped the download).
* Make `kcatsForReactions` with `'okp', true` use the first method of `[kcat_sources.okp] method` (was: an error for the unknown field `okpMethods`).
* Make `updateKcatSources` compare what a source file was computed from (EC numbers, enzymes, sequences, SMILES) with the model, from a new `# inputs:` header line that `saveKcatSource` writes (`kcatSourceInputs` makes the fingerprints); a file without the line is reported as current with the note that it has no record of its inputs (was: a change of the model was not noticed).
* Record the enzymes, sequences and SMILES of the model in the job file of `kcatsFromOKP` when a job is submitted, and write that record to the source file when its result is fetched. `updateKcatSources` reports the file as outdated when the model has changed since the job was submitted, with the call that submits a new job (was: the record of the model at the time of the fetch, so the file became current without predictions for new enzymes and substrates).
* Say in the message about `[kcat_sources.okp] method` that a list of method names is accepted (was: "must be a string").
* Assign an OKP prediction in `kcatsFromOKP` only to the reactions that have the enzyme and substrate of the input, after the currency metabolites are left out (was: to every reaction of the enzyme that consumes the metabolite).
* Write one row per sequence and SMILES, in the order of first occurrence, in the OKP input (was: one row per reaction, enzyme and substrate, with repeated rows).
* Make the organism of `fuzzyKcatMatching` at position 42 of the KEGG list (such as *Cricetulus griseus*) use the closest organism (was: any organism, so the maximum over all organisms).
* Match a model organism that is not in the KEGG list to the first KEGG organism of its genus in `fuzzyKcatMatching`, as geckopy does (was: any organism).
* Find the EC numbers of specific activities in `fuzzyKcatMatching` when the wildcard prefix occurs again in the code, such as `1.1.` in `1.1.1.1` (was: the EC number was left out).
* Match the substrates that follow a metabolite without a name in `fuzzyKcatMatching` (was: the substrate loop stopped at the first empty name).
* Match a reaction without a substrate in `fuzzyKcatMatching` at the levels that do not use the substrate, as geckopy does (was: kcat 0).
* Look up the KEGG organisms of the BRENDA rows in `fuzzyKcatMatching` in a map and group the DIAMOND hits by query in `kcatsFromHomologs`; the results are the same.
* Read `measurements.tsv.xz` in `kcatsFromHomologs` (was: only `measurements.tsv`, otherwise the BRENDA release was downloaded).
* Write the input of `kcatsFromDLKcat` with `'via', 'docker'` to a temporary file and replace `data/DLKcat.tsv` only after a successful run (was: the earlier predictions were overwritten before the run).
* Treat the first line of `data/DLKcat.tsv` as a header only when its kcat field is not a number (was: always, so a file without a header lost a row).
* Percent-encode the metabolite name in the PubChem request of `findMetSmiles` (was: a name with `/`, `?`, `#` or `%` failed and was cached as without a match).
* Remove the standard enzyme of an earlier call before `collectKcats` and `getStandardKcat` count or add rows, so that a second `assignKcats` or `getStandardKcat` gives the ec, S and bounds of the first call (was: the rows and the enzyme cost of the standard enzyme were added again, and the standard kcats of the first call counted in the medians of the second).
* Use indices of `model.rxns` for the reactions with a GPR and no ec row in `getStandardKcat` (was: positions among the reactions with a GPR, so a reaction added later got no standard kcat and another reaction could get it).
* Clear the `prot_pool` coefficient of the reactions of the standard enzyme and update the right reactions in `removeStandardKcat` of a light model (was: the coefficient stayed, and ec rows were used as indices of `model.rxns`).
* Use every row of `custom.tsv` as a custom kcat, whatever its source column says, an empty one included; the label is kept in the detail as `source=<label>` (was: rows labelled `brenda` or `sabio_rk`, or with an empty source, were dropped without a message).
* Treat a NaN kcat as unset in `assignKcatValues`: NaN values of the list are discarded, and `overwrite` `false` and `ifHigher` write over a NaN kcat of the model (was: `false` kept it and `ifHigher` did not replace it).
* Count the isozymes of a light model (`001_R2`, `002_R2`) as one reaction in the repeated-value check of `reviewKcatAssignment` (was: as two reactions).
* Accept source names that are no valid field name, such as `my-src`, in `collectKcats`; the field of `report.sources` is made with `matlab.lang.makeValidName` (was: an error).
* Test the usage upper bounds of all measured enzymes and the protein pool together, then of all enzymes, in `flexibilizeEnzConcs` before it states that growth is not limited by enzymes, and state which test increases growth (was: it stated that the growth rate is not related to enzyme constraints when several enzymes limit growth together).
* Make `relaxEnzConcs:infeasible` test all usage upper bounds and the protein pool at 1000, and name the enzymes without a concentration that limit growth (was: it stated that the target is not limited by protein when the upper bound of an unmeasured enzyme was the cause).
* Raise `loadProtData:invalidCell` with the row and column for a cell of the proteomics file that is not a number, `NA`, `na`, `NaN`, `#VALUE!` or empty, and mention decimal commas (was: an error from `cell2mat` that did not name the cell).
* Decide in `reportEnzymeUsage` whether a reaction carries an enzyme from the usage it draws, above 1e-7 mg/gDCW (was: from the flux of the reaction, which left a slow enzyme at its cap without reaction rows in the high-capacity table).
* Keep the measured value of a UniProt ID that is also in a row without a value in `fillEnzConcs`, and warn with `fillEnzConcs:differentValues` for different measured values (was: the last row, also when it had no value).
* Name `relaxEnzConcs` in the warning of `flexibilizeEnzConcs` for a model without a solution, which `relaxEnzConcs` can relax.
* Document in `flexibilizeEnzConcs` that the growth rate of the returned bounds can be up to 0.25 % below `expGrowth`.
* Give the flux of `mapRxnsToConv` and the range of `ecFVA` for a reaction that only runs backwards in the conventional model (lb < 0, ub <= 0) in the direction of that model, and return such reactions as fourth output of `mapRxnsToConv` (was: the sign of the ecModel, where `makeEcModel` stores the reaction turned round).
* Tie the isozyme rows of a light ecModel (`001_R2`, `002_R2`) in `isozymeTieMap` (was: never tied).
* Solve only the reactions of `model` in `ecFVA` (was: also `usage_prot_*` and `prot_pool_exchange`, which are not returned).
* Increase only the isozyme row of a light ecModel that sets the enzyme cost of the reaction in `sensitivityTuning`, and report that row (was: all rows of the reaction were multiplied and the first was reported).
* Warn in `sensitivityTuning` when a condition has an oxygen flux of 0 and the TOML adapter has no `make_model_anaerobic`, or the adapter class no `makeModelAnaerobic`, naming the condition (was: no message).
* Order the pre-releases of one version in `GECKOInstaller` by type and number: 4.0.0b2 is older than 4.0.0b10 and 4.0.0rc1 (was: they counted as equal).
* Add the GECKO folders to the MATLAB path in `GECKOInstaller.install` when a folder above GECKO has `doc`, `.git` or `tutorials` in its name (was: no folder was added).
* Accept a relative path and a trailing separator in `upgradeGECKOproject` (was: file names were cut in the report and in the `legacy` folder).
* Count empty lines in the line numbers of the script rows of `upgradeGECKOproject` (was: they were skipped).
* List calls of `getKcatAcrossIsozymes` in `upgradeGECKOproject`.
* Write the upgraded ecModel in `upgradeGECKOproject` before the original is moved to `legacy` (was: after it, so a failed write left no ecModel in `models`).
* Write `project_format = 4` in the `model_adapter.toml` of `createGECKOproject`.
* Run the functions of `[matlab] make_model_anaerobic` and `change_protein_biomass` from the `code` folder of the project of the adapter (was: of the project whose adapter was made last, when both have a function of that name).
* Clear the default adapter with `ModelAdapterManager.setDefault()` (was: an error).
* Name Gurobi as another solver in the GLPK warning.
* Give the usage reaction of an enzyme with several genes the rule `G1 or G2` in `makeEcModel` (was: the rule of the first gene, so that the knock-out of the first gene stopped the reactions of the second).
* Keep an enzyme, its `prot_` metabolite and its usage reaction in `getSubsetEcModel` as long as one of its genes remains, with the remaining genes in `ec.genes` (was: the usage reaction went with the first gene and `prot_<accession>` stayed without a usage reaction).
* Remove the row of a light isozyme in `getSubsetEcModel` when its isozyme needs a removed gene, also for a gene without an enzyme and for a model that is a subset already (was: only the rows of a removed enzyme). The new `getLightIsozymes` gives the genes of the isozyme of each row.
* Couple a reaction of a new gene of an existing accession to the enzyme in `addNewRxnsToEC` (was: an index error).
* Look up the EC numbers of all genes of an enzyme in `getECfromDatabase`, once for each distinct number (was: one entry for each gene).
* Count one accession as one subunit in `applyComplexData`, with the stoichiometry of Complex Portal replacing the number of copies, also when it is lower (was: an accession of two genes counted twice, so the reaction did not match the complex, or only one of the two columns got the stoichiometry).
* Return all reactions of an enzyme with several genes in `getReactionsFromEnzyme` (was: an index error or the reactions of one gene).
* Put a measured concentration on the one enzyme of the accession in `fillEnzConcs` (was: on the first of the entries of the accession only).
* Count an accession with several genes as measured in `getIsozymeCoverage` and `zeroUnmeasuredIsozymes` (was: the entry without the value counted as unmeasured and the usage was set to 0).
* List an enzyme once in `getEnzymeUsage`, `getEnzymeBottlenecks` and `reportEnzymeUsage` (was: once for each gene, so the usages added up above the real usage).
* Count the genes of one accession as copies of one subunit in `getComplexFamilies` and `levelComplexConcs` (was: as two subunits).
* List an enzyme once in `flexibilizeEnzConcs`, `relaxEnzConcs`, `relaxProteomicsGreedy` and `getConcControlCoeffs` (was: once for each gene, and only the first entry was found by identifier).
* Find the reactions of the second gene of an accession in the light branch of `sensitivityTuning` (was: an index beyond the number of reactions).
* Return with the warning `relaxProteomicsGreedy:infeasible`, no relaxed enzymes and `converged` false from `relaxProteomicsGreedy` for a model without an optimal solution (was: an error about the field `sPrice`).
* Accept an infinite bound of `prot_pool_exchange`, as set by `setProtPoolSize` with `Ptot` `Inf`, in `relaxEnzConcs` (was: a solver error).
* Keep a lower bound of the biomass reaction above `expGrowth` in the calculation of `relaxEnzConcs` (was: replaced by `expGrowth`, so the returned model could be infeasible without a message).
* Use the default of every option of `loadProtData` that is given as `[]` (was: an error for most options).
* List a subunit with a small concentration in `result.adjusted` of `levelComplexConcs` when its concentration changes (was: left out below about 5e-4 mg/gDCW, because the tolerance was absolute).
* Give the warning `fillEnzConcs:noMatch` in `fillEnzConcs` when no protein of `protData` is an enzyme of the model with a measured value (was: all concentrations became NaN without a message).
* Say in the errors of `constrainEnzConcs`, `relaxEnzConcs`, `flexibilizeEnzConcs` and `getConcControlCoeffs` that a light ecModel has no usage reactions (was: the advice to run `makeEcModel`, or an index error).
* Document that `minVal` and `cutLowest` of `loadProtData` apply to the mean plus `addStdevs` standard deviations (was: to the mean).
* Read the BRENDA release of `measurements.tsv.xz` in `updateKcatSources` by decompressing the file with `xz`, and warn `updateKcatSources:xz` with the output of the command when that fails, leaving the release uncompared (was: only `measurements.tsv` was read, so a file made from an older release was reported as current).
* Keep the stored result of the earlier job in `kcatsFromOKP` with `'resubmit', true` until the new job is submitted (was: deleted before the submission, so it was lost when the submission failed).
* Stop waiting after one hour in `kcatsFromOKP` with `'wait', true`, and return `done` false, as geckopy does (was: no limit).
* Leave the enzymes without a sequence out of the input of `kcatsFromDLKcat` with `'via', 'docker'` (was: rows with an empty sequence).
* Use the number of reactions in `data/DLKcat_run.txt` only for the output of that run (was: also for a `data/DLKcat.tsv` that replaced it, so a full file was recorded as one for some of the reactions).
* Read a `measurements.tsv` without a release line in `loadBrendaMeasurements` (was: the header line was skipped), and accept `measurements` without the field `release` in `kcatsFromECTree` (was: an error after the estimate).
* Read a `measurements.tsv` with Windows line ends in `loadBrendaMeasurements` (was: the carriage return stayed in the name of the last column and in the release, so that column was not found).
* Count the reactions of the `ec_rxns` parameter that `kcatsFromBrenda` writes in the source file as `kcatsFromECTree` and `kcatsFromDLKcat` do (was: the number of rows of `kcatList`, which holds a reaction once per match, so the file could be recorded for more reactions than were selected).
* Look up the KEGG organism of the BRENDA rows once in `fuzzyKcatMatching` (was: again for each reaction and wildcard level); the results are the same.
* Leave the reactions whose kcat is 0 or NaN out of the report of `reviewKcatAssignment` (was: a kcat of 0 was reported as `magnitude`, and five or more reactions with a kcat of 0 or NaN also as `repeated-value`).
* Report `no-ec-evidence` in `reviewKcatAssignment` for a complete EC number that has no row in the BRENDA statistics (was: only for one with specific-activity rows and no kcat row).
* Group the rows of a reaction once in `mergeKcats` and `collectKcats` (was: a search over the whole list per reaction, which took minutes for a genome-scale model); the results are the same.
* Say in the help of `removeStandardKcat` that the rows of the standard pseudoenzyme are removed with it, also when they have a tuning status (was: a row with a tuning status is kept, which holds for the rows of real enzymes).
* Name the reverse isozymes `r_0001_REV_EXP_1` in the help of `applyCustomKcats` (was: `r_0001_EXP_1_REV`, which `makeEcModel` does not produce).
* Write `c_source` and `bio_rxn` commented out in `adapterTemplate.toml`, which `createGECKOproject` copies into a new project, and name the yeast-GEM identifiers in their comments (was: `c_source = "r_1714"` and `bio_rxn = "r_4041"`, so a project for any other GEM started with the two reaction identifiers of yeast-GEM).

### Installation

* New: every release has the package `GECKO-<version>-full.zip`, which holds the BRENDA files, so that GECKO runs without a download.
* New: every release has GECKO as MATLAB Add-On `GECKO Toolbox` (`GECKO-<version>.mltbx`), which holds the same files.
* Leave the MATLAB path unchanged in `GECKOInstaller.install` for an Add-On, whose path MATLAB sets, and raise `GECKO:addOn` in `GECKOInstaller.uninstall`, which names the steps to uninstall it (was: MATLAB added the Add-On to the path again at the next start).

### Tutorials

* Use yeast-GEM 9.1.2 in `tutorials/full_ecModel`.
* Take the anaerobic conditions of `tutorials/full_ecModel` from `data/conditions/anaerobic.yml`, the condition file of yeast-GEM (was: a list of changes in `code/anaerobicModel_GECKO.m`).
* Block both directions of the reactions that the anaerobic condition closes (was: only the forward one, so the `_REV` reaction could still carry flux).
* Name HiGHS as the solver to use without a Gurobi licence.
* Correct the parenthesis in `tutorials/light_ecModel/code/HT29_ftINIT.m` (was: a syntax error).
* Relax the enzyme concentrations of `tutorials/full_ecModel` with `relaxEnzConcs`, to the growth rate of the conventional GEM (was: `flexibilizeEnzConcs`, which needs a model with a solution; with the current yeast-GEM the measured concentrations give none).
* Give the OKP and DLKcat predictions of `tutorials/full_ecModel` to every reaction of the current yeast-GEM that has the enzyme and substrate of the prediction, such as the reverse direction of a transport reaction.
* Draw `ecFVA.pdf` and `lightVSfull.pdf` of `tutorials/full_ecModel` in their own figures (was: in the last panel of the Crabtree figure).

## 4.0.0b3 (2026-11-23)

Third beta toward 4.0, relative to 4.0.0b2. It requires RAVEN 3.0.0b3, and `GECKOInstaller` checks for it.

A `model_adapter.toml` written for 4.0.0b2 needs manual changes, and `showAdapterParams` lists the values the adapter resolves to.

### Breaking changes

* Move `updateProtPool`, `applyCustomKcats` and other GECKO 3 functions to `src/deprecated`, and remove `truncateValues` (#33).
* Make `bayesianSensitivityTuning`, `abc_max` and related functions raise `GECKO:removedFunction` (#33).
* Make `runDLKcat`, `collectKcats` and `assignKcats` raise errors for GECKO 3 inputs (#33).
* Remove `parseGECKOargs`, `loadFluxData` and `fillCarbonNum`, and use `parseRAVENargs` everywhere (#38).
* Rename `getKcatAcrossIsozymes` to `fillKcatsFromIsozymes`; the old name warns and forwards (#34).
* Make `[uniprot] id` and `[kegg] id` empty by default (was: the identifiers of *Saccharomyces cerevisiae*) (#33).
* Change the OpenKineticsPredictor, evotune and BRENDA aggregation keys of `model_adapter.toml`, with KinForm-H as the default method (was: CataPro) (#34).
* Override only the keys that a `[kcat_sources.<name>]` table sets (was: it replaced the preset) (#33).
* Remove the default of `gr_exp`, and raise errors for malformed adapter keys and invalid input in `loadDatabases` and related functions (#33, #34).
* Split gene cells of `uniprot.tsv` with several names into one row per name, and remove `splitGeneCells` (#36).
* Use `fluxData.tsv`, `maxGrowth.tsv` and `zeroFlux.tsv` with the column `weight` as experimental data (#38).
* Write the origin `manual` in `setKcatForReactions` and keep the origin of changed kcats in the tuning functions (#32).

### Experiments

* Call the experiments functions of RAVEN in `constrainFluxData`, `loadEvotuneData` and `evotuneScore` (#38).

### Kcat sources

* New: `kcatEvidence` and `kcatsForReactions` show the kcat of every source for selected reactions (#37).
* New: `parseKcatSource` and `formatKcatSource` read and write the provenance of `ec.source` (#32).
* Add the options `via` to `kcatsFromDLKcat` and `jobTag` to `kcatsFromOKP` (#33, #37).

### Proteomics and enzyme usage

* New: `getIsozymeCoverage` and `zeroUnmeasuredIsozymes` handle unmeasured isozymes (#30).
* New: `relaxEnzConcs` relaxes enzyme concentration constraints (#33).
* Change the handling of zero abundances in `loadProtData` and extend `getEnzymeUsage` and `constrainEnzConcs` (#29, #30, #33).

### Model adapter

* New: `showAdapterParams` lists every adapter parameter with its value and origin (#34).

### Fixes

* Fix the defaults of `downloadUniProt` and `loadAdapterParams` (#33).

### Documentation and repository

* Rewrite the tutorials for GECKO 4 and add the GECKO 3 to GECKO 4 page (#33).
* License GECKO under the GNU General Public License v3, as RAVEN.
* Describe the code literally in help texts, comments and the README (#31).

## 4.0.0b2 (2026-11-02)

Second beta toward 4.0, relative to 4.0.0b1. The main changes are kcat source files, `model_adapter.toml` as the adapter, and agreement with geckopy.

### Breaking changes

* Use `brenda_ec_tree`, which estimates kcats from the EC tree, as the default kcat preset (#10).
* Change the handling of replicates and samples in `calculateFfactor` and `loadProtData` (#18).
* Rank the enzymes in `getEnzymeBottlenecks` by the re-solved change of the objective (#20).
* Require RAVEN 3.0.0 and ignore the pre-release suffix of the installed RAVEN (#24).

### Kcat sources

* Keep gathered kcats as kcat source files and read the adapter from `model_adapter.toml` (#1, #3, #9).
* Take BRENDA data from toolbox-assets and allow upgrading GECKO 3 projects (#11).
* Read the OpenKineticsPredictor results of CatRange that are returned as class ranges (#2).
* Divide a BRENDA kcat in `matchKcat` by the coefficient of its substrate (was: the smallest coefficient) (SysBioChalmers/GECKO#484).
* Add the argument `kcatAggregation` to `loadBRENDAdata` and `fuzzyKcatMatching` (SysBioChalmers/GECKO#485).

### Ec models and complexes

* New: `levelComplexConcs` and `getComplexFamilies` handle enzyme complexes (#19).
* Add `perComplex` to `flexibilizeEnzConcs` and record the ecModel format in saved ecModels (#12, #19).

### Fixes

* Fix `getPfbaEnzymes`, `sigmaFitter`, `getStandardKcat` and `getSubsetEcModel` for special cases (#15, #25).
* Split EC numbers on semicolons as well as spaces in `getECstring` (#14).
* Give the same result as geckopy in the scenarios where they differed (#13, #21).

### Documentation and repository

* Point links to CompMetEng and keep `version.txt` and the README version on `main` only (#8, #26).
* Remove references to the retired Bayesian kcat tuning and regenerate the HTML documentation (#16, #17).
* Add the new logo to the README (#22).

## 4.0.0b1 (2026-09-12)

First beta of GECKO 4, which works with RAVEN 3. The main changes are CMA-ES kcat tuning (evotune) and forward-direction protein usage reactions.

### Breaking changes

* Use the forward direction for `usage_prot_<id>` and `prot_pool_exchange`, as in geckopy (was: reverse) (SysBioChalmers/GECKO#419).
* Replace the Bayesian ABC-SMC kcat tuning with evotune (`params.evotune`, `src/kcat_tuning`) (SysBioChalmers/GECKO#477).
* Rename eight functions to verb-first names, such as `getEnzymeUsage`; the old names warn (SysBioChalmers/GECKO#468).
* Flatten `src/geckomat` into `src` and split `utilities` into several folders (SysBioChalmers/GECKO#473).
* Use `kcat.tsv`, `mw.tsv` and `sa.tsv` as BRENDA data, and remove the legacy Python BRENDA scraper (SysBioChalmers/GECKO#436, SysBioChalmers/GECKO#455).
* Take the median kcat of a subsystem in `getStandardKcat` (was: the mean of all mapped rows) (SysBioChalmers/GECKO#475).

### Kcat sources and tuning

* New: `submitOpenKineticsPredictor` and `fetchOpenKineticsPredictor` use the OpenKineticsPredictor REST API (SysBioChalmers/GECKO#441).
* New: `mergeKcats` merges kcat lists and resolves each reaction by `sourcePriority` (SysBioChalmers/GECKO#457).
* New: `reviewKcatAssignment` and `ecStatsFromBrenda` flag kcat assignments to curate before tuning (SysBioChalmers/GECKO#477).
* New: `cmaesKcatTuning` and related functions tune kcats with CMA-ES (SysBioChalmers/GECKO#477).

### Enzyme data and analysis

* New: `downloadKEGG` and `downloadUniProt`, with a KEGG fallback in `makeEcModel` (SysBioChalmers/GECKO#456, SysBioChalmers/GECKO#458).
* New: `getEnzymeBottlenecks` ranks enzymes by the shadow price of their mass balance (SysBioChalmers/GECKO#438).
* New: `getPfbaEnzymes` finds the flux distribution with the lowest enzyme usage (SysBioChalmers/GECKO#439).
* New: `relaxProteomicsGreedy` relaxes proteomics constraints until a target growth rate is reached (SysBioChalmers/GECKO#440).
* Match `calculate_mw` of geckopy in `calculateMW` (SysBioChalmers/GECKO#459).

### Interface

* Accept optional arguments as name-value pairs and write help texts as NumPy-style docstrings (SysBioChalmers/GECKO#415, SysBioChalmers/GECKO#416).
* Warn about GECKO 3 compatibility in `ModelAdapterManager` and compare beta versions in `GECKOInstaller` (SysBioChalmers/GECKO#476, SysBioChalmers/GECKO#482).

### Fixes

* Retry downloads in `downloadKEGG` and identify RAVEN 2.11.0 as newer in `GECKOInstaller` (SysBioChalmers/GECKO#413, SysBioChalmers/GECKO#423).
* Run the tutorial `full_ecModel` end to end on GECKO 4 and RAVEN 3 (SysBioChalmers/GECKO#481, SysBioChalmers/GECKO#483).
