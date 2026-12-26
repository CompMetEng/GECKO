# Changelog

## 4.0.0 (2026-12-25)

First stable release of GECKO 4. It requires RAVEN 3.0.0. The entries list the changes since 4.0.0b3; [GECKO 3 → GECKO 4](https://gecko-docs.readthedocs.io/en/latest/gecko3-to-gecko4.html) describes the changes since GECKO 3.

### Breaking changes

#### Enzymes and the ecModel

* Give a UniProt accession one enzyme in `model.ec`, also when several genes share it (was: one enzyme per gene)
* Join the genes of such an enzyme in `ec.genes` with `;`, and count its copies in `ec.rxnEnzMat`; `splitEcGenes` splits an entry
* Refuse a gene id with `;` in `makeEcModel` and `addNewRxnsToEC`
* Merge repeated accessions in `loadEcModel`, `upgradeEcModel` and `saveEcModel`, with the new `mergeSharedEnzymes`
* Add a new gene of `addNewRxnsToEC` to the enzyme that has its accession (was: the gene was dropped)

#### Kcat sources

* Use the deepest EC class with measurements in `ecTreeEstimate` when a reaction has several EC numbers (was: the first number)
* Leave out BRENDA rows whose kcat or specific activity is not above 0 in `loadBRENDAdata`
* Accept a logical vector, indices or names for `ecRxns` in `kcatsFromECTree` and `kcatsFromDLKcat`
* Stop with `<function>:ecRxns` for an unknown reaction in `kcatsFromECTree`, and for an empty selection there and in `kcatsFromDLKcat` and `kcatsFromOKP` (#64)
* Stop `kcatsFromHomologs` for a `k` that is not a whole number of 1 or higher
* Stop `kcatsFromDLKcat` when no enzyme has a protein sequence
* Report a source file that covers only some of the reactions as outdated in `updateKcatSources` (was: current)
* Gather such a file again for `brenda` and `ec_tree`, and name the call to run for `dlkcat` and `okp_<method>`
* Keep the kcats of an OKP job only in `data/kcats/okp_<method>.tsv` (was: also in `data/OKP_output_<method>.csv`), and delete the job file and its input when that file is written
* Read that file in `kcatsFromOKP` when no job is waiting; `'resubmit', true` submits a new job (was: the result was fetched again)
* Move the OKP files of the betas to `legacy` in `upgradeGECKOproject` when their kcats are in `data/kcats`

#### Kcat assignment and tuning

* Assign the standard pseudoenzyme in `getStandardKcat` to a reaction whose genes have no enzyme data (was: the reaction stayed unconstrained)
* Keep the kcat and source of a row without an enzyme in `getStandardKcat` with `fillZeroKcat` (was: the standard kcat)
* Stop for a select stage that lists `brenda`, `sabio_rk` or an unknown `database_` tier (was: the stage selected nothing)
* Refuse to combine an OKP method without parameters (CatRange) when `model_adapter.toml` is read
* Stop `collectKcats` when no source file gives a kcat and `standard` is true (was: every kcat was NaN)
* Stop `applyKcatConstraints` for an unknown reaction in `updateRxns` (was: ignored)
* Stop `reviewKcatAssignment` for an unknown name in `include` (was: ignored)
* Stop `sensitivityTuning` for a protein in `protToIgnore` that no reaction uses
* Stop `cmaesKcatTuning` and `tunePriorPenaltyWeight` when no kcat has an effect (was: every kcat became tunable)
* Return an empty mask with a warning from `selectTunableMask` in that case
* Stop `bestParsimonious` when every RMSE is NaN (was: an empty structure)
* Fit sigma to the objective value of the model in `sigmaFitter` (was: the flux of the objective reaction)

#### Proteomics and analysis

* Rank enzymes in `relaxProteomicsGreedy` by the effect of their bound on growth (was: the shadow price of the protein) (#35)
* Stop `relaxProteomicsGreedy` with a warning when no enzyme bound limits growth (was: it relaxed the other enzymes) (#35)
* Apply the default filters of `loadProtData` when `filterData` is `[]` (was: no filtering)
* Stop `loadProtData` when the number of columns differs from `replPerCond`
* Stop `calculateFfactor` for a row of `paxDB.tsv` without a valid number, and count `NA` and empty levels as not measured
* Stop `setProtPoolSize` for negative or NaN values
* Add the action (OE, KD or KO) as a column to the target lists of `ecFSEOF`
* Find essential genes in `ecFSEOF` from the gene rules, also in a light ecModel (was: from the usage reaction)
* Stop `ecFSEOF` before the analysis when the output folder cannot be made
* Stop `ecFVA` before the analysis when a reaction of the model is not in the ecModel

#### Project settings

* Stop for a value of the wrong type in `model_adapter.toml`, such as text for a number
* Stop when `conv_gem` or `org_name` is missing in `model_adapter.toml`

### Installation

* New: every release has GECKO as the MATLAB Add-On `GECKO Toolbox`, separate from the Add-On of GECKO 3
* New: every release has a package with the BRENDA files, which are otherwise downloaded at first use
* Run `checkRaven` in `GECKOInstaller.install`, which downloads missing binaries and tests the solvers
* Leave the path of an Add-On to MATLAB in `GECKOInstaller`
* Store the BRENDA files in the MATLAB preferences folder when the GECKO folder cannot be written
* Explain in the error for RAVEN 2 that RAVEN 3 is a separate installation
* Fix `GECKOInstaller` when a folder above GECKO has `doc`, `.git` or `tutorials` in its name
* Fix the update advice and the order of pre-releases in `GECKOInstaller`

### Projects and adapters

* Leave `c_source` and `bio_rxn` to the user in a new project (was: the identifiers of yeast-GEM) (#63)
* Write `project_format = 4` in the settings of a new project
* Write the upgraded ecModel in `upgradeGECKOproject` before the original is moved to `legacy`
* Accept relative paths in `upgradeGECKOproject`, and list calls of `getKcatAcrossIsozymes`
* Run the functions of a project from its own `code` folder when several adapters are loaded
* Fix `ModelAdapterManager.setDefault()` without input

### Building and editing ecModels

* Reverse a reaction with two negative bounds in `makeEcModel` (was: a blocked reaction and a `_REV` reaction)
* Give the usage reaction of an enzyme with several genes the rule `G1 or G2` (was: the first gene)
* Keep an enzyme in `getSubsetEcModel` while one of its genes remains
* Remove a light isozyme in `getSubsetEcModel` when one of its subunits is removed; the new `getLightIsozymes` lists the genes of each
* Fix `getSubsetEcModel` for reaction ids that contain `_REV` or `_EXP_` before their end
* Stop `addNewRxnsToEC` before the model is changed when a gene has no enzyme, and accept reactions without gene rules
* Fix `getReactionsFromEnzyme` for a light ecModel and for enzymes with several genes
* Fix `saveEcModel` changing names and notes that contain `-00` when it writes SBML
* Fix `applyECcodes` for a light ecModel (was: nothing was copied)

### Enzyme and complex data

* Match isoform and chain identifiers of Complex Portal in `applyComplexData`, and add up subunits with the same accession
* Fix exchanged stoichiometries of complexes that consist of complexes in `getComplexData`
* List the complexes whose download failed in `getComplexData`
* Fix the KEGG gene names, shared entries and lost conflicts in `getECfromDatabase`
* Keep the file of `downloadUniProt` when a query returns no protein
* Keep the genes that KEGG returns in `downloadKEGG`, with a warning for the others (was: an error)

### Kcat sources

* Notice changes of the model in `updateKcatSources`, from a new `# inputs:` line in the source files
* Record the enzymes, sequences and SMILES of an OKP job when it is submitted
* Assign an OKP prediction only to reactions with the enzyme and substrate of the prediction
* Write each sequence and SMILES once in the input of an OKP job
* Keep the earlier OKP kcats until the result of a new job is fetched, and stop waiting for a job after one hour
* Keep the earlier `DLKcat.tsv` when a run of DLKcat fails, and leave out enzymes without a sequence
* Read `DLKcat.tsv` files without a header line
* Match an organism that KEGG does not have to its genus in `fuzzyKcatMatching` (was: any organism)
* Match reactions without a substrate in `fuzzyKcatMatching` at the levels that do not use it (was: kcat 0)
* Fix `fuzzyKcatMatching` for unnamed metabolites, some EC numbers and one organism of the KEGG list
* Read `measurements.tsv.xz`, and files without a release line or with Windows line ends
* Fix `kcatsForReactions` with `'okp'`, and SMILES searches for names with `/`, `?`, `#` or `%`
* Find the DIAMOND executable in `kcatsFromHomologs` when RAVEN stores its binaries outside its own folder
* Speed up `fuzzyKcatMatching`, `kcatsFromHomologs`, `mergeKcats` and `collectKcats`

### Kcat assignment and tuning

* Give the same model when `assignKcats` or `getStandardKcat` runs again (was: the standard enzyme was counted twice)
* Fix the reactions that get a standard kcat in `getStandardKcat` after reactions were added
* Fix `removeStandardKcat` for a light ecModel (was: the enzyme cost stayed)
* Use every row of `custom.tsv`, whatever its source column says (was: some rows were dropped)
* Treat a NaN kcat as not set in `assignKcatValues`
* Accept source names such as `my-src` in `collectKcats`
* Leave an enzyme without molecular weight out of the cost in `applyKcatConstraints`, with a warning
* Fix false and missing reports of `reviewKcatAssignment` for light ecModels, kcats of 0 and EC numbers without BRENDA data
* Tune only the isozyme that sets the enzyme cost in `sensitivityTuning` of a light ecModel (was: all isozymes)
* Accept one identifier as text for `zeroFlux` and `protToIgnore` of `sensitivityTuning`
* Warn in `sensitivityTuning` when an anaerobic condition has no function that makes the model anaerobic
* Fix `isozymeTieMap` for a light ecModel (was: no isozymes were tied)

### Proteomics and enzyme usage

* Name the row and column of an invalid cell in `loadProtData`, and accept `[]` for every option
* Keep the measured value in `fillEnzConcs` when a protein also has a row without a value
* Warn in `fillEnzConcs` when no measured protein is in the model
* Test all enzyme bounds together in `flexibilizeEnzConcs` before it reports that enzymes do not limit growth
* Name the unmeasured enzymes that limit growth in the error of `relaxEnzConcs`
* Accept an unlimited protein pool and keep a higher lower bound of growth in `relaxEnzConcs`
* Return a warning from `relaxProteomicsGreedy` for a model without a solution (was: an error)
* Explain in the errors for a light ecModel that it has no usage reactions
* List small changes of complex subunits in `levelComplexConcs`
* Fix `getEnzymeUsage` for fluxes given as a row
* List slow enzymes at their capacity in `reportEnzymeUsage`
* Return the enzymes without shadow prices from `getEnzymeBottlenecks` when the solver gives none, such as SCIP

### Flux analysis

* Give fluxes of `mapRxnsToConv` and ranges of `ecFVA` the sign of the conventional model for reactions that only run backwards
* Solve only the reactions of the conventional model in `ecFVA`
* Fix `ecFSEOF` for a model without `geneShortNames`

### Tutorials

* Use yeast-GEM 9.1.2 and its anaerobic conditions in `tutorials/full_ecModel`
* Block both directions of the reactions that the anaerobic conditions close (was: only the forward direction)
* Relax the enzyme concentrations with `relaxEnzConcs` (was: `flexibilizeEnzConcs`)
* Assign the DLKcat and OKP predictions to the reactions of the current yeast-GEM
* Draw `ecFVA.pdf` and `lightVSfull.pdf` in their own figures
* Fix a syntax error in `HT29_ftINIT.m` of `tutorials/light_ecModel`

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
