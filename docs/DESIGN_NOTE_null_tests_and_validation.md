# AutoMaxent: design note on null tests, spatial validation and data sources

*Status: agreed design, December 2026; revised 9 December 2026. The pipeline continues to use `dismo::maxent`; the proposed migration to `maxnet` has been withdrawn (section 2.1). Changes are made in the fork icldwr97/AutoMaxent, as optional sections added to the existing, human-checked code rather than as rewrites of it.*

---

## 1. Motivation

Fourcade, Besnard and Secondi (2017) fitted MaxEnt models for 509 European species using either real climatic and topographic predictors or pseudo-predictors derived from twenty classical paintings projected onto Europe. Models built from paintings were routinely classified as good by AUC and TSS, and in approximately 30% of species they scored higher than models built from real predictors. The explanation is that occurrence records are spatially clustered, and any spatially smooth surface can separate clustered presences from background points. Conventional evaluation statistics therefore cannot distinguish a biologically meaningful model from one that merely reproduces spatial structure. The gap between real and pseudo-predictors was widest under spatial block partitioning (a mean AUC advantage of 6.5%, against 4.2% under random partitioning), and the authors recommend that predictors be chosen on ecological grounds and that models be judged on their transferability to distant areas.

AutoMaxent currently evaluates models on a random 30% hold-out (`randomtestpoints`), selects predictors on statistical criteria alone (VIF < 5, |r| < 0.7), and compares candidates against a null model built by scattering presences at random. The last of these addresses a different question from that posed by Fourcade et al.: it destroys the clustering of the points, and real clustered data will almost always outperform it. The pipeline thus has no means of asking how much of a model's apparent performance reflects the species' ecology rather than the spatial structure of its records.

The proposals below aim to make that question answerable for every species, and to pair each analytical step with a simple diagnostic figure.

---

## 2. Agreed changes

### 2.1 The model engine is unchanged

A migration from `dismo::maxent` to `maxnet`, wrapped in ENMeval 2, was proposed and has been withdrawn. A one-species prototype (commit 5271266, not kept as a branch) showed that ENMeval and the existing tuning loop produce identical prediction maps, AUC, Boyce indices and chosen model, so the migration would bring no gain in the models themselves, while replacing code that has been written and checked by hand. The dependency on Java, which was the main practical argument for `maxnet`, is easily met on personal machines. The pipeline therefore retains `dismo::maxent`, and every new component in this note is added as an optional section that leaves the existing behaviour unchanged when switched off. A change of engine would be reconsidered only if a specific case required it, for example a cluster on which Java cannot be installed.

### 2.2 Spatial block cross-validation (implemented)

An optional argument, `block_eval = TRUE`, adds a spatial block evaluation to `Auto_maxent()` (functions in `Functions/Block_evaluation.R`). Presences are divided at their median latitude, and each half at its own median longitude, giving four blocks of equal presence count (the `get.block` scheme of ENMeval; Radosavljevic & Anderson 2014; Roberts et al. 2017); background points are assigned to blocks by the same boundaries. Each candidate model is refitted four times with one block withheld, and its mean AUC, Boyce index and maximum TSS on the withheld blocks are reported as `block.AUC`, `block.Boyce` and `block.TSS.max` alongside the existing random-split scores. Model selection is unchanged, so existing results remain reproducible. A checkerboard partition is not implemented.

For the example species (*Microtus subterraneus*, eight models), mean AUC fell from 0.84 under the random split to 0.63 under blocks, and the mean Boyce index from 0.98 to 0.54. The ranking of models also changed: the model with the lowest random-split AUC had the highest block AUC. The check is in `prototypes/block_eval_check/`.

*Figures:* a map of the blocks, and a scatter plot of each candidate model's score under random partitioning against its score under block partitioning.

### 2.3 Environmental similarity between blocks (prototyped; results in section 3.5)

A low block score has two possible causes that the score alone cannot separate: the held-out block may lie in genuinely novel environmental conditions, so that any model must extrapolate, or the model may have learnt spatial structure that does not transfer. The second indicates mechanical interpolation; the first does not. Because the covariates are correlated, similarity is measured in the space of the first two principal components of the covariates over the study area. Two quantities are reported for each block: the coverage of the held-out block's environment by that of the training blocks, and the overlap of the presences of each block in principal-component space (Schoener's *D*; the niche equivalency framework of Broennimann et al. 2012). If a model captures the species' ecology, presences should occupy the same region of environmental space in every block, and block scores should fall only where the held-out environment is novel. A fall in score without environmental novelty points to interpolation. These quantities require no further model fitting and will be added to the existing `block_eval` section.

---

## 3. The null test (principal new component)

### 3.1 What a fake predictor must preserve

Matching the mean and standard deviation of real predictors achieves little, because MaxEnt rescales every predictor internally. A pseudo-predictor set is a fair comparison only if it matches what a flexible model can exploit:

1. the spatial structure of each layer (its autocorrelation, or equivalently its power spectrum);
2. the correlation structure among layers, which fixes the effective number of independent dimensions;
3. approximately, the marginal distribution of each layer, which affects hinge and threshold features.

Inverting the *values* of a layer is not a null, because a flexible model simply learns the opposite response. Displacing the layer, or the points, in space is a null.

### 3.2 A ladder of nulls

Each null preserves some properties of the data and destroys exactly one link. Running them together decomposes a model's score into its sources.

| Null | Preserved | Destroyed | Question answered |
|---|---|---|---|
| **A. Spectrum-matched surrogates** (IAAFT; Theiler et al. 1992; Schreiber & Schmitz 1996) | Autocorrelation and marginal distribution of each layer; correlations between layers (same random phases applied to all layers) | Any real relationship between environment and species | What score does any environment with this spatial structure earn? |
| **B. Short displacement of the points** (rigid shifts of increasing distance; cf. Harms et al. 2001) | The environment exactly; the clustering of the point pattern | Fine-scale alignment of points with the environment | Over what distance does the model depend on the exact position of the records? If scores and response curves are unchanged when every record is moved by tens of kilometres, the model is reproducing broad spatial structure, and its response curves are not evidence about the species at the scale at which they are usually interpreted. |
| **C. Location only** | Points and background | Environment altogether (predictors are coordinates or spatial eigenvectors) | Does the environment add anything beyond where the records lie? (Bahn & McGill 2007) |
| **D. Recording effort** | The pipeline | Species identity (model fitted to all records of the target group) | Is the model describing the species, or where its group is recorded? |

Null A is the closest analogue of the experiment of Fourcade et al. and is the principal test. Null B was first implemented with displacements of several hundred kilometres. That version tests little: a range-wide set of records moved so far lies in different climatic conditions and will always yield a different model. It did show that the Boyce index under random partitioning barely separates real records from displaced ones (real 0.93–0.95 against a null 95th percentile of 0.96–0.97 for both simulated species), so that this statistic, which the pipeline uses to filter models, is largely earned by clustering alone. Null B is therefore redefined as a curve of score and response curves against displacement distance (for example 5, 10, 25, 50 and 100 km), interpreted against the range of spatial autocorrelation of each covariate. A complementary per-point jitter, scaled to coordinate precision, asks whether conclusions survive the uncertainty in the location of the records.

### 3.3 Quantities reported

- **Dissimilarity of the surrogates:** random surrogates can resemble the real layers by chance, and spatially smooth surfaces make large chance correlations likely. Each surrogate set is therefore checked in two ways: the cell-by-cell correlation of each surrogate layer with its real counterpart, and a Mantel correlation between the distances among the presence records in principal-component space computed from the real layers and from the surrogates. The second is the more relevant: a high value means that the surrogates arrange the records in environmental space much as the real environment does, and so are too close to the real layers to serve as a null. Surrogate sets above a threshold fixed in advance (Mantel *r* > 0.3) are flagged, and results are reported with and without them.
- **Real signal:** the real model's score minus the upper (e.g. 95th) percentile of the surrogate scores (null A), reported for AUC, TSS and the Boyce index, with an empirical p-value.
- **Autocorrelation inflation:** the surrogate scores under random partitioning minus those under block partitioning. Surrogates should collapse under block partitioning; the size of the collapse measures how much of a random-partition score reflects autocorrelation alone. This reproduces the central result of Fourcade et al. for each species individually.
- **Variable-level importance:** each predictor replaced in turn by its own surrogate while the others remain real. A predictor justifies its inclusion only if it outperforms a matched random layer.
- **Selection on the margin over the null:** candidate settings (feature classes, regularisation multiplier) are ranked by the gap between real and surrogate scores rather than by the raw score. Complex settings also score well on surrogates, so this criterion penalises fitting spatial structure rather than biology. To our knowledge this criterion has not been used in SDM tuning and should be tested by simulation before adoption.

*Figures:* a histogram of null scores with the real score marked, for each null; real against surrogate scores under random and block partitioning; per-variable real-minus-surrogate contributions.

### 3.4 Practical considerations

- Surrogates are generated on the full rectangular grid and then masked, so that coastlines and missing cells do not distort the spectrum. Non-stationary layers (e.g. elevation in mountainous regions) are imperfectly matched by Fourier surrogates; null B is the complementary check, since it leaves the environment untouched.
- Displacement and rotation should be carried out in a projected coordinate system, with rejection of placements that fall outside the study area.
- The number of surrogates (perhaps 99) multiplied by the number of candidate settings makes this the most expensive step. It is embarrassingly parallel and is the main reason for the restructuring in section 7.
- The behaviour of all nulls should first be checked on simulated species with a known niche, so that the expected outcome is established before real data are used.

### 3.5 Results on simulated species

The nulls were tested on five virtual species, each with a Gaussian response to annual mean temperature (bio1, width 1.5 °C) and precipitation seasonality (bio15, width 6 %), with optima drawn near the European medians so that the niche is independent of recording effort. Each species was recorded 300 times evenly and 300 times with tenfold effort in western Europe, giving ten runs. The pipeline retained both true variables in every run. Its prediction matched the true suitability closely under even recording (Spearman 0.96–0.98) and less closely under biased recording (0.82–0.92). Scripts and outputs are in `prototypes/null_ladder/` (`05_replicates.R`, `06_short_shift.R`).

**Spectrum-matched surrogates (null A).** Each run was tested against 49 surrogate sets. Sets with a Mantel correlation above 0.3 were excluded, leaving 34–40. The AUC under random and block partitioning, and the Boyce index under block partitioning, exceeded the surrogates (*p* ≤ 0.05) in all ten runs. The Boyce index under random partitioning did so in one run only, and then by a margin of 0.001: surrogate layers score 0.95–0.98 on this statistic, more than the real layers. The statistic on which the pipeline filters models therefore cannot distinguish real covariates from random ones. The margin over the surrogates was slightly larger under even recording (by 0.03 on average, in three or four of five species), which is too small to rely on. The biased models matched the truth less well, and no margin detected this loss.

**Environmental similarity between blocks.** The four latitude–longitude blocks share little climate (Schoener's *D* between background densities 0.13–0.45), so block cross-validation over Europe is here largely a test of extrapolation. The occupancy-corrected overlap of presences between blocks (niche *D*, within shared climate) was higher with real than with surrogate layers in all ten runs, but significantly so in only three, all evenly recorded. It points in the expected direction but is too weak to serve as a test for a single species.

**Short displacements (null B).** Each set of records was moved 5, 10, 25, 50 and 100 km, either rigidly in one direction or with each record jittered in its own direction (ten sets per distance), and refitted with the selected settings. Both true covariates retain half their spatial correlation out to 305–375 km, so every displacement is small relative to the scale of the climate gradients. Four results follow.

1. The Boyce index under random partitioning is unaffected by displacement (0.93 to 0.90 under even recording, 0.95 to 0.93 under biased recording, at 100 km). It does not depend on where the records lie.
2. The AUC under block partitioning declines steadily from 5–10 km onwards: from 0.81 to 0.75 at 25 km and 0.64–0.66 at 100 km under even recording, and from 0.83 to 0.80 and 0.68–0.72 under biased recording. Rigid shifts and jitter have almost identical effects, so the loss reflects the misalignment of records and environment, not the disruption of clustering.
3. Under even recording the fitted niche is more robust than the scores: the match to the true suitability is unchanged to 25 km (0.95) and remains 0.86–0.90 at 100 km. Under biased recording it falls steadily (0.90, 0.85 at 25 km, 0.80 at 50 km, 0.67–0.69 at 100 km). The cause of this difference has not been established.
4. The fitted optima drift with displacement. Under even recording the error in the bio1 optimum doubles from 0.46 °C to 0.9–1.1 °C at 25 km, about two-thirds of the niche width, and the error in the bio15 optimum rises from 2.1 % to 3.2–3.5 %.

These virtual species were defined on 2.5-arc-minute cells (about 3 × 4.6 km in Europe), so fine-scale climatic variation carries real signal by construction, and the curves are a benchmark of how a model that does use that signal responds. For a real species the same curve is computed and compared with this benchmark: scores and response curves that remain flat over tens of kilometres indicate a model that is reading broad gradients, whose response curves should not be interpreted at a finer scale. The jitter curve, read at the coordinate precision of the records, indicates how far the fitted optima can be trusted given location error; for records with a precision of 10–25 km, a shift in the optimum of a third to two-thirds of the niche width is to be expected even under even recording.

*Figures:* margins over surrogates for each species, paired by recording scheme (`fig12`); niche *D*, real against surrogate (`fig13`); scores against displacement distance (`fig14`); match to truth and error in the fitted optima against distance (`fig15`); response curves of one species as its records move (`fig16`); a map of real and displaced records (`fig17`).

---

## 4. Data sources and record quality

### 4.1 A bounding-box downloader

A single GBIF download (`rgbif::occ_download`, which returns a citable DOI) at the level of the target group (e.g. order Rodentia) within a bounding box would supply three things at once: the records of the target species; the target-group background (section 4.2); and the number of species recorded per sampling event (section 4.3).

### 4.2 Related species as pseudo-absences

Using records of related species as background or pseudo-absences is target-group background sampling (Phillips et al. 2009). It corrects for sampling bias by conditioning on places where someone was recording animals of this kind. It does not introduce effects of one species on another, which would require the other species' occurrence as a predictor or a joint model. Survey sites at which the target was not reported are informative for systematic trapping, but non-detection is not absence; treating these sites as background rather than as true absences is the safer default.

### 4.3 Filtering to multi-species events

Records from events in which several species were recorded are more likely to derive from systematic surveys, and list length is an established proxy for effort (Szabo et al. 2010; Isaac et al. 2014). A hard filter would, however, preferentially remove records of rare species and museum specimens, which are often single-species records but of high quality. The proposal is to treat list length as a quality tier and to report results with and without the filter.

---

## 5. The trade-off between knowledge and fit

### 5.1 Rationale

Selecting models by AUC or the Boyce index, in the absence of strong independent validation data, does not identify the biologically correct model. It identifies the model that best fits the combination of biological signal and sampling bias in the records, and section 3 shows that these scores cannot separate the two. The fit-based choice is therefore not a neutral default. It is a decision to trust the biases of the data over what is already known about the species. Knowledge-guided machine learning treats domain knowledge as an input to model building, alongside the data, rather than as a check applied afterwards. This section brings that principle into AutoMaxent in a form compatible with semi-automation.

For terrestrial vertebrates, the IUCN habitat classifications, translated to land cover through the global habitat map of Jung et al. (2020) and the crosswalk of Lumbierres et al. (2022), are among the most independent sources of information available. They rest on expert assessment and a land-cover product derived from remote sensing, and their biases differ in kind from those of opportunistic occurrence records. Agreement between a model and these data is therefore informative precisely because the two are unlikely to share the same errors. Users may supply their own habitat table for taxa outside the IUCN assessments.

### 5.2 What is computed

The test runs without user intervention and is reported for every species.

- **Two scores for every candidate model.** *Fit* is the Boyce index under block partitioning (section 2.2). *Knowledge concordance* is the rank correlation, across cells of the accessible area, between predicted suitability and the fraction of each cell covered by habitat classed as suitable. Measuring the fraction at the model's own grain avoids expecting a coarse climatic model to resolve fine-grained land cover.
- **The trade-off front.** The set of candidates that cannot be improved on one score without loss on the other.
- **An automatic choice on the front.** The knee point: the candidate furthest from the straight line joining the best-fit and best-concordance ends of the front. This is a standard rule in multi-objective optimisation and requires no user-set weight or threshold.
- **A divergence diagnostic.** The loss of fit and gain in concordance between the best-fit model and the knee model, and the correlation between their prediction maps. A small loss of fit for a large gain in concordance suggests that the best-fit model was fitting sampling bias. A gain in concordance obtainable only by a collapse in fit suggests that the habitat information, or the choice of predictors, is wrong for that species.
- **A null for concordance.** The concordance scores of the surrogate models of section 3, so that agreement with habitat is shown not to arise trivially (for example, from any model that favours lowland areas coinciding with a common habitat class).

*Figure:* fit against concordance for all candidates, with the front, the best-fit model, the knee model and the surrogate cloud marked.

### 5.3 Reporting first, selection after testing

By default the test is reported but does not alter model selection. An argument such as `select_by = c("fit", "knee")` allows the knee model to be selected once the approach has been shown to be useful. The evidence for that comes from two tests:

1. **Simulated species** with a known niche and deliberately imposed sampling bias (for example, records concentrated near roads and towns), with habitat information derived from the true niche at differing levels of error. The question is whether the knee model recovers the true niche more closely than the best-fit model, and how much error in the habitat information can be tolerated before it does not.
2. **Real species evaluated on PREDICTS sites** (section 6), which are independent of both GBIF and the habitat layers.

### 5.4 Constraints

- Knowledge used to select a model cannot then serve as evidence that the model is correct. Validation must come from block partitioning, the null tests and PREDICTS.
- Concordance is an independent criterion only if land cover is not itself among the predictors.
- Selection is the weakest point at which to introduce knowledge. Stronger options, which act during fitting, include an area-of-habitat mask or offset, constraints on the shape of response curves, and priors on coefficients. These are candidates for later development.

---

## 6. Independent validation with PREDICTS

All checks above compare presences with background points. The PREDICTS database (Hudson et al. 2014, 2017) contains site-level records from published surveys, including zero abundances for taxa that a study sampled but did not find. Within a study, these provide genuine presence/absence data and allow a test that background-based evaluation cannot.

- **Hold-out:** the most reliable PREDICTS sites, defined by coordinate precision (maximum linear extent) and sampling effort, form an independent test set.
- **Overlap with GBIF:** some PREDICTS source studies have also been published to GBIF. Records must be matched on species, coordinates and date, and any matches removed from training before PREDICTS is used for testing. The extent of overlap is itself worth reporting.
- **Absences are study-specific:** a zero is meaningful only for taxa within the sampling scope of that study.
- **Biases:** PREDICTS sites were chosen to contrast land uses, are concentrated in Europe and date mainly from the 2000s. The test therefore assesses the ranking of sites along land-use gradients rather than performance across the whole range.

PREDICTS also provides a stronger criterion for the null test: whether the real model outperforms its nulls on independent survey sites, as well as under block partitioning.

---

## 7. Restructuring for clusters and parallel use

- One species per function call, returning a compact object, with a separate driver script that accepts a cluster array index (e.g. SLURM).
- Parallelism over species, surrogates and candidate settings, using `future`/`furrr` across R processes, each running its own MaxEnt fit.
- Removal of in-function package installation; dependencies declared once.

### Issues identified in the current code (fixed)

Each was corrected in a separate commit, marked `# FIX` in the code.

- `auto_MaxEnt.R`, section 6.1.2: `mod.dat[-c(obs_index_null==1),]` converted a logical vector to 0 and −1 and therefore removed only the first row, so the null model's background contained its own presences.
- `raw_preds` was defined only when the background predictions did not sum exactly to 1, so AICc could be computed from a stale or undefined object.
- Model folders were built with `paste(..., sep = "\\")`, which produces invalid paths on macOS and Linux, including most clusters.
- `backgroundPOINTS()` called `install.packages()` on every run, which stops a script run without a CRAN mirror.
- Background points were drawn before the seed `seed.r` was set, so identical calls gave different models. The seed now also governs background sampling.

A comparison of the code before and after the first four fixes, on the same data and seed, gave identical AICc for every fitted model and a changed AICc for the null model only, as expected (`prototypes/bugfix_check/`). Model evaluation on a random hold-out alone is addressed by section 2.2.

---

## 8. Proposed order of work

1. ~~Update the local repository to the latest version.~~ Done: the fork was taken from the latest upstream version.
2. ~~Fix the issues listed in section 7.~~ Done.
3. ~~Add spatial block evaluation (section 2.2).~~ Done, as an optional section.
4. Build the null ladder (section 3) and test it on simulated species with known niches: (a) simulated species, done; (b) displacement null, first version done and redefined as short displacements; (c) spectrum-matched surrogates with dissimilarity checks, done; (d) environmental similarity between blocks (section 2.3), done; (e) the short-displacement curve, done (results for (c)–(e) on five replicate species in section 3.5); (f) nulls C and D.
5. Write the GBIF downloader and target-group background (section 4).
6. Add the knowledge-versus-fit test (section 5), reported only, and PREDICTS validation (section 6); test on simulated species whether knee selection should become an option.
7. Restructure for cluster use (section 7).

## 9. Open questions

- Should selection on the margin over the null (section 3.3) replace AICc, or be reported alongside it?
- How many surrogates are needed for a stable percentile at acceptable cost?
- Is the target-group level for background (genus, family, order) a fixed choice or a user option?
- What precision threshold defines a "reliable" PREDICTS site?
- Is the knee point the best automatic rule on the knowledge–fit front, and how much error in the habitat information can it tolerate?

---

## References

- Bahn, V. & McGill, B. J. (2007) Can niche-based distribution models outperform spatial interpolation? *Global Ecology and Biogeography*, 16, 733–742.
- Broennimann, O. et al. (2012) Measuring ecological niche overlap from occurrence and spatial environmental data. *Global Ecology and Biogeography*, 21, 481–497.
- Fourcade, Y., Besnard, A. G. & Secondi, J. (2018; online 2017) Paintings predict the distribution of species, or the challenge of selecting environmental predictors and evaluation statistics. *Global Ecology and Biogeography*, 27, 245–256.
- Harms, K. E., Condit, R., Hubbell, S. P. & Foster, R. B. (2001) Habitat associations of trees and shrubs in a 50-ha neotropical forest plot. *Journal of Ecology*, 89, 947–959.
- Hudson, L. N. et al. (2014) The PREDICTS database. *Ecology and Evolution*, 4, 4701–4735.
- Hudson, L. N. et al. (2017) The database of the PREDICTS project. *Ecology and Evolution*, 7, 145–188.
- Isaac, N. J. B. et al. (2014) Statistics for citizen science: extracting signals of change from noisy ecological data. *Methods in Ecology and Evolution*, 5, 1052–1060.
- Jung, M. et al. (2020) A global map of terrestrial habitat types. *Scientific Data*, 7, 256.
- Lumbierres, M. et al. (2022) Translating habitat class to land cover to map area of habitat of terrestrial vertebrates. *Conservation Biology*, 36, e13851.
- Phillips, S. J. et al. (2009) Sample selection bias and presence-only distribution models. *Ecological Applications*, 19, 181–197.
- Radosavljevic, A. & Anderson, R. P. (2014) Making better Maxent models of species distributions. *Journal of Biogeography*, 41, 629–643.
- Roberts, D. R. et al. (2017) Cross-validation strategies for data with temporal, spatial, hierarchical, or phylogenetic structure. *Ecography*, 40, 913–929.
- Schreiber, T. & Schmitz, A. (1996) Improved surrogate data for nonlinearity tests. *Physical Review Letters*, 77, 635–638.
- Szabo, J. K. et al. (2010) Regional avian species declines estimated from volunteer-collected long-term data using List Length Analysis. *Ecological Applications*, 20, 2157–2169.
- Theiler, J. et al. (1992) Testing for nonlinearity in time series: the method of surrogate data. *Physica D*, 58, 77–94.

*Citation details should be checked against the sources before this note is circulated.*
