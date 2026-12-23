# OSMSS 4.0 updates

OSMSS 4.0 builds on version 3.1 using the peer review of the OSMSS manuscript. The reviewers' questions
led to new tools for checking your data and your analysis, a single statistical approach across the limma-based
workflows, and many smaller improvements. Every analysis was benchmarked again with 4.0 against the same reference
workflows used for 3.1.

## What we recommend

- **Upload your data again and save new experiments and exports with 4.0.** Some default analyses changed (see
  "Changed analysis defaults" below), so a result made with 3.x can differ from what 4.0 gives for the same data.
  Saved experiments from 3.x still open; OSMSS then shows a notice reminding you which version made them.
- **Update with the installer for your system.** 4.0 needs R 4.4 or newer with Bioconductor 3.20 or newer
  (limma 3.62 or newer). The installers take care of this.

## New tools

- **Quality Control page** (Explore Data > Quality Control; also for phospho data). Before you test anything, see
  intensity distributions before and after normalization, each sample compared with the typical sample, missing
  values per sample and by intensity, sample-to-sample correlation and the variability within each condition. For DIA,
  TMT and phospho data, a condition that is clearly noisier than the others is pointed out. The upload wizards also have a short
  "Look at the data" view.
- **Script tab.** Every analysis of your data (differential expression, quality control, PCA, heatmaps, trends, GSEA,
  phospho, N=1, Kinase-Site Analysis, cross-experiment comparisons, protein coverage, SAINTexpress input) now has a
  Script tab: the complete R code that reruns the analysis from your files to the result, with your choices and the
  OSMSS functions it uses. Copy it or download it as an .R file to check the analysis or rerun it outside OSMSS.
  Plots are not included.
- **Covariates.** Add known properties of your samples (for example sex, age or disease stage) in the upload wizard's
  Pairing & Covariates step. They are included in the statistical model, so the comparison between conditions is
  adjusted for them. OSMSS checks them first (missing values, confounding with the conditions) and the methods text
  names them.
- **Advanced settings** (optional, in the upload wizards). Choose another normalization (none, median, quantile,
  cyclic loess), imputation (k-nearest neighbours, or left-censored as in Perseus), missing-value cutoff, or sample
  weights per condition. The defaults are the benchmarked settings; any change is written into the methods text.
- **Normalization read from your files.** Spectronaut's settings file can be uploaded with the report, so OSMSS reads
  whether the data were normalized and which q-value cutoffs were used, instead of asking. DIA-NN's log and
  FragPipe's workflow file were already read.
- **GSEA straight from your results.** "Run GSEA on these results" in Differential Expression sends the ranked list
  to the GSEA page; no files to save and load.
- **Clearer plots.** PCA shows sample names only when you tick the box (hover always shows them), and can colour
  samples by batch or by covariate. Heatmaps group samples by condition, with a line and the condition name above each
  group.
- **Methods text that cites OSMSS.** Every methods text now starts with the OSMSS version and the link to this page,
  and states every choice that differs from the defaults.
- **Version in saved experiments.** Saved experiments record the OSMSS version that made them.

## Changed analysis defaults (what to expect)

- **One standard limma model for DIA, TMT and phosphoproteomics.** Each comparison now comes from one limma model
  fitted to all conditions of the experiment, as recommended by the limma authors. This replaces three different
  rules in 3.1 (DIA: a rule that chose between all conditions and only the two compared ones; TMT: sample weights;
  phospho: the two compared conditions only). With more than two conditions you may see small differences, mostly
  for proteins with small fold changes. Sample weights remain available as an advanced setting for a condition that is
  clearly noisier.
- **No k-nearest-neighbour imputation by default.** limma now uses the values that were measured. Proteins measured
  in one condition but not the other are still reported in the presence/absence table. k-NN remains an advanced
  setting.
- **Proteome Discoverer: High-confidence proteins only.** Proteins with Medium or Low protein FDR confidence are left
  out; the numbers are shown at upload and written into the methods text.
- **Presence/absence results are marked "for hypothesis generation".** These proteins are chosen by their missing
  values and then tested on them, so confirm them with an independent measurement.
- **Normalization check.** The check that tells whether your data were already normalized now also looks for
  intensity-dependent differences. Its thresholds were calibrated on DIA protein data and checked on other data, so
  treat its verdict as a hint: the setting read from your files (or your own answer) decides. The QC page gives the
  verdict for DIA protein data and the number alone for other data.

## What has not changed

- The label-free DDA analysis (proDA), pulldown analyses (SAINTexpress and the background test), N=1 analyses and
  the kinase analyses work as before.
- Normalization defaults, the upload routes and the layout of the app are the same; files that worked in 3.1 still
  work.
- In the benchmarks, OSMSS 4.0 performs comparably to the reference workflows, as 3.1 did.

## Fixes and workflow improvements

- **Long steps no longer hang.** Summarizing and testing run with a progress bar and always end with a result or a
  clear message. (They no longer depend on extra background R sessions, which failed on some computers.)
- **More files recognised.** More program versions and export layouts are read (for example Spectronaut reports
  with fewer columns or saved with commas or semicolons, newer DIA-NN matrices). Files OSMSS cannot use are refused
  with the export steps they need, never misread.
- **Batch correction in PCA and heatmaps** keeps the condition differences when batches and conditions overlap.
- **Same result on every run** for Trend Clusters (label-free) and N=1 Trends (fixed random seed).
- **Faster TMT summarizing** (Proteome Discoverer files are read once).

## Bug fixes

- DIA: a batch you assigned was left out of the statistical model, although the methods text said it was used. If you
  analysed DIA data with batches in 3.x, please rerun them.
- TMT phospho with several plexes: clearing one plex's entry no longer shifts the later plexes.
- The pulldown background test no longer ends the session in one case, and a failed test no longer shows old counts.
- MaxQuant: a refused second evidence.txt no longer replaces the accepted one.
- A missing R package now gives a message instead of closing the session; exports work without a zip program; TMT
  .tsv files upload; the Mac installer handles more set-ups.
- Smaller corrections to methods texts, labels and heatmap data when switching between data types.

Questions or problems: please open an issue on GitHub.
