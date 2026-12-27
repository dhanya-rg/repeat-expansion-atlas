# From CAG in *HTT* to GGGGCC in *C9orf72*: Integrating Curated Clinical Thresholds with Computational Secondary-Structure Propensity

## Abstract

Repeat expansion disorders—spanning trinucleotide repeat (TNR) loci such as *HTT* (CAG) and hexanucleotide repeat expansion (HRE) loci such as *C9orf72* (GGGGCC)—are major causes of neurodegeneration yet remain substantially underdiagnosed in clinical pipelines. This study integrates a direct audit of curated clinical thresholds from the STRchive database (73 tandem repeat disease loci) with an original *in silico* comparison of sequence-level instability signatures across five neurodegenerative repeat-expansion genes (*HTT*, *DMPK*, *FMR1*, *FXN*, and *C9orf72*), grounded in six open-access primary sources. Using a Python pipeline (`score_g4.py`, `plot_results.py`), pure canonical repeat tracts spanning 10 to 250 units were evaluated for GC content and G-quadruplex (G4) propensity via a 25 bp G4Hunter-style sliding window. GC content ranked *C9orf72* (GGGGCC, 100%) = *FMR1* (CGG, 100%) > *HTT* (CAG, 66.7%) = *DMPK* (CTG, 66.7%) > *FXN* (GAA, 33.3%), and maximum windowed G4 propensity followed the same motif hierarchy (*C9orf72* = 2.08 > *FMR1* = 1.04 > *FXN* = 0.36 > *HTT* = *DMPK* = 0.04). This heuristic ranking aligns with published secondary-structure folding predictions showing markedly greater hairpin stability for 60 bp of (GGGGCC)₁₀ (ΔG = −40.80 kcal/mol) than (CAG)₂₀ (ΔG = −19.60 kcal/mol). Together with cross-locus mechanistic comparisons (*HTT* exon-1 R6/2 mouse model vs. *C9orf72* nuclear RNA foci and RAN translation), population-level intermediate cutoff debates (*C9orf72* 24–30 repeats; OR = 4.20), and emerging DNA-methylation classifiers (98.6% accuracy), these findings support combining size thresholds, structural motif modeling, and epigenetic biomarkers to narrow the diagnostic gap in repeat expansion diseases.

## 1. Introduction

Microsatellite expansion disorders fall into two broad genetic classes that are often discussed together but differ in scale and mechanism. **Trinucleotide repeat (TNR) disorders**—exemplified by the CAG repeat in *HTT* that causes Huntington's disease (HD)—involve short (3 bp) motifs expanding from single digits to, at most, a few hundred units. **Hexanucleotide repeat expansions (HREs)**—exemplified by the GGGGCC repeat in *C9orf72*—involve a longer 6 bp motif whose pathogenic alleles can reach into the thousands of repeat units. Although these loci occupy distinct genomic contexts—**coding exon 1** in *HTT* (translating into a polyglutamine tract) versus the **noncoding promoter/intron 1 boundary** in *C9orf72*—both produce disease through toxic gain-of-function pathways (protein- and/or RNA-mediated toxicity) rather than simple loss of a coding sequence.

*HTT* (CAG)ₙ and *C9orf72* (GGGGCC)ₙ anchor this comparative analysis as the two best-characterized repeat loci in neurodegeneration—one driving the classic polyglutamine disease paradigm (Huntington's disease), the other the most common known genetic cause of amyotrophic lateral sclerosis (ALS) and frontotemporal dementia (FTD). Despite decades of characterization, repeat expansion disorders remain substantially underdiagnosed. STRchive's locus-level survey of 73 tandem repeat (TR) disease loci found that 82% (60/73) of these conditions can present in childhood, and a third (25/73) can present within the first year of life—directly contradicting the long-standing assumption that TR diseases are a predominantly adult-onset phenomenon (Hiatt et al., 2025). Population-scale genotyping further shows that pathogenic-range genotypes can be found in sequencing cohorts of presumably unaffected individuals at frequencies that are broadly consistent with—or in some loci exceed—clinically ascertained disease prevalence, suggesting a pool of undiagnosed or under-penetrant carriers (Hiatt et al., 2025). Repeat loci are also routinely excluded from standard short-read variant-calling pipelines, compounding the diagnostic gap. This study pairs a computational sequence-stability analysis across five disease loci (*HTT*, *DMPK*, *FMR1*, *FXN*, *C9orf72*) and a direct audit of curated clinical thresholds (`STRchive-loci.json`) with a six-source primary synthesis, connecting established clinical cutoffs to the biophysical properties of the underlying repeat motifs.

## 2. Methods

### 2.1 Primary-Source Selection

Six open-access, non-paywalled primary sources were selected and verified with DOIs, model systems, and section mappings:

| Study | Model System | DOI |
|---|---|---|
| Hiatt et al. (2025) | Curated database (73 loci; ~18.5k gnomAD v3.1.3 individuals) | 10.1186/s13073-025-01454-4 |
| DeJesus-Hernandez et al. (2011) | Human genetics / postmortem (family VSM-20) | 10.1016/j.neuron.2011.09.011 |
| Ash et al. (2013) | Human postmortem / RNA secondary-structure prediction | 10.1016/j.neuron.2013.02.004 |
| Mangiarini et al. (1996) | R6/2 transgenic mouse | 10.1016/S0092-8674(00)81369-0 |
| Iacoangeli et al. (2019) | Project MinE / ADNI whole-genome-sequencing meta-analysis | 10.1186/s40478-019-0724-4 |
| Ramesh et al. (2026) | FTD / bipolar-disorder EPICv2 methylation array + LASSO machine learning | 10.1016/j.xhgg.2025.100522 |

No paywalled citations were used; all six sources are Open Access or deposited open-archive copies.

### 2.2 Computational Pipeline

Synthetic repeat sequences were generated and scored in `03_scripts/score_g4.py` for five disease loci and their canonical motifs—*HTT* (CAG), *DMPK* (CTG), *FMR1* (CGG), *FXN* (GAA), and *C9orf72* (GGGGCC)—across nine repeat counts (10, 20, 30, 40, 60, 100, 150, 200, and 250 units), spanning the benign-to-pathogenic size range for most of these loci. For each sequence:

- **GC content** was computed as the percentage of G/C bases in the full synthetic sequence.
- **G-quadruplex (G4) propensity** was estimated with a G4Hunter-style sliding-window score: each base is assigned a signed value from its G- or C-homopolymer run length (capped at ±4), a 25 bp window is slid across the sequence, and the reported `Max_G4_Score` is the maximum absolute windowed mean across the sequence.

Results were written to `02_data/processed/repeat_stability_scores.csv` (45 rows: 5 loci × 9 repeat counts) and visualized at 300 DPI in `03_scripts/plot_results.py`, producing Figure 1 (`04_figures/Figure2_G4_propensity.png`) and Figure 2 (`04_figures/Figure3_GC_content.png`).

## 3. Results & Comparative Atlas

### 3.1 Table 1 — Locus Thresholds

Benign, intermediate, and pathogenic repeat-count ranges for the five loci modeled in this atlas were taken from STRchive's diagnostic blueprint and cross-checked directly against `02_data/raw/STRchive-loci.json` (Hiatt et al., 2025):

| Locus | Motif | Benign | Intermediate | Pathogenic |
|---|---|---|---|---|
| *HTT* | CAG | 6–26 | 27–35 | 36–250 |
| *DMPK* | CAG/CTG\* | 5–34 | 35–49 | 50–4,000 |
| *FMR1* | CGG | 5–44 | 45–200 | 201–2,000 |
| *FXN* | GAA | 5–33 | 34–55 | 56–1,700 |
| *C9orf72* | GGGGCC | 2–23 | 24–30 | 31–4,088 |

*\*Note: `score_g4.py` models the canonical `CTG` strand for DMPK.*

The *C9orf72* intermediate band (24–30 repeats) is independently corroborated by a dedicated meta-analysis of 5,071 ALS cases and 3,747 controls, which found 24–30-repeat carriers at significantly elevated ALS risk (random-effects OR = 4.20, 95% CI 1.23–14.35, *p* = 0.02) and recommended lowering the pathogenic cutoff to ≥24 repeats (Iacoangeli et al., 2019)—matching STRchive's `intermediate_min = 24` exactly. Notably, this association was far stronger in northern-European cohorts (OR = 15.83) than in southern-European cohorts (not significant, underpowered), underscoring that even well-established cutoffs can carry ancestry-dependent uncertainty.

### 3.2 Figures 1 & 2 — Computed Instability Signatures vs. Predicted Thermodynamics

Across the five modeled loci, GC content was constant within each locus regardless of repeat count (it is a property of the motif, not the copy number) and ranked: *C9orf72* (GGGGCC, 100%) = *FMR1* (CGG, 100%) > *HTT* (CAG, 66.7%) = *DMPK* (CTG, 66.7%) > *FXN* (GAA, 33.3%) (Figure 2; `repeat_stability_scores.csv`). The windowed G4Hunter score showed the same ordering in magnitude: *C9orf72* (max 2.08) > *FMR1* (1.04) > *FXN* (0.36) > *HTT* = *DMPK* (0.04) (Figure 1). Because the 25 bp window becomes fully saturated by a single homogeneous motif well before 10 repeat copies, the score plateaus at a locus-specific ceiling and does not itself increase further with repeat count in this model—a known limitation of a max-window statistic rather than a biological claim that longer repeats are not more unstable (see §5).

![Predicted G-Quadruplex Propensity Across Repeat Lengths](04_figures/Figure2_G4_propensity.png)
*Figure 1. Maximum G4Hunter-style sliding-window score (window = 25 bp) across synthetic canonical repeat tracts of 10–250 units for HTT (CAG), DMPK (CTG), FMR1 (CGG), FXN (GAA), and C9orf72 (GGGGCC).*

![GC Content Across Repeat Expansion Motifs](04_figures/Figure3_GC_content.png)
*Figure 2. Mean GC content (%) by locus and canonical repeat motif, derived from `02_data/processed/repeat_stability_scores.csv`.*

This computed ranking is directly consistent with the only locus for which secondary-structure thermodynamics have been computationally predicted in the curated set: Ash et al. (2013) modeled the minimum-free-energy secondary structure of a 60 bp (10-repeat) GGGGCC sequence against a length-matched CAG repeat and found the GGGGCC hairpin markedly more stable (ΔG = −40.80 kcal/mol) than the CAG hairpin (ΔG = −19.60 kcal/mol). The two independent methods—a sequence-only heuristic script here, and folding-based ΔG prediction in the literature—agree that the *C9orf72* hexanucleotide motif has substantially higher secondary-structure-forming propensity than the CAG motif that drives *HTT*/*DMPK* disease, consistent with GGGGCC's documented susceptibility to RAN translation (§3.3) and the far larger pathogenic repeat ceiling tolerated at this locus (up to ~4,088 repeats, Table 1) versus CAG loci (≤250–4,000, and typically much smaller in practice).

### 3.3 Mechanisms & Modeling: *HTT* Exon-1 Mouse vs. *C9orf72* RNA Foci and RAN Translation

The two anchor loci of this atlas produce disease through mechanistically distinct, locus-specific routes, captured by contrasting an *HTT* mouse model against direct human-tissue evidence at *C9orf72*:

- ***HTT* exon 1 (R6/2 mouse).** A transgenic mouse line carrying only the 1.9 kb human *HD* exon-1 fragment with 144 repeat units (range 140–147), driven by the endogenous human promoter, is *sufficient on its own* to produce a progressive HD-like phenotype—tremor, choreiform and stereotypic movements, a characteristic feet-clasping posture, and seizures, with onset at 9–11 weeks and death at 10–13 weeks (Mangiarini et al., 1996). Despite this severe and rapidly progressive behavioral phenotype, and despite ubiquitous transgene expression, the brains showed no detectable overt neuronal loss or gliosis by the humane endpoint (though they were uniformly ~19% smaller). This dissociates the toxic effect of an expanded polyglutamine-encoding fragment from the frank neurodegeneration seen in human HD striatum/cortex, at least within the model's short lifespan, and demonstrates that the exon-1 fragment alone—not the full-length huntingtin protein—is pathogenic.

- ***C9orf72* (RNA foci and RAN translation).** In human carrier tissue, the GGGGCC expansion acts through at least two convergent, non-exclusive routes. First, the expanded repeat is transcribed and accumulates as nuclear RNA foci, detected in 25% of frontal-cortex and spinal-cord neurons from carriers versus only 1% of cells in noncarriers, alongside a ~50% reduction in one of the gene's three transcript variants (a loss-of-function signature) (DeJesus-Hernandez et al., 2011). Second, because the expanded sense RNA forms an unusually stable hairpin (§3.2), it is translated in the absence of an initiating ATG codon (RAN translation) across all three reading frames, producing poly-(glycine-proline) dipeptide-repeat proteins (C9RANT) that aggregate into CNS inclusions specific to c9FTD/ALS—not detected in sporadic FTLD-TDP lacking the expansion, nor in Huntington disease, SCA2/3, or Kennedy disease tissue (Ash et al., 2013).

Together these two loci illustrate a general principle of this disease class: the same broad category ("repeat expansion disorder") can produce disease through a protein-fragment-toxicity mechanism with minimal measurable cell death in a short-lived model system (*HTT* exon 1), or through a combined RNA-toxic-gain-of-function and loss-of-function mechanism entirely distinct from classical polyglutamine toxicity (*C9orf72*), despite both loci sharing the broader "repeat instability" label.

## 4. Discussion & Future Directions

**Clinical cutoff debates.** The *C9orf72* 24–30-repeat intermediate zone remains the clearest illustration that repeat-expansion pathogenicity thresholds are not fixed biological constants but statistically derived, evolving estimates. Iacoangeli et al.'s (2019) random-effects meta-analysis (OR = 4.20, *p* = 0.02) only achieved significance after pooling 5,071 cases and 3,747 controls across five populations, and even then the effect was population-dependent (OR = 15.83 in northern-European cohorts vs. non-significant in southern-European cohorts). STRchive's own curated threshold (`intermediate_min = 24`) already reflects this body of evidence, but the fact that a disease-defining cutoff needed a dedicated meta-analysis of thousands of genomes to resolve—for one of the best-studied loci in the field—illustrates how much harder equivalent resolution will be for the dozens of more rarely studied TR loci in STRchive's 73-locus catalog.

**Diagnostic friction.** STRchive's population-scale analysis found that 82% of its 73 cataloged TR diseases can present in children, challenging the field's adult-onset-biased diagnostic default, and that pathogenic-genotype frequencies inferred from large sequencing cohorts (e.g., gnomAD) are broadly higher than, or at least consistent with, clinically ascertained disease prevalence at several loci (Hiatt et al., 2025). This pattern—more apparently pathogenic genotypes in population data than there are diagnosed patients—is most simply explained by underdiagnosis, incomplete penetrance, or variable expressivity, rather than by a systematic overcall of pathogenic alleles, and motivates broader inclusion of TR genotyping in both pediatric and adult diagnostic pipelines.

**Emerging epigenetic and ML-based screening.** Independent of repeat sizing itself, DNA methylation at the *C9orf72* locus offers a second, orthogonal signal for carrier status. Ramesh et al. (2026) found eight CpG sites within *C9orf72* significantly hypermethylated in pathogenic-expansion carriers and trained a LASSO logistic-regression classifier on a subset of nine CpGs that reached 98.6% mean accuracy and, when applied blindly to an independent cohort of 2,458 subjects, correctly flagged all four true carriers (confirmed by repeat-primed PCR) with zero false positives among 17 randomly selected controls. Because this approach uses standard genome-wide methylation arrays rather than specialized repeat-sizing assays, it points toward a practical path for opportunistically screening large existing epidemiological and psychiatric cohorts for *C9orf72* carriers—including the bipolar-disorder cohort in which the method was validated—without requiring every sample to be re-run through dedicated repeat-expansion PCR or long-read sequencing.

Taken together, this five-locus computational comparative analysis and six-source primary synthesis suggest that progress on repeat expansion disorders will come less from any single new assay and more from triangulating three complementary signals that are individually imperfect: locus-specific size thresholds that are still being refined by large meta-analyses (§4, *C9orf72*); direct biophysical/structural characterization of the repeat sequence itself (§3.2–3.3, GC content and G-quadruplex propensity); and orthogonal molecular biomarkers such as DNA methylation that can scale to population-level screening (§4, Ramesh et al., 2026).

## 5. Limitations

Three methodological constraints bound the interpretations in this atlas:

1. **Sliding-window saturation in G4 scoring.** In `score_g4.py`, the 25 bp sliding window becomes fully saturated by a single homogeneous repeat motif well below 10 repeat copies. Consequently, `Max_G4_Score` reflects motif-intrinsic G-quadruplex propensity rather than length-dependent escalation in instability, and should not be interpreted as evidence that longer expansions carry identical biophysical risk.
2. **Uninterrupted synthetic sequences.** All modeled sequences are pure, uninterrupted canonical tracts. In patient genomes, sequence interruptions (such as `CCG` or `CAT` interruptions) can substantially modify repeat instability, penetrance, and age of onset (Hiatt et al., 2025).
3. **Open-access primary-source scope.** To ensure full verifiability and reproducibility without institutional paywalls, the primary-source anchor is restricted to six open-access primary and database sources.

## 6. Reproducibility & AI Disclosure

All synthetic scoring scripts (`03_scripts/score_g4.py`), plotting code (`03_scripts/plot_results.py`), processed outputs (`02_data/processed/repeat_stability_scores.csv`), and high-resolution figures (`04_figures/`) are maintained in the project repository (`github.com/dhanya-rg`) alongside the audited STRchive snapshot (`02_data/raw/STRchive-loci.json`). **AI Disclosure:** Large language model tools were used to assist with Python code scaffolding, directory organization, and draft editing. All primary-source PDF selection, reading, verification, script execution, data auditing, and final scientific synthesis were conducted by the author.

## 7. References

1. Ash, P. E. A., Bieniek, K. F., Gendron, T. F., Caulfield, T., Lin, W.-L., DeJesus-Hernandez, M., et al. (2013). Unconventional translation of *C9ORF72* GGGGCC expansion generates insoluble polypeptides specific to c9FTD/ALS. *Neuron*, 77(4), 639–646. https://doi.org/10.1016/j.neuron.2013.02.004
2. DeJesus-Hernandez, M., Mackenzie, I. R., Boeve, B. F., Boxer, A. L., Baker, M., Rutherford, N. J., et al. (2011). Expanded GGGGCC hexanucleotide repeat in noncoding region of *C9ORF72* causes chromosome 9p-linked FTD and ALS. *Neuron*, 72(2), 245–256. https://doi.org/10.1016/j.neuron.2011.09.011
3. Hiatt, L., Weisburd, B., Dolzhenko, E., Rubinetti, V., Avvaru, A. K., VanNoy, G. E., et al. (2025). STRchive: a dynamic resource detailing population-level and locus-specific insights at tandem repeat disease loci. *Genome Medicine*, 17(1), 29. https://doi.org/10.1186/s13073-025-01454-4
4. Iacoangeli, A., Al Khleifat, A., Jones, A. R., Sproviero, W., Shatunov, A., Opie-Martin, S., et al. (2019). *C9orf72* intermediate expansions of 24–30 repeats are associated with ALS. *Acta Neuropathologica Communications*, 7(1), 115. https://doi.org/10.1186/s40478-019-0724-4
5. Mangiarini, L., Sathasivam, K., Seller, M., Cozens, B., Harper, A., Hetherington, C., et al. (1996). Exon 1 of the *HD* gene with an expanded CAG repeat is sufficient to cause a progressive neurological phenotype in transgenic mice. *Cell*, 87(3), 493–506. https://doi.org/10.1016/S0092-8674(00)81369-0
6. Ramesh, N., Evans, A., Wojta, K., Yang, Z., Boks, M. P., Kahn, R. S., et al. (2026). Accurate DNA methylation predictor for *C9orf72* repeat expansion alleles in the pathogenic range. *Human Genetics and Genomics Advances*, 7(1), 100522. 
