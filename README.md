# RNA-seq Differential Expression and Tissue-Specificity Analysis in R

An end-to-end bulk RNA-seq analysis of six human tissues using **limma-voom** and **edgeR**. The pipeline filters and TMM-normalises a raw count matrix, explores sample structure with multidimensional scaling, tests for differential expression between **kidney and brain**, and then classifies every expressed gene as *tissue-specific*, *tissue-elevated* or *not elevated* across all six tissues. Results are documented in a fully reproducible R Markdown report, and a helper function (`gene_info_report()`) produces a per-gene expression summary with plots for any gene of interest.

> **Course project:** this work was completed as part of a university bioinformatics course. It was developed as part of a group course project.

---

## Dataset

| Property | Value |
|---|---|
| Data type | Bulk RNA-seq raw read counts (gene-level) |
| Genes | 28,391 |
| Samples | 18 |
| Tissues | brain, heart, kidney, liver, lung, muscle (6) |
| Donors | S7, S12, S13 (3 biological replicates per tissue) |
| Files | `data/Counts2025.csv` (genes x samples count matrix), `data/Metadata2025.csv` (tissue and donor per sample) |

Sample names in the count matrix follow the pattern `<tissue>_<donor>` (e.g. `kidney_S12`). The dataset was provided as course material.

## Methods

1. **Data loading and sample matching** - read counts and metadata; rebuild metadata row names as `tissue_donor` and reorder them so that samples match the count-matrix columns exactly.
2. **Low-expression filtering** - keep genes with at least 10 reads in at least one sample.
3. **Normalisation** - build an edgeR `DGEList` and apply TMM (trimmed mean of M-values) normalisation with `calcNormFactors()`.
4. **voom transformation** - convert counts to log2-CPM with precision weights that model the mean-variance relationship (`voom()`), using a no-intercept design matrix (`~0 + Tissue`).
5. **Exploratory analysis** - multidimensional scaling (`plotMDS()`) to check how samples cluster.
6. **Differential expression (kidney vs brain)** - fit a linear model (`lmFit()`), apply the contrast `kidney - brain` (`makeContrasts()`, `contrasts.fit()`), moderate statistics with empirical Bayes (`eBayes()`) and extract results with `topTable()`. Genes with Benjamini-Hochberg adjusted P <= 0.01 are called DE and labelled `DE_UP` / `DE_DOWN` (higher / lower in kidney) or `notDE_UP` / `notDE_DOWN`.
7. **Tissue-specificity classification (Track 2)** - compute TMM-normalised CPM, average it per tissue, and classify each gene by its highest-expressing tissue:
   - **Tissue-specific:** expression in the top tissue is >= 4x the *maximum* of all other tissues.
   - **Tissue-elevated:** expression in the top tissue is >= 2x the *mean* of all other tissues (and not tissue-specific).
   - **Not elevated:** neither criterion is met.
8. **Integration** - count specific/elevated genes per tissue and measure how many kidney-vs-brain DEGs are tissue-specific or tissue-elevated.
9. **Gene lookup** - `gene_info_report(gene)` prints the per-tissue average CPM, the tissues where the gene is specific or elevated, its overall class, and draws a bar plot (tissue averages) and a box plot (replicate variability).

## Key Results

### Filtering and differential expression (kidney vs brain, adj. P <= 0.01)

| Metric | Value |
|---|---|
| Genes before filtering | 28,391 |
| Genes after filtering | 20,761 |
| Differentially expressed genes | **7,280** (35.1% of tested genes) |
| DE_UP (higher in kidney) | 3,586 |
| DE_DOWN (higher in brain) | 3,694 |
| Top hit (by B-statistic) | **NAPB**, logFC = -5.68 (brain-enriched) |

The ten strongest hits (NAPB, RTN1, SCN2A, KIF5C, NAP1L3, SNAP25, ATP2B2, SNAP91, GABRA1, SV2B) are all well-known neuronal / synaptic genes with large negative fold changes, i.e. strongly brain-enriched.

### Tissue-specificity classification (20,761 genes)

| Class | Genes | Share |
|---|---|---|
| Tissue-specific | 4,529 | 22% |
| Tissue-elevated | 10,676 | 51% |
| Not elevated | 5,556 | 27% |

| Tissue | Tissue-specific genes | Tissue-elevated genes |
|---|---:|---:|
| brain | **1,840** | 2,354 |
| heart | 199 | 1,019 |
| kidney | 432 | 1,325 |
| liver | 821 | 1,847 |
| lung | 778 | 1,914 |
| muscle | 459 | 2,217 |

Of the 7,280 kidney-vs-brain DEGs, **56.1%** (4,083) are tissue-elevated and **31.1%** (2,266) are tissue-specific, so **87.2%** of DEGs reflect tissue-preferential expression. Brain has by far the most tissue-specific genes, while heart has the fewest, consistent with its overlap with skeletal muscle.

### Figures

**voom mean-variance trend.** Square-root standard deviation versus average log2 count for each gene; the fitted trend (red) shows that variability decreases with expression level, which voom converts into observation-level precision weights.

![voom mean-variance trend](figures/mean-var.png)

**MDS plot of the 18 samples.** The three donor replicates of each tissue cluster tightly together, and the tissues separate clearly along the first two dimensions (30% and 19% of the variation), confirming that tissue of origin is the dominant source of variation.

![MDS plot of samples](figures/logfc.png)

*Note: in this figure the legend colours do not match the point colours (the legend uses `unique(design$Tissue)` order rather than factor-level order), so the clusters should be read by grouping rather than by legend colour.*

**log fold change by gene category.** Distribution of kidney-vs-brain logFC for `DE_DOWN`, `DE_UP`, `notDE_DOWN` and `notDE_UP` genes (outliers hidden). DE genes show much larger absolute fold changes than non-significant genes.

![logFC by gene category](figures/genecat.png)

**Example gene: NAPB.** Output of `gene_info_report("NAPB")`: average TMM-normalised CPM per tissue (left) and replicate-level distribution (right). NAPB averages about 580 CPM in brain versus roughly 9-15 CPM in every other tissue, making it a clear brain-specific gene.

![NAPB expression across tissues](figures/average-dist.png)

## Repository structure

```
rnaseq-tissue-de-analysis/
├── data/
│   ├── Counts2025.csv            # raw gene-level counts (28,391 genes x 18 samples)
│   └── Metadata2025.csv          # tissue and donor for each sample
├── scripts/
│   └── project.R                 # full analysis as a plain R script
├── report/
│   ├── project_report.Rmd        # R Markdown report (source)
│   └── project_report.html       # rendered, self-contained HTML report
├── figures/
│   ├── average-dist.png          # NAPB expression profile
│   ├── genecat.png               # logFC by gene category
│   ├── logfc.png                 # MDS plot of samples
│   └── mean-var.png              # voom mean-variance trend
├── rnaseq-tissue-de-analysis.Rproj
├── .gitignore
├── LICENSE
└── README.md
```

## Requirements

- **R >= 4.x** (the report was re-rendered successfully with R 4.5.2)
- **Bioconductor:** `limma`, `edgeR`
- **CRAN:** `BiocManager`, `knitr`, `rmarkdown`
- **Pandoc** for rendering the report (bundled with RStudio)

```r
install.packages(c("BiocManager", "knitr", "rmarkdown"))
BiocManager::install(c("limma", "edgeR"))
```

## How to run

1. Clone the repository and open `rnaseq-tissue-de-analysis.Rproj` in RStudio. This sets the working directory to the repository root, so the `data/...` paths resolve.
2. Run the full analysis script:

   ```r
   source("scripts/project.R")
   ```

   The script installs `limma` / `edgeR` only if they are missing and calls `View()` to inspect the input tables, so it is intended for interactive use in RStudio.
3. Or render the report (from the repository root):

   ```r
   rmarkdown::render("report/project_report.Rmd")
   ```

   The report's setup chunk sets `knitr::opts_knit$set(root.dir = "..")`, so the same `data/...` paths work when knitting from `report/`.

### Viewing the rendered report

A pre-rendered report is included at [`report/project_report.html`](report/project_report.html). GitHub shows HTML files as source code, so download the file and open it in a browser. Optionally, it can be viewed online through a raw-HTML viewer such as [htmlpreview.github.io](https://htmlpreview.github.io/).

## Tools and skills

R, Bioconductor, limma, voom, edgeR, TMM normalisation, RNA-seq, differential gene expression, linear models, empirical Bayes moderation, multiple-testing correction (FDR / Benjamini-Hochberg), multidimensional scaling (MDS), tissue-specificity analysis, CPM, transcriptomics, R Markdown, knitr, reproducible research, data visualisation.

## Author

**Aida Maleki Roudposhti** - GitHub: [aidamalekiroudposhti-arch](https://github.com/aidamalekiroudposhti-arch)

## License

The code and documentation in this repository are released under the [MIT License](LICENSE).

The data files in `data/` (`Counts2025.csv`, `Metadata2025.csv`) were provided as course material and are **not** covered by the MIT License.
