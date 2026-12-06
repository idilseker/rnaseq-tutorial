# Module 2 – Single-Cell RNA-seq Analysis

## 1. What Is Single-Cell RNA Sequencing?

Single-cell RNA sequencing (scRNA-seq) is a sequencing technology that
allows the investigation of gene expression of each cell.

In bulk RNA-seq, RNA is extracted from a sample containing many cells,
such as a piece of tissue, and the measured expression represents the
average across all cells in the sample. This means we cannot see the
differences between the cells. For example, if some cells have high
expression of a gene and other cells have low expression, bulk
sequencing gives us only one mixed result. scRNA-seq allows these
differences between cell types and cell states within the same sample to
be investigated.

scRNA-seq is commonly used to identify cell types and cell states,
investigate cellular heterogeneity and compare cells between conditions,
such as disease and healthy tissue, different tissue types, or before
and after treatment.

This part describes an scRNA-seq data analysis pipeline using basic code
in the R/RStudio environment. Routine analysis steps are covered, and
DEG lists are obtained for downstream analyses such as functional
enrichment (GO, KEGG) and protein-protein interaction (PPI) analysis.

![Single-cell RNA-seq: what the data is and how it is
made](images/scrnaseq_data_overview.svg)

**Keywords - terminology**

**QC (Quality Control)**: Checking the data to find and remove
low-quality cells before the analysis.

**Matrix (gene × barcode)**: A big table. Rows are genes, columns are
cells (barcodes). Each number shows how many transcripts of a gene are
detected in a cell.

**Barcode**: A short DNA tag. Each cell goes into its own tiny droplet,
and all RNA molecules from that droplet get the same barcode. This way,
we know which RNA came from which cell.

**nFeature**: The number of different genes found in one cell.

**nCount**: The total number of RNA molecules (reads/UMIs) found in one
cell.

**percent.mt**: The percentage of RNA in a cell that comes from
mitochondrial genes. A high value often means the cell is damaged or
dying.

**Thresholds**: Limits (minimum or maximum values) that we use to decide
which cells to keep and which cells to remove.

**p val (p-value):** For each gene, the expression values of the two
groups of cells are compared with a t-test. The t-test checks whether
the mean expression of the gene differs between the two groups, taking
into account how much the values vary within each group. Seurat uses
two-sample t-test, which does not assume that the two groups have equal
variance. The p-value is the probability of observing a difference at
least as large as the one measured if there were no real difference
between groups. A small p-value (e.g., \< 0.05) indicates that the
observed difference is unlikely to be due to chance alone.

**Adjusted p-value (p_val_adj):** In single-cell analysis, we test
thousands of genes at the same time. When we do many tests, some genes
look significant just by chance. For example, if 20,000 genes are tested
with a cutoff of 0.05, around 1,000 genes would pass even if no gene
were truly different. The adjusted p-value corrects for this. We used
the Benjamini–Hochberg (BH) correction, which controls the false
discovery rate (FDR). The FDR is the expected proportion of false
positives among the genes called significant. BH ranks all p-values from
smallest to largest and multiplies each one by the number of tests
divided by its rank. This makes the correction strict for the smallest
p-values and milder for the larger ones. A BH-adjusted p-value \< 0.05
means that among all genes called significant at this cutoff, no more
than 5% are expected to be false positives. We usually use the adjusted
p-value (e.g., \< 0.05) to decide which genes are really different.

**Doublet / Singlet**: A singlet is one single cell in a droplet (good).
A doublet is two cells in one droplet by mistake (bad), so we remove it.

**Seurat**: A popular R package for analyzing single-cell RNA-seq data
(QC, clustering, finding marker genes, and so on) (Hao et al., 2024:
<https://doi.org/10.1038/s41587-023-01767-y>).

### Preprocessing

Before starting the analyses, you should get to know the data. In this
tutorial, we will analyze LM and CRC samples (liver metastasis and
colorectal cancer); the analysis will begin with a pre-created Seurat
object saved in .rds format. If you do not have a Seurat object for your
data, you can create one from the matrix, barcode, and feature files
described below by following the Seurat guided clustering tutorial
(<https://satijalab.org/seurat/articles/pbmc3k_tutorial>). The data used
here come from GEO accession GSE178318
(<https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178318>; Che et
al., 2021, Cell Discovery:
<https://doi.org/10.1038/s41421-021-00312-y>), which contains primary
CRC, matched liver metastasis, and blood (PBMC) samples from six
patients. Three of them (COL07, COL12, and COL16) were treatment-naive,
and only these are used in this tutorial.

What are matrix, barcode, and feature files?

Single-cell data generated with 10x Genomics are usually given as three
files that create a big table/matrix called a count matrix. In this
matrix:

Rows represent genes. Each row shows one gene.

Columns represent cells. Each column shows one cell.

Each value is a count. It shows how many times a gene is detected in a
cell. For example, if the value is 5, this gene is detected 5 times in
this cell. If the value is 0, the gene is not detected in this cell.

We can represent this table as follows:

|        | Cell 1 | Cell 2 | Cell 3 |
|:-------|:-------|:-------|:-------|
| Gene A | 5      | 0      | 2      |
| Gene B | 0      | 3      | 1      |
| Gene C | 7      | 1      | 0      |

Gene A is detected 5 times in Cell 1, 0 times in Cell 2, and 2 times in
Cell 3. Also, Cell 1 has 5 counts of Gene A, 0 of Gene B, and 7 of Gene
C.

The three files give us the parts of this table:

- **matrix.mtx**: contains gene expression; it is a count matrix (genes
  x cells)
- **barcodes.tsv**: the names of the columns; contains the unique
  barcode for each cell.
- **features.tsv**: the names of the rows; contains the gene IDs and
  gene names.

## 2. Installing and Loading Packages

At the beginning of the analysis, required R packages must be installed
and loaded into the current R session. Install and load are different
processes. Installation is done once in the R environment; then, in
every new session, they must be called with the library() function.
Packages are installed via several sources: CRAN (install.packages()),
Bioconductor (BiocManager), or GitHub (devtools::install_github()).

``` r
#CRAN packages:
install.packages("BiocManager")
install.packages("devtools")
install.packages("Seurat")
install.packages("dplyr")
install.packages("ggplot2")
install.packages("patchwork")
install.packages("Matrix")
install.packages("harmony")
#Bioconductor packages:
BiocManager::install("SingleCellExperiment")
BiocManager::install("scDblFinder")
BiocManager::install("SingleR")
BiocManager::install("celldex")
#GitHub packages:
devtools::install_github("immunogenomics/presto")
```

**Note:** Accessing package documentation in R; detailed information
like functions and their arguments can be accessed in several ways:

- ?function_name
- help(function_name)

**Note:** Remember to run the library code to recall them every time you
open R. Otherwise, you will get an error.

## 3. Loading the Seurat Object

``` r
library(Seurat)
seurat_obj <- readRDS("_your_path_here_")
```

This code loads the Seurat package and reads our data file into R.

- `seurat_obj` is the name we give to our object. RStudio keeps it in
  memory, and we use this name in all the next steps.
- `readRDS()` is the function that reads an .rds file. An .rds file is a
  file format that R uses to save a single object.
- `"_your_path_here_"` is a placeholder for the file path. The path
  shows where the file is on your computer.

Before running the code, replace `"_your_path_here_"` with the location
of the file on your computer, for example `"path/to/seurat_obj.rds"`.
Keep the quotation marks around the path. In R, we use a forward slash
(/) in file paths, not a single backslash (). You can also use two
backslashes (\\ instead, for example `"path\\to\\seurat_obj.rds"`. It is
also a good idea to use only English characters (ASCII) and no spaces in
file names, folder names and paths. A folder name like “Masaüstü”, for
example, can cause errors when loading data.

### Getting to Know the Data

After loading the object, we take a quick look at it before we start the
analysis. This step is very important. If we know what is inside the
data, we can choose the right steps and settings later. We can also find
problems early, for example a missing group, a wrong label, or too few
cells in one group.

``` r
seurat_obj
```

    An object of class Seurat 
    33624 features across 60728 samples within 1 assay 
    Active assay: RNA (33624 features, 0 variable features)
     1 layer present: counts

``` r
head(seurat_obj@meta.data)
```

                               orig.ident nCount_RNA nFeature_RNA
    AAACCTGAGAAACCTA_COL07_CRC       Cell       5565         1241
    AAACCTGAGACAATAC_COL07_CRC       Cell       5892         1845
    AAACCTGAGACGCAAC_COL07_CRC       Cell       3372          933
    AAACCTGAGCAGATCG_COL07_CRC       Cell        946          549
    AAACCTGAGCTATGCT_COL07_CRC       Cell       1565          571
    AAACCTGAGGACATTA_COL07_CRC       Cell       1866          817
                                                       V1           sample   COL
    AAACCTGAGAAACCTA_COL07_CRC AAACCTGAGAAACCTA_COL07_CRC AAACCTGAGAAACCTA COL07
    AAACCTGAGACAATAC_COL07_CRC AAACCTGAGACAATAC_COL07_CRC AAACCTGAGACAATAC COL07
    AAACCTGAGACGCAAC_COL07_CRC AAACCTGAGACGCAAC_COL07_CRC AAACCTGAGACGCAAC COL07
    AAACCTGAGCAGATCG_COL07_CRC AAACCTGAGCAGATCG_COL07_CRC AAACCTGAGCAGATCG COL07
    AAACCTGAGCTATGCT_COL07_CRC AAACCTGAGCTATGCT_COL07_CRC AAACCTGAGCTATGCT COL07
    AAACCTGAGGACATTA_COL07_CRC AAACCTGAGGACATTA_COL07_CRC AAACCTGAGGACATTA COL07
                               type treatment_status
    AAACCTGAGAAACCTA_COL07_CRC  CRC            naive
    AAACCTGAGACAATAC_COL07_CRC  CRC            naive
    AAACCTGAGACGCAAC_COL07_CRC  CRC            naive
    AAACCTGAGCAGATCG_COL07_CRC  CRC            naive
    AAACCTGAGCTATGCT_COL07_CRC  CRC            naive
    AAACCTGAGGACATTA_COL07_CRC  CRC            naive

``` r
table(seurat_obj$type, seurat_obj$treatment_status)
```

         
          naive
      CRC 33488
      LM  27240

- `seurat_obj` prints a short summary of the object. It shows the number
  of genes (features), the number of cells (samples), and the assays
  inside the object.
- `head(seurat_obj@meta.data)` shows the first 6 rows of the metadata
  table. Each row is one cell, and each column is information about that
  cell.
  - `@meta.data` is the part of the Seurat object that keeps the
    information about the cells.
  - `head()` shows only the first rows, so the output stays short.
- `table(seurat_obj$type, seurat_obj$treatment_status)` counts the cells
  in each group. It shows how many cells there are for each combination
  of sample type and treatment status.
  - `$` is used to take one column from the metadata.

**Why is this step important?** The metadata columns show how the cells
are grouped, for example by sample type or treatment status. We use
these columns many times later: in quality control, in batch correction,
and when we compare groups in DEG analysis. So we should check them
carefully before we start. Are the column names correct? Are all the
groups there? Does each group have enough cells? It is much easier to
fix a problem here than at the end of the analysis.

**Important metadata columns used in this tutorial:**

- `orig.ident`: the sample name of each cell.
- `nCount_RNA`: the total number of RNA molecules (UMIs) found in a
  cell.
- `nFeature_RNA`: the number of different genes found in a cell.
- `type`: the tissue of origin of the cell, either CRC (primary
  colorectal cancer) or LM (liver metastasis).
- `treatment_status`: whether the patient received treatment before
  sampling (for example, naive = no treatment).
- `COL`: the patient ID of each cell. It shows which patient the cell
  comes from.

### Joining Layers

In Seurat v5, the data inside an object can be stored in separate parts
called layers. For example, if several samples were merged, each sample
may have its own counts layer (counts.1, counts.2, …). Some functions,
like `as.SingleCellExperiment()`, need all data in one layer. Otherwise,
they can give an error. For this reason, we join the layers at the
beginning of the analysis.

``` r
Layers(seurat_obj)
```

    [1] "counts"

``` r
seurat_obj <- JoinLayers(seurat_obj)
Layers(seurat_obj)
```

    [1] "counts"

- `Layers(seurat_obj)` shows the names of the layers in the object. We
  run it before and after joining to check the result.
- `JoinLayers()` is the function that joins the separate layers into one
  layer for each data type (for example, one “counts” layer).
- `seurat_obj <-` saves the joined object again with the same name.

**Note**: If you see only one “counts” layer in the first output, your
layers are already joined. You can skip this step. This function works
only on Seurat v5 objects.

## 4. Quality Control and Filtering

This step is an essential preprocessing step used to identify and remove
low-quality cells. Low-quality cells can result from cell damage, cell
death, inefficient RNA capture, or technical problems during sequencing
and library preparation. These cells add noise to the data, which can
make it difficult to distinguish real biological signals.

For data preprocessing:

**Duplicate genes:** Sometimes the same gene name appears on more than
one row of the count matrix. Each gene name should appear only once,
because repeated names can cause errors or misleading results in the
next steps. So we check the gene names for repeats.

``` r
duplicate_rows <- rownames(seurat_obj)[duplicated(rownames(seurat_obj))]
print(duplicate_rows)
```

    character(0)

``` r
seurat_obj <- seurat_obj[!rownames(seurat_obj) %in% duplicate_rows, ]
any(duplicated(rownames(seurat_obj)))
```

    [1] FALSE

- `duplicated(rownames(seurat_obj))` checks each gene name. It gives
  TRUE if the name has already appeared before, and FALSE if not.
- `duplicate_rows` is the list of the repeated gene names.
- `print(duplicate_rows)` shows this list on the screen.
- `seurat_obj[!rownames(seurat_obj) %in% duplicate_rows, ]` removes
  every copy of a duplicated gene (not only the extra copies).
  `any(duplicated(rownames(seurat_obj)))` should then return FALSE.

**Note:** A Seurat object usually cannot have repeated gene names. When
we create the object with `Read10X()` or `CreateSeuratObject()`, Seurat
changes repeated names automatically (for example, the second “GENE”
becomes “GENE.1”). So in most cases, this code prints `character(0)`,
which means there are no repeated names. The check is still a good
habit, but it is most useful on the raw count matrix, before we create
the Seurat object.

### 4.1 Selecting Samples

In this step, we keep only the cells that fit our biological question.
We make two choices:

- We remove the peripheral blood mononuclear cells (PBMCs). These are
  cells from the blood, not from the tissue. In this tutorial, we want
  to study the cells in the colorectal cancer (CRC) tissue and the liver
  metastasis (LM) tissue. Blood cells are in a different environment.
- Also, we keep only the naive labelled samples. “Naive” means the
  patient did not receive any treatment (e.g., chemotherapy) before the
  sample was taken. In this tutorial, we want to study the differences
  between the colorectal cancer (CRC) tissue and the liver metastasis
  (LM) tissue. We are *not* interested in the effect of treatment. In
  our case treated cells would add a second difference to the data, so
  we leave them out to keep our question simple. If your question is
  about treatment, you can keep the treated samples and cells and skip
  this step.

After this step, we check the result. Only LM and CRC samples should be
left in the object.

**Note:** These steps are based on this data and the question we want to
analyze. If your dataset or your question changes, these selection
criteria will also change.

``` r
seurat_obj <- subset(seurat_obj, subset = type != "PBMC")
naive_cells <- WhichCells(seurat_obj, expression = treatment_status == "naive")
seurat_obj <- subset(seurat_obj, cells = naive_cells)
table(seurat_obj$type)
```

      CRC    LM 
    33488 27240 

Next, we create a new metadata column for the samples. In our data, each
sample is one tissue (CRC or LM) from one patient. So we join the
patient ID and the tissue type into one label. We need this column
later, in doublet detection (Section 5).

``` r
seurat_obj$patient_tissue<-paste(seurat_obj$COL,seurat_obj$type, sep = "_")
table(seurat_obj$patient_tissue)
```

    COL07_CRC  COL07_LM COL12_CRC  COL12_LM COL16_CRC  COL16_LM 
        16954     16041     10707      3004      5827      8195 

- `seurat_obj$COL` is the metadata column with the patient ID of each
  cell.
- `paste()` joins two pieces of text into one. Here it joins the patient
  ID and the tissue type for each cell.
- `sep = "_"` puts an underscore between the two parts (for example,
  `P1_CRC`).
- `seurat_obj$patient_tissue <-` saves the result as a new column in the
  metadata.
- `table(seurat_obj$patient_tissue)` counts the cells in each sample, so
  we can check that the new column looks correct.

> “I was naive and hopeful and lost. Now I’m aware and driving my
> thoughts”
>
> \- The Neighbourhood, *R.I.P. 2 My Youth*

### 4.2 QC Metrics (nFeature_RNA, nCount_RNA, percent.mt)

Some commonly used quality control metrics:

**nFeature_RNA\***: It represents the number of unique genes in each
cell. A very low number may indicate a damaged cell, an empty droplet,
or inefficient capture. A high number may indicate two or more cells in
a droplet during capture.

**nCount_RNA\***: It represents the total number of RNA molecules
detected in each cell, measured using unique molecular identifiers
(UMIs). A very low count can be caused by poor quality cells. Also,
unusually high counts can be caused by potential doublets or more cells
read in the same droplet.

**percent.mt\***: It represents the percentage of total RNA counts from
the mitochondrial genes.

Healthy cells usually have a low percentage. When a cell is damaged or
stressed, its membrane can break, and the RNA in the cytoplasm leaks
out. The RNA inside mitochondria remains within the cell, so the
mitochondrial ratio increases. For this reason, a high percentage often
means a dying or low-quality cell, and we remove these cells from the
analysis (Ilicic et al., 2016:
<https://doi.org/10.1186/s13059-016-0888-1>).

\*The filter cutoffs for these parameters vary from one dataset to
another. The upper and lower filter values are determined by using a
violin plot (VlnPlot).

> “Strangelove, strange highs and strange lows Strangelove, that’s how
> my love goes”
>
> \- Depeche Mode, *Strangelove*

``` r
library(ggplot2)
library(patchwork)
```

``` r
seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-") #mt percentage
```

- `seurat_obj[["percent.mt"]] <-` creates a new column called
  `percent.mt` in the metadata of the object. The result of the right
  side is saved in a new column.
- `PercentageFeatureSet()` calculates the percentage of counts that come
  from a group of genes in each cell.
- `pattern = "^MT-"` chooses the genes for this group. The `^` means
  “starts with”, so this pattern selects all genes whose names start
  with “MT-”. These are the human mitochondrial genes.

``` r
VlnPlot(seurat_obj,
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
        ncol = 3, pt.size = 0.0001) #violin plot for before filtering
```

![](Road2torial_scRNA_files/figure-commonmark/unnamed-chunk-11-1.png)

- `VlnPlot()` draws a violin plot. The shape shows how the values are
  spread across the cells.
- `features` give the values to plot.
- `ncol = 3` puts the three plots in one row with three columns.
- `pt.size = 0.0001` sets the size of the dots (cells) on the plot. This
  very small value makes the dots almost invisible, so the violin shape
  is easier to see.

**Note:** In this data, we filtered the cells by the number of detected
genes (nFeature_RNA) and the mitochondrial percentage (percent.mt).
However, cells can also be filtered by the total number of RNA counts
(nCount_RNA).

``` r
min_features <- 200
seurat_obj <- subset(seurat_obj, subset = nFeature_RNA > min_features & percent.mt < 15)
```

- `min_features <- 200` sets the minimum value for `nFeature_RNA`, the
  number of genes detected in a cell. A cell with fewer genes is often
  empty or low quality.
- `subset(seurat_obj, subset = ...)` keeps only the cells that meet the
  condition.
- `nFeature_RNA > min_features` keeps the cells with more than 200
  detected genes.
- `percent.mt < 15` keeps the cells with a mitochondrial percentage
  lower than 15%. High values may indicate damaged or dying cells.

> “Hey, I’m gonna get you too. Another one bites the dust”
>
> \- Queen, *Another One Bites the Dust*

``` r
VlnPlot(seurat_obj,
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
        ncol = 3, pt.size = 0.0001)
```

![](Road2torial_scRNA_files/figure-commonmark/unnamed-chunk-13-1.png)

## 5. Doublet Detection and Removal

Doublet: In single-cell RNA sequencing, each cell goes into a droplet,
and each droplet gets its own barcode (like an ID number). Ideally, one
droplet only includes one cell. This is called a singlet. Sometimes,
however, two cells are captured in the same droplet. This is called a
doublet. Because the two cells share one barcode, the system cannot tell
them apart, and it counts them as a single cell.

<img src="images/doublet_schematic.png" style="width:80.0%"
data-fig-alt="Schematic comparing a singlet droplet with a doublet droplet" />

A doublet has the RNA of two or more different cells mixed together.
Doublets may form their own separate cluster in the data, but they still
share gene expression features with the cell types that they come from.
Because of this, a doublet can look like a new cell type that does not
exist, or it can be given a wrong cell type name. Doublets can also
mislead the differential expression analysis.

> “Whiskey on the rocks, a double or a shot”
>
> \- AC/DC, *Whiskey on the Rocks*

Doublets often have high `nFeature_RNA` and `nCount_RNA` values because
they carry the RNA of two cells. But these two values are not enough to
separate them from real cells. That is why we use a special tool,
scDblFinder (Germain et al., 2021:
<https://doi.org/10.12688/f1000research.73600.2>).

``` r
library(SingleCellExperiment)
library(scDblFinder)
set.seed(123)   # scDblFinder involves random steps
sce <- as.SingleCellExperiment(seurat_obj)
sce <- scDblFinder(sce, samples = "patient_tissue", verbose = TRUE)
```

      |                                                                            
      |                                                                      |   0%
      |                                                                            
      |============                                                          |  17%
      |                                                                            
      |=======================                                               |  33%
      |                                                                            
      |===================================                                   |  50%
      |                                                                            
      |===============================================                       |  67%
      |                                                                            
      |==========================================================            |  83%
      |                                                                            
      |======================================================================| 100%

BTW, This step might take a little bit of time based on your computer’s
capabilities.

> “Said, “Woman, take it slow, It’ll work itself out fine. All we need
> is just a little patience””s
>
> — Guns N’ Roses, *Patience*

``` r
hist(sce$scDblFinder.score)
```

![](Road2torial_scRNA_files/figure-commonmark/unnamed-chunk-15-1.png)

- `as.SingleCellExperiment(seurat_obj)` changes our Seurat object into a
  SingleCellExperiment object. scDblFinder needs this format and saves
  the object under the name ‘`sce`’. The sample information in the
  metadata (for example, the `patient_tissue` column) comes with it.

**Note**: Before this conversion, the layers must be joined (see Section
3, “Joining Layers”). Otherwise, the conversion can fail.

- `scDblFinder()` is the function that finds the doublets. It adds the
  score and the class of each cell to the `sce` object.
- `samples = "patient_tissue"` tells scDblFinder which column has the
  sample information. The function then searches for doublets in each
  sample separately, because doublets can only form between cells from
  the same sample. Change `"patient_tissue"` to the sample column in
  your own data. If your data has only one sample, you can skip this
  argument.
- `verbose = TRUE` shows the progress on the screen while the function
  is running.
- `hist(sce$scDblFinder.score)` draws a histogram of the scores. Most
  cells should have a low score, and a small group of cells should have
  a high score. This plot helps us check if the result looks reasonable.

``` r
# Removing doublets
seurat_obj$doublet_scores <- sce$scDblFinder.score
seurat_obj$doublet_class <- sce$scDblFinder.class
seurat_obj <- subset(seurat_obj, subset = doublet_class == "singlet")
```

The `sce` object contains the results from `scDblFinder`, but we
continue the analysis using the `Seurat` object. Therefore, the data
obtained from the `sce` object is added to the metadata of the `Seurat`
object. The final line removes the doublets.

- `seurat_obj$doublet_scores` is a new metadata column. We copy the
  doublet score of each cell (`sce$scDblFinder.score`) into it. A high
  score means the cell is more likely a doublet.
- `seurat_obj$doublet_class` is a second new metadata column. We copy
  the class of each cell (`sce$scDblFinder.class`) into it. The class is
  “singlet” or “doublet”.
- `subset(seurat_obj, subset = doublet_class == "singlet")` keeps only
  the cells with the class “singlet”, so the doublets are removed. We
  save the result as `seurat_obj` again.

Removing the predicted doublets is recommended for droplet-based data,
because some doublets are always expected (their rate grows with the
number of cells loaded per channel). Check the histogram from the
previous step and `table(seurat_obj$doublet_class)` before subsetting:
if only a few cells are called doublets, this line changes little, so it
is safe to run.

## 6. Normalization

Each cell has a different total number of RNA counts (`nCount_RNA`).
Part of this difference is real biology. But a big part is technical.
For example, more RNA is captured from some cells in the droplet, or
some cells are sequenced deeper than others. If we compare the cells
without a correction, a gene can look higher in one cell only because
that cell has more counts in total. Normalization reduces this technical
effect, so we can compare the cells fairly.

By default, Seurat uses the “LogNormalize” method
(<https://satijalab.org/seurat/reference/normalizedata>). It has three
steps:

1.  Divide: For each cell, we divide the count of each gene by the total
    counts of that cell.
2.  Multiply: We multiply the result by a scale factor (10,000 by
    default).
3.  Log: We add 1 and take the natural log. The “+1” is used because
    log(0) is not possible. The log step reduces the effect of very high
    values.

Here is a small example for one gene:

|  | Gene count | Total counts of the cell | Divide and multiply | After log |
|:--:|:--:|:--:|:--:|:--:|
| **Cell 1** | 5 | 5,000 | 5 / 5,000 × 10,000 = 10 | log(10 + 1) = 2.40 |
| **Cell 2** | 20 | 20,000 | 20 / 20,000 × 10,000 = 10 | log(10 + 1) = 2.40 |

Cell 2 has four times more counts for this gene. But it also has four
times more counts in total. After normalization, both cells have the
same value, so the gene has the same relative expression in the two
cells.

With the default values written explicitly, the code is:

``` r
seurat_obj <- NormalizeData(seurat_obj,
                            normalization.method = "LogNormalize",
                            scale.factor = 10000)
```

- `seurat_obj` is the object we normalize.
- `normalization.method = "LogNormalize"` chooses the method.
  “LogNormalize” is the default.
- `scale.factor = 10000` is the number we use in the multiplication
  step.

You can quickly run default normalization code with this line:

``` r
seurat_obj <- NormalizeData(seurat_obj)
```

The normalized values are stored in the “data” layer of the RNA assay,
and the raw counts remain in the “counts” layer.

If you want different values for normalization, you can change the
`normalization.method` and `scale.factor` values.

## 7. Highly Variable Gene (HVG) Selection

Thousands of genes are measured in each cell, but not all of them are
useful for finding cell types. Some genes have almost the same
expression level in every cell. For example, housekeeping genes work in
all cells, so we cannot use them to tell cells apart. Other genes change
a lot from cell to cell. For example, NKG7 is high in natural killer
(NK) cells and low in other cells, so it helps us separate NK cells from
the rest. Also, genes with very low expression are mostly zero, and they
mainly add noise.

> “All in all, you’re just another brick in the wall”
>
> – Pink Floyd, *Another Brick in the Wall*

If we use all the genes, the useful signal is mixed with a lot of noise,
and the calculations are slower. So, we usually select the genes that
change the most from cell to cell in our dataset. These are called
highly variable genes (HVGs). We use only these genes in the next steps
(scaling, PCA, clustering). The code below finds them.

``` r
seurat_obj <- FindVariableFeatures(seurat_obj,
                                   selection.method = "vst",
                                   nfeatures = 2500)
```

- `selection.method = "vst"` chooses the method to select the genes.
  `vst` means “variance-stabilizing transformation”. Genes with high
  expression usually have a high variance only because their values are
  large. `vst` removes this effect. First, it checks the normal
  relationship between the mean and the variance of each gene. Then, it
  finds the genes that are more variable than expected. This way, a gene
  is not selected only because it has high expression. For details, see
  Stuart et al., 2019 (<https://doi.org/10.1016/j.cell.2019.05.031>) and
  the FindVariableFeatures() documentation
  (<https://satijalab.org/seurat/reference/findvariablefeatures>).
- `nfeatures = 2500` This parameter determines how many variable genes
  Seurat should select. Seurat ranks all genes based on their
  cell-to-cell variability, from highest to lowest, and then retains the
  top 2,500 (the Seurat default is 2,000). Only these genes are used in
  subsequent steps (such as scaling and PCA). You can adjust this
  number: selecting too many genes may increase noise, while selecting
  too few might cause you to miss important genes.

You can view the most variable genes using the code below. It shows the
top 20 genes, but you can change this number.

``` r
#Top 20
top20 <- head(VariableFeatures(seurat_obj), 20)
#plot
plot1 <- VariableFeaturePlot(seurat_obj) +
  theme(legend.position="top")
plot2 <- LabelPoints(plot = plot1, points = top20, repel = TRUE) +
  theme(legend.position="none")
plot1 + plot2
```

![](Road2torial_scRNA_files/figure-commonmark/unnamed-chunk-20-1.png)

These lines first select the 20 most variable genes. Then they draw two
plots: one without gene names, and one with the names of the top 20
genes.

- `VariableFeatures(seurat_obj)` gives the names of the 2,500 variable
  genes that we selected in the previous step. They are ordered from the
  most variable to the least variable.
- `VariableFeaturePlot(seurat_obj)` draws a scatter plot of all genes.
  Each dot is a gene. The x-axis shows the average expression, and the
  y-axis shows the standardized variance (the variance after correcting
  for the mean–variance relationship).
- `LabelPoints(plot = plot1, points = top20, repel = TRUE)` writes the
  names of the top 20 genes on the plot; `repel = TRUE` keeps the labels
  from overlapping.

## 8. Data Scaling

Normalization fixes the differences in sequencing depth between cells.
But it does not make the genes comparable to each other. Some genes have
very high expression, and some genes have very low expression.

This is a problem for methods like PCA. PCA combines all the genes and
creates new axes, called principal components (PCs). The first PC shows
the direction where the cells differ the most (the largest variance).
Genes with high expression have large numbers, so they also have large
differences. Because of this, they can control the result, even if they
are not more important biologically.

Scaling addresses this problem. For each gene, it changes the values so
that the mean is 0 and the standard deviation is 1. After scaling, all
genes have the same variance. Consequently, a gene cannot exert a
dominant influence simply because it has a high expression level.

> “Bence artık sen de herkes gibisin”
>
> \- Cem Karaca, *Herkes Gibisin*

For example:

|                              | Cell 1 | Cell 2 | Cell 3 | After scaling |
|------------------------------|--------|--------|--------|---------------|
| **Gene A** (high expression) | 100    | 200    | 300    | -1, 0, 1      |
| **Gene B** (low expression)  | 1      | 2      | 3      | -1, 0, 1      |

Gene A has much bigger numbers than Gene B. But the ratio between the
cells is the same. After scaling, both genes have the same values.

``` r
seurat_obj <- ScaleData(object = seurat_obj,
                        features = VariableFeatures(seurat_obj),
                        verbose = TRUE)
```

- `object = seurat_obj` is the object we use. The scaled values are
  saved in it.
- `features = VariableFeatures(seurat_obj)` chooses the genes to scale.
  Here, we scale only the 2,500 variable genes from the previous step.
  This is faster, and these are the genes that we use in PCA.
- `verbose = TRUE` shows the progress messages on the screen.

## 9. Dimensionality Reduction

### 9.1 PCA and Choosing the Number of PCs

In the previous step, we selected highly variable genes (2,500 in our
case). Each cell is described by the scaled expression values of these
genes, so each cell has 2,500 numbers. We can imagine each cell as a
point in a space with 2,500 dimensions. It is impossible to draw or look
at the cells in such a space, and it is also difficult to compare them.

PCA is a linear dimension reduction method. PCA makes the data simpler.
It combines genes that change together into new variables called
principal components (PCs). Each PC is like a summary of many genes. PC1
shows the biggest differences between the cells. PC2 shows the next
biggest differences, and so on. The PCs are ordered from the largest to
the smallest variance. So, we can use only the first PCs and still keep
most of the important information.

**How many PCs should we keep?**

We use the elbow plot. The x-axis shows the PCs, and the y-axis shows
their standard deviation (how much variation each PC captures). Think of
this curve as an arm. PC1 is the shoulder, and the last PC is the hand.
Where is the elbow? It is the point where the arm bends, which is where
the curve changes from a steep drop to a flat line. Before the elbow,
each PC adds a lot of new information. After the elbow, each PC adds
very little, and it may mostly reflect noise. So, we choose the PCs
before the elbow. In our data, the curve flattens gradually after about
PC10, so the elbow alone does not give one clear number. We therefore
also check the cumulative variance below: the first 10 PCs explain about
70% of the variance, so we use the first 10 PCs (dims = 1:10) in the
next steps. This point is different in every dataset.

<img src="images/elbow_schematic.png" style="width:80.0%"
data-fig-alt="Schematic of an elbow plot with the shoulder, elbow and hand marked" />

> “Stop and wait a sec. When you look at me like that, my darlin’, what
> did you expect?”
>
> \- Arctic Monkeys, *505*

This choice is important. If we select too few PCs, we can lose real
biological differences. If we select too many PCs, we add noise, and the
analysis becomes more difficult. The next steps (Harmony, clustering,
UMAP) use this number. They do not use all the genes. They work only on
the PCs that we choose here. So, if the PCs have noise or miss real
differences, the clusters and the UMAP plot will have the same problem.

``` r
seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(object = seurat_obj), verbose = TRUE)
DimPlot(seurat_obj, reduction = "pca", label = TRUE)
```

![](Road2torial_scRNA_files/figure-commonmark/unnamed-chunk-22-1.png)

``` r
ElbowPlot(seurat_obj, ndims = 35)
```

![](Road2torial_scRNA_files/figure-commonmark/unnamed-chunk-22-2.png)

- `RunPCA()` runs the PCA and saves the result in the object under the
  name “pca”. By default, 50 PCs are calculated.
- `features = VariableFeatures(object = seurat_obj)` chooses the genes
  for PCA. Here, we use only the variable genes that we selected before.
- `verbose = TRUE` shows the progress messages on the screen.
- `DimPlot()` draws a scatter plot of the cells. Each dot is a cell.
- `reduction = "pca"` tells `DimPlot()` to use the PCA result. By
  default, the plot shows PC1 on the x-axis and PC2 on the y-axis.
- `label = TRUE` writes the group names on the plot. The cells are
  labelled by their current identity (the active identity of the
  object). In our object, all cells have the same identity (“Cell”), so
  you see only one label. In your data, the identity may be different,
  for example a sample column, so you may see several labels. The active
  identity is the metadata column that Seurat uses by default to group
  the cells. You can check it with `Idents(seurat_obj)`.
- `ElbowPlot()` draws the elbow plot. It shows the standard deviation of
  each PC.
- `ndims = 35` is the number of PCs to show on the x-axis. You can
  change it.

This plot shows our cells on the first two PCs. Each dot is a cell. PC1
is on the x-axis, and PC2 is on the y-axis. Most cells are close to each
other in the center. Some cells go away from the center in different
directions, which means that they are different from the other cells in
PC1 and PC2.

In some elbow plots, the “elbow” may not be clearly visible. The plot
also does not show exactly how much of the total variation the selected
PCs explain. The code below calculates this as a cumulative percentage.
Although it depends on the data, we usually choose enough PCs to explain
around 70–80% of the total variation.

``` r
pca_var <- Stdev(seurat_obj, reduction = "pca")^2   # variance of each PC
cum_var <- cumsum(pca_var) / sum(pca_var)           # cumulative variance ratio
threshold <- 0.73                                  # change this value if you want
PCNum <- which(cum_var > threshold)[1]              # first PC above the threshold
PCNum              # number of PCs
```

    [1] 10

``` r
cum_var[PCNum]     # variance explained by these PCs
```

    [1] 0.7407012

The required percentage value varies from one dataset to another.
However, as a common rule of thumb, it is considered sufficient if the
selected principal components account for 73% or more of the variance.
If this percentage is significantly lower, you may want to include
additional principal components. Note that this percentage is relative
to the 50 PCs calculated by RunPCA(), not to the total variance of all
genes.

### 9.2 UMAP

PCA is a linear reduction method. It is good for summarizing the data,
but it cannot show complex relationships between cells clearly. On the
first two PCs, the cells are mixed, and we cannot see clear groups.

UMAP (Uniform Manifold Approximation and Projection) is a non-linear
reduction method. Each cell has thousands of gene values, which is too
much to draw on a plot. UMAP makes a two-dimensional map of the cells.
First, it finds the closest neighbors of each cell, which are the cells
with similar expression. Then, it places the cells on a 2D plot and
tries to keep these neighbors close to each other. As a result, similar
cells come together, form groups, and different cells stay apart. Each
dot in the plot is a cell.

Think about the genes as the axes of a plot. With 2 genes, we can draw
each cell on a plot with 2 axes. With 3 genes, we can still draw it with
3 axes. But our data has thousands of genes, so we would need thousands
of axes (dimensions). We cannot draw or imagine this. UMAP brings the
cells into a space with fewer dimensions, so we can see them in a plot.
Some distances change in this process. Therefore, cells close to each
other in UMAP are likely to be similar, but the distances between
clusters and the sizes of clusters should not be interpreted directly.

<img src="images/umap_schematic.png" style="width:60.0%"
data-fig-alt="Schematic of UMAP grouping neighbouring cells into clusters" />

``` r
seurat_obj <- RunUMAP(seurat_obj, reduction = "pca", dims = 1:10,
                      reduction.name = "umap_pca")
DimPlot(seurat_obj, reduction = "umap_pca", group.by = "COL", pt.size = 0.25)
```

![](Road2torial_scRNA_files/figure-commonmark/unnamed-chunk-24-1.png)

``` r
DimPlot(seurat_obj, reduction = "umap_pca", group.by = "type", pt.size = 0.25)
```

![](Road2torial_scRNA_files/figure-commonmark/unnamed-chunk-24-2.png)

- `reduction = "pca"` tells UMAP to start from the PCA result.
- `dims = 1:10` means that UMAP uses the first 10 PCs. This number
  should be the same as the number we chose in Section 9.1.
- `reduction.name = "umap_pca"` is the name for this UMAP result. With a
  special name, we can keep more than one UMAP in the same object (for
  example, a second UMAP after Harmony) and compare them.
- `group.by = "COL"` colors the cells by patient (COL07, COL12, COL16).
  `group.by = "type"` colors the cells by the sample type (LM and CRC).
- `pt.size = 0.25` sets the size of the dots.

In the first plot, the cells are colored by patient (COL). The patients
are not well mixed. Some groups come mostly from one patient, and in the
big group on the right, the samples are in layers. This can indicate a
batch effect, which is a technical difference between samples. However,
patient-specific groups can also reflect real biological differences,
especially in tumor cells. In the second plot, the cells are colored by
sample type (`type`). CRC and LM cells share the big group, but some
small groups are mostly CRC. Because of the differences between samples,
we use Harmony in the next step. Then we compare the UMAP before and
after Harmony.

## 10. Batch Effect Correction with Harmony

**What is a Batch Effect?**

When different samples are combined in scRNA-seq analyses, both
biological and technical differences may exist between cells. Technical
differences can arise from preparing samples at different times,
processing them under different conditions, or using different
sequencing platforms. These unwanted technical variations are referred
to as batch effects. Batch effects may cause cells belonging to the same
cell type to cluster separately according to their sample or batch of
origin rather than their biological similarities.

As a result, certain clusters may consist predominantly of cells from
only one or a few samples, potentially leading to incorrect cell type
annotation or the identification of artificial cell populations.
However, sample-specific clustering does not necessarily indicate a
batch effect, as it may also reflect genuine biological differences.
These effects can influence clustering results, cell-type annotation,
and the interpretation of biological pathways.

There are several other ways to correct batch effects, and each has its
own strengths. Seurat’s CCA (canonical correlation analysis) integration
looks for biological signals shared across batches. It works well when
the batches contain similar cell types, but it can be slow on large
datasets and may sometimes remove real biological differences along with
the technical ones. Reciprocal PCA (RPCA), also available in Seurat, is
a faster and more conservative option. It is often chosen when the
batches do not share all of their cell types. Other methods such as
fastMNN pair up similar cells between batches as “mutual nearest
neighbors”. Deep learning tools like scVI are built for very large
datasets, but they need a Python environment.

In this tutorial, we chose Harmony. It works on the PCA space and
gradually pulls cells from different batches together while keeping
different cell types apart. It does not change the gene expression
values themselves. It only adjusts the low-dimensional space that is
later used for clustering and UMAP. Harmony is fast, uses little memory,
fits easily into a Seurat workflow and has performed well in independent
studies.

**See more at:**

- Korsunsky et al. (2019). Fast, sensitive and accurate integration of
  single-cell data with Harmony. *Nature Methods*, 16, 1289–1296.
  <https://doi.org/10.1038/s41592-019-0619-0>
- Stuart et al. (2019). Comprehensive integration of single-cell data.
  *Cell*, 177, 1888–1902.e21.
  <https://doi.org/10.1016/j.cell.2019.05.031>
- Haghverdi et al. (2018). Batch effects in single-cell RNA-sequencing
  data are corrected by matching mutual nearest neighbors. *Nature
  Biotechnology*, 36, 421–427. <https://doi.org/10.1038/nbt.4091>
- Lopez et al. (2018). Deep generative modeling for single-cell
  transcriptomics. *Nature Methods*, 15, 1053–1058.
  <https://doi.org/10.1038/s41592-018-0229-2>
- Tran et al. (2020). A benchmark of batch-effect correction methods for
  single-cell RNA sequencing data. *Genome Biology*, 21, 12.
  <https://doi.org/10.1186/s13059-019-1850-9>
- Luecken et al. (2022). Benchmarking atlas-level data integration in
  single-cell genomics. *Nature Methods*, 19, 41–50.
  <https://doi.org/10.1038/s41592-021-01336-8>

> “Havada bulut yok, bu ne dumandır” – *Yemen Türküsü*

**Why Do We Use Harmony?**

Harmony is a data integration method used in scRNA-seq analysis to
reduce unwanted technical differences between datasets, commonly known
as batch effects. These differences may occur when samples are collected
from different individuals, processed on different days, or sequenced
using different technologies. As a result, cells with similar biological
characteristics may appear in separate clusters because they belong to
different batches rather than because they represent different cell
types. Harmony solves this problem by working with low-dimensional cell
representations obtained from Principal Component Analysis (PCA).
Instead of directly modifying the original gene expression matrix,
Harmony adjusts the PCA embeddings to reduce batch-associated
differences. During this process, Harmony iteratively groups cells and
adjusts their positions to improve the integration of different batches
while preserving meaningful biological variation. The aim of Harmony is
not to combine all cells into a single cluster. Cells belonging to
different biological populations should remain distinguishable, while
cells with similar biological characteristics from different batches
should become more closely aligned (Korsunsky et al., 2019:
<https://doi.org/10.1038/s41592-019-0619-0>).

> “Imagine all the people, livin’ life in peace”
>
> \- John Lennon, *Imagine*

**Required package**

``` r
install.packages("harmony")
```

``` r
library(harmony)
```

**Running Harmony in R**

``` r
seurat_obj <- RunHarmony(object = seurat_obj, group.by.vars = "COL")
```

    Initializing centroids

``` r
seurat_obj <- RunUMAP(seurat_obj, reduction = "harmony", dims = 1:10,
                      reduction.name = "umap_harmony")
# compare UMAPs before and after Harmony
DimPlot(seurat_obj, reduction = "umap_pca", group.by = "COL", pt.size = 0.25) +
DimPlot(seurat_obj, reduction = "umap_harmony", group.by = "COL", pt.size = 0.25)
```

![](Road2torial_scRNA_files/figure-commonmark/unnamed-chunk-27-1.png)

**Why do we use COL instead of patient_tissue?**

In this analysis, COL (patient ID) was selected as the batch variable
instead of `patient_tissue` (sample ID), btw it’s called patient-wise
batch correction. This is because the aim is to reduce unwanted
differences between patients (aka: batch effect) while preserving the
biological differences between primary colorectal cancer (CRC) and liver
metastasis (LM). If `patient_tissue` were used, each patient-tissue
combination would be treated as a separate group, potentially removing
important biological differences between CRC and LM samples. Therefore,
COL is used to account for patient-related variation while minimizing
the risk of removing the biological signal of interest.

**Why Do We Run UMAP Again After Harmony?**

UMAP is performed again after Harmony because the original UMAP
visualization was generated using PCA embeddings that still contain
batch effects. Although Harmony corrects the low-dimensional
representations of cells, it does not automatically update the
previously generated UMAP coordinates.

KEY PARAMETERS:

- `object = seurat_obj`: Specifies the Seurat object to be harmonized.
- `group.by.vars = "COL"`: Specifies the metadata column containing the
  batch variable to be corrected. (“COL” can be changed with the
  metadata column name, according to data used in the analysis that is
  done.)
- `reduction = "harmony"`: It uses Harmony-corrected cell representation
  instead of PCA in UMAP calculation.
- `dims = 1:10`: Uses the first 10 Harmony dimensions for UMAP. (This
  number can be changed according to the dataset.)
- `reduction.name = "umap_harmony"`: Saves the UMAP created with Harmony
  results as a new name.

**Important notes:**

- Before running Harmony, the PCA must be calculated. In addition,
  Harmony does *not* directly correct the original RNA count matrix;
  Harmony corrects low-dimensional cell representations.
- After Harmony is applied, the Harmony UMAP & the original UMAP should
  be compared. A more homogeneous mixture of samples is expected with
  respect to the original UMAP as a result.

## 11. Clustering and UMAP Visualization

### Why Do We Cluster Cells?

A scRNA-seq dataset contains thousands of cells, but none of them comes
with a label. We don’t yet know which ones are tumor cells, T cells, or
fibroblasts, etc. Looking at each cell individually can only tell us so
much, since a single cell provides limited information. Only a small
fraction of its mRNA is captured, so many genes may read as zero even
when they’re actually expressed. A cell’s profile is also just a
snapshot, and it can shift with temporary states such as cell division
or stress.

Clustering helps us make sense of this by grouping cells with similar
expression profiles. The idea is simple:

- Cells of the same type share a core set of active genes, so they
  appear close together in the data.
- Within each group, random sampling noise from individual cells
  averages out, making the shared pattern easier to see.
- Transient programs, such as cell division or stress, behave a little
  differently. Because many cells share these programs, they don’t
  average out and can form clusters of their own.
- Each cluster is therefore a possible cell type or state that we can
  name in a later step.

In terms of clustering methods, we have many methods, such as
hierarchical clustering, k-means clustering, density-based clustering,
and graph-based clustering. In this tutorial, we use graph-based
clustering, which is the default method in Seurat and the most common
choice for single-cell data. Seurat performs this using a shared nearest
neighbor (SNN) modularity optimization approach. First, the k-nearest
neighbors (KNN) of each cell are found, which are the k cells most
similar to it. Then a shared nearest neighbor (SNN) graph is built, in
which two cells are connected more strongly when they share many of the
same neighbors. Finally, a modularity optimization algorithm (the
Louvain algorithm by default
<https://satijalab.org/seurat/reference/findclusters> & Blondel, V. D.,
Guillaume, J.-L., Lambiotte, R., & Lefebvre, E. (2008). Fast unfolding
of communities in large networks. *Journal of Statistical Mechanics:
Theory and Experiment*, 2008(10), P10008.
<https://doi.org/10.1088/1742-5468/2008/10/P10008>) divides this graph
into groups of cells that are densely connected to each other but only
loosely connected to the rest of the graph. These groups are the
clusters.

Clustering simplifies the data. Instead of tens of thousands of
individual cells, we end up with a manageable number of groups that we
can study, compare, and annotate more easily and reliably. Single-cell
data is naturally noisy, so a single cell on its own often does not give
a clear picture of what it is. When we group similar cells together, the
random differences between individual cells balance each other out, and
the main expression pattern shared by the group becomes clear. In other
words, the noise is pushed into the background and the real biological
signal comes forward. This is also why we annotate clusters instead of
individual cells in the cell type annotation step. However, this only
works well if each cluster contains a single cell type. If a cluster
mixes two different cell types, all of its cells will receive the same
label. This is why choosing an appropriate clustering resolution
matters.

``` r
seurat_obj <- FindNeighbors(seurat_obj, reduction = "harmony", dims = 1:10)
```

To group similar cells, we first need to know which cells are similar to
each other. This is what `FindNeighbors()` does. To decide how similar
two cells are, we could compare the expression of every gene in them.
However, this would mean comparing thousands of genes, and most of them
do not tell us much about the differences between cells. They mainly add
noise. In the PCA step, we already summarized these thousands of genes
into a small number of dimensions that capture the largest differences
between cells. `FindNeighbors()` compares cells using these dimensions
instead of the individual genes. Here we use the Harmony-corrected
dimensions (`reduction = "harmony"`), so that the comparison is less
influenced by the batch the cells came from. Only the first 19 of these
dimensions are used (`dims = 1:10`). Keep in mind that the number of
dimensions is not random. As we saw in the PCA step, the first 19
dimensions capture most of the variation in our data, and the ones after
them add little beyond noise. So whatever number of dimensions you
decide on at the PCA step, you should use the same number here.

The calculation flow has two steps:

**Step 1: k-nearest neighbors (KNN).** For every cell, the distance to
all other cells is calculated in the reduced space. Then the k closest
cells are selected as its neighbors. By default, k is 20
(`k.param = 20`). You can think of it as every cell choosing its 20 most
similar “friends”.

**Step 2: shared nearest neighbors (SNN).** The KNN result alone can be
misleading. Two cells can be close to each other just by chance. To make
the connections more reliable, Seurat checks how many neighbors two
cells have in common. This overlap is measured with the Jaccard index:

Jaccard index = (number of neighbors that the two cells share) / (number
of distinct neighbors of the two cells combined). It ranges from 0 (no
shared neighbors) to 1 (identical neighbor lists).

Two cells are connected more strongly when they share many of the same
neighbors, and weak connections are removed. The result is a network
(graph) in which every cell is a point and similar cells are connected
to each other. This graph is stored in the Seurat object and is used in
the next step. For details on how the connection strengths are
calculated, see the Seurat documentation for `FindNeighbors()`
(<https://satijalab.org/seurat/reference/findneighbors>).

``` r
seurat_obj <- FindClusters(seurat_obj, resolution = 1.0)
```

    Modularity Optimizer version 1.3.0 by Ludo Waltman and Nees Jan van Eck

    Number of nodes: 49084
    Number of edges: 1330295

    Running Louvain algorithm...
    Maximum modularity in 10 random starts: 0.8519
    Number of communities: 21
    Elapsed time: 7 seconds

`FindClusters()` divides the graph into clusters by maximizing a score
called modularity, which is high when cells within a group are much more
connected to each other than to the rest of the graph. By default,
Seurat uses the Louvain algorithm for this. The most important argument
is `resolution`, which controls the number of clusters. Higher values
give more and smaller clusters, and lower values give fewer and larger
clusters. There is no single correct resolution, so it should be
adjusted for your data by checking whether the resulting clusters make
biological sense. Each cell’s cluster number is stored in the metadata
column `seurat_clusters` and becomes the default identity of the cells.
For details on the algorithm, see the Seurat documentation for
`FindClusters()`
(<https://satijalab.org/seurat/reference/findclusters>).

If you ask yourself here, “How do I know which resolution gives the
optimal number of clusters?” We suggest moving on with 1.0 and if the
cell type assignment results are unsatisfactory you can always go back
to this step and try another resolution until the results satisfy you.
Tools such as the clustree R package (Zappia & Oshlack, 2018:
<https://doi.org/10.1093/gigascience/giy083>) can help you compare
several resolutions side by side.

> “Yes, there are two paths you can go by, but in the long run there’s
> still time to change the road you’re on”
>
> — Led Zeppelin, *Stairway to Heaven*

``` r
VlnPlot(seurat_obj,
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
        ncol = 3, pt.size = 0.0001)
```

![](Road2torial_scRNA_files/figure-commonmark/unnamed-chunk-30-1.png)

This line draws violin plots of the three quality metrics introduced in
the quality control step (`nFeature_RNA`, `nCount_RNA`, and
`percent.mt`), this time for each cluster separately. No argument in the
code asks for this. `VlnPlot()` groups cells by their active identity by
default, and `FindClusters()` has set this identity to the cluster
numbers. This lets us check whether a cluster is made of low-quality
cells instead of a real cell type. For example, a cluster with much
lower `nFeature_RNA` or much higher `percent.mt` than the others may
consist of damaged cells. `ncol = 3` places the three plots side by
side, and the very small `pt.size` makes the dots smaller so the shape
of each distribution is easier to see.

``` r
plot01 <- FeatureScatter(seurat_obj, feature1 = "nCount_RNA", feature2 = "percent.mt") +
  theme(legend.position="none")
plot02 <- FeatureScatter(seurat_obj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") + theme(legend.position="none")
plot01 + plot02
```

![](Road2torial_scRNA_files/figure-commonmark/unnamed-chunk-31-1.png)

These lines draw two scatter plots in which each dot is one cell. The
number above each plot is the correlation between the two metrics.

- The first plot compares total RNA counts with mitochondrial
  percentage. Healthy cells usually have high counts and low
  mitochondrial percentage. Cells with low counts and high mitochondrial
  percentage are likely damaged.
- The second plot compares total RNA counts with the number of detected
  genes. These two should increase together, so the dots normally form a
  clear diagonal line. Cells far from this line may be low-quality cells
  or doublets.

> “I can’t use it anymore It’s getting dark, too dark to see. Feels like
> I’m knockin’ on Heaven’s door”
>
> – Bob Dylan, *Knockin’ on Heaven’s Door*

``` r
table(seurat_obj$patient_tissue)   # patient_tissue was created in Section 4.1
```

    COL07_CRC  COL07_LM COL12_CRC  COL12_LM COL16_CRC  COL16_LM 
        13353     11704      9175      2586      4912      7354 

Every cell in the Seurat object comes with extra information stored in a
table called metadata. In this dataset, the metadata already tells us
which patient each cell came from (the `COL` column, with the values
`COL07`, `COL12`, and `COL16`) and which type of tissue it was taken
from (the `type` column, with the values `CRC` for the primary
colorectal tumor and `LM` for liver metastasis). For example, a cell
from patient COL07 taken from a liver metastasis gets the label
`COL07_LM`. This label was created in Section 4.1, because scDblFinder
needs it as the sample column, and it is stored in the metadata column
patient_tissue. Now we can color the cells by patient and tissue
together in a single plot.

``` r
p1 <-DimPlot(seurat_obj, reduction = "umap_harmony", label=TRUE, pt.size = 0.25, group.by = "type")
p2<-DimPlot(seurat_obj, reduction = "umap_harmony", label=TRUE, pt.size = 0.25, group.by = "COL")
p3<-DimPlot(seurat_obj, reduction = "umap_harmony", label=TRUE, pt.size = 0.25, group.by = "patient_tissue")
p4<-DimPlot(seurat_obj, reduction = "umap_harmony", label=TRUE, pt.size = 0.25)
p1+p2+p3+p4
```

![](Road2torial_scRNA_files/figure-commonmark/unnamed-chunk-33-1.png)

These lines draw four UMAP plots of the same cells, each colored
according to different information. `group.by` decides which metadata
column is used for coloring. p1 colors the cells by tissue type, p2 by
patient, and p3 by the combined patient and tissue label. p4 has no
`group.by`, so the cells are colored by their active identity, which is
the clusters assigned by `FindClusters()`. The last line places the four
plots next to each other so they can be compared. For example, if cells
cluster by patient rather than by cell type, this can point to a batch
effect.

## 12. Cell Type Annotation

### 12.1 Reference-Based Annotation (HPCA & Monaco)

After clustering, every cell now belongs to a cluster (e.g., 0, 1, or
2). However, these numbers do not carry any biological meaning- well,
not yet. Cell type annotation is the step where we assign each cluster a
cell type, e.g., “T cells” or “Epithelial cells”. However, that does not
necessarily mean that each cell type must be assigned to a single
cluster. Sometimes the same cell type is assigned to more than one
cluster. For example, in our data, clusters 0, 1, 2, 3, 9, 10, 11 and 19
are all labeled as `T_cells`. This is not a mistake. Clustering divides
cells into groups based on differences in their gene expression, and
these differences are not always differences in cell type. T cells, for
example, include several subtypes, such as CD4+ helper T cells, CD8+
cytotoxic T cells, and regulatory T cells. They can also be in different
states, such as resting, activated, or dividing. Each of these groups
expresses a slightly different set of genes, so clustering can separate
them into different clusters. The `label.main` labels, on the other
hand, are broad categories, so all of these clusters receive the same
`T_cells` label. To see how these clusters differ, we can look at the
more detailed `label.fine` labels, which separate T cells into their
subtypes.

There are a few cell type annotation methods, such as marker gene-based
(manual) and reference-based (automatic) annotations. Marker gene-based
annotation relies on genes that are known from the literature to be
expressed mainly in one cell type. For example, `CD3D` is expressed in T
cells and `EPCAM` in epithelial cells. If the cells of a cluster express
such a marker strongly, we can assume they belong to that cell type. A
quick way to check this is with `DotPlot()`, which shows for each
cluster how many cells express a given gene and how strongly. Another
way is `FeaturePlot()`, which colors the cells on the UMAP by the
expression of a gene. A careful marker-based annotation requires a
detailed literature search for each cell type, which is beyond the scope
of this tutorial. However, these plots are useful for a rough check of
the clusters. In this tutorial, we use a reference-based annotation
approach, which relies on two packages working together. The first one
is celldex (<https://bioconductor.org/packages/celldex>), which provides
a collection of reference datasets. Each reference contains the
expression profiles of cell types that were already identified and
labeled by experts, such as the Human Primary Cell Atlas (HPCA) or the
Monaco immune data reference. However, note that celldex does not
annotate anything by itself. It only provides the “answer key” that we
compare our data against. The second package is SingleR (Aran et al.,
2019: <https://doi.org/10.1038/s41590-018-0276-y>), which does the
actual annotation. It compares the gene expression of our cells with the
chosen reference and measures how similar each cluster is to every cell
type in the reference using correlation of gene expression. The cell
type with the highest similarity score is then assigned as the label of
that cluster. Reference-based annotation can only assign cell types that
are present in the reference. Cells that are missing from it, such as
tumor cells, still receive the closest matching label. For this reason,
the labels should be checked with known marker genes. We return to this
point in Section 13, where malignant cells are separated from normal
epithelial cells.

> “Maybe you and I will not believe in the things we find behind the
> door”
>
> \- Oasis, *Stand by Me*

#### What Is a Cell Type Reference Atlas?

Cell type reference atlases are built by measuring the gene expression
of cells whose identity is already known. They provide a collection of
reference expression datasets with curated cell type labels, for use in
procedures like automated annotation of single-cell data or
deconvolution of bulk RNA-seq (see more at
<https://cibersortx.stanford.edu/>). In celldex, there are multiple cell
atlases such as BlueprintEncodeData, DatabaseImmuneCellExpressionData,
HumanPrimaryCellAtlasData, ImmGenData, MonacoImmuneData that are built
from purified cell populations.

``` r
library(SingleR)
library(celldex)
refHPCA <- HumanPrimaryCellAtlasData()
```

This code line downloads the Human Primary Cell Atlas (HPCA) (Mabbott et
al., 2013: <https://doi.org/10.1186/1471-2164-14-632>) reference from
the celldex package. HPCA contains the expression profiles of many
purified human cell types such as immune, epithelial, stromal, and
endothelial cells. Because it covers many different tissues, it is a
good general reference in most cases.

``` r
sce <- GetAssayData(object = seurat_obj, assay = "RNA", layer = "data")
```

Here we take the normalized expression values out of the Seurat object.
The result is a matrix where rows are genes and columns are cells. We
use the “data” layer because SingleR needs normalized, log-transformed
values instead of raw counts.

``` r
prediction_HPCA_main <- SingleR(test=sce, ref=refHPCA, clusters=Idents(seurat_obj), labels=refHPCA$label.main)
prediction_HPCA_fine <- SingleR(test=sce, ref=refHPCA, clusters=Idents(seurat_obj), labels=refHPCA$label.fine)
```

These lines run the annotation. Each argument has a specific role.

- `test` is our own expression matrix, the data we want to annotate.
- `ref` is the reference dataset with known cell types, in this case, we
  choose HPCA as mentioned above. There are other atlases for different
  cases.
- `clusters` gives SingleR our cluster identities. With this argument,
  SingleR annotates each cluster as a whole by pooling its cells
  together, instead of labeling every single cell. This is faster and
  gives less noisy results.
- `labels` tells SingleR which label column of the reference to use.
  Here we use `label.main`, which contains broad cell type names such as
  “T_cells” and `label.fine`, which contains finer cell type names such
  as “T_cell:CD4+\_central_memory”.

``` r
seurat_obj$HPCA_main <- prediction_HPCA_main$labels[Idents(seurat_obj)]
seurat_obj$HPCA_fine <- prediction_HPCA_fine$labels[Idents(seurat_obj)]
```

SingleR returns one prediction per cluster. These two lines transfer the
label of each cluster to every cell inside that cluster. The labels are
stored as new metadata columns called `HPCA_main` and `HPCA_fine`, so we
can use them later for plotting and analysis.

``` r
DimPlot(seurat_obj, reduction = "umap_harmony", group.by = "HPCA_main", label= TRUE, pt.size= 0.5) + NoLegend()
```

![](Road2torial_scRNA_files/figure-commonmark/unnamed-chunk-38-1.png)

``` r
DimPlot(seurat_obj, reduction = "umap_harmony", group.by = "HPCA_fine", label= TRUE, pt.size= 0.5) + NoLegend()
```

![](Road2torial_scRNA_files/figure-commonmark/unnamed-chunk-38-2.png)

These lines draw the UMAP plot and color the cells by their predicted
cell type. Each dot on the plot is one cell.

- `group.by` chooses the metadata column used for coloring.
- `label = TRUE` writes the cell type names directly on the plot, on the
  clusters.
- `pt.size` sets the size of the dots, you might want to enlarge or
  reduce the point size for your own convenience.
- `NoLegend()` removes the side legend, since the names are already
  written on the plot.

``` r
DimPlot(seurat_obj, reduction = "umap_harmony", group.by = "seurat_clusters")
```

![](Road2torial_scRNA_files/figure-commonmark/unnamed-chunk-39-1.png)

``` r
p1 <- DimPlot(seurat_obj, reduction = "umap_harmony", group.by = "seurat_clusters", label = TRUE)
p1
```

![](Road2torial_scRNA_files/figure-commonmark/unnamed-chunk-39-2.png)

These lines draw the same UMAP, but now colored by the original cluster
numbers. The second version writes the cluster numbers on the plot and
stores it in p1, which is then displayed. Comparing this plot with the
annotated ones shows which cluster number corresponds to which cell
type.

**Manuel Correction of 20th cluster**

``` r
# Relabel cluster 20 as fibroblasts
seurat_obj$HPCA_main[seurat_obj$seurat_clusters == "20"] <- "Fibroblasts"
```

SingleR labeled cluster 20 as Smooth_muscle_cells. Smooth muscle cells
and fibroblasts are both stromal (mesenchymal) cells, and they share
many genes. In tumors, some fibroblasts, called myofibroblasts, also
express smooth muscle genes such as ACTA2 (α-SMA). Because of this,
SingleR can label a fibroblast cluster as smooth muscle cells.
Fibroblasts is a broader and more general stromal label. So for this
cluster it is a safer and more accurate choice than a narrow label that
may be wrong. For this reason, we change the label of cluster 20 to
Fibroblasts.

`seurat_obj$seurat_clusters == "20"` selects the cells in cluster 20.

`seurat_obj$HPCA_main[...] <- "Fibroblasts"` changes the `HPCA_main`
label of only these cells. The labels of all other clusters stay the
same.

**Note**: This correction is based on our data and our results. In your
data, cluster 20 may be a completely different cell type. Cluster
numbers can also change if you use a different number of PCs or a
different resolution. So do not copy this line directly. Check your own
labels with known marker genes (for example, with `DotPlot()` or
`FeaturePlot()`, as described at the start of Section 12.1). For stromal
clusters, you can compare fibroblast markers such as DCN and LUM with
smooth muscle markers such as MYH11 and DES. Change a label only when
the markers clearly support the change. When you are not sure, a broader
label is usually safer than a narrow one that may be wrong.

``` r
saveRDS(seurat_obj, file = "seurat_with_celltypes.rds") # for inferCNV use
```

**Remark:** If you are working with cancer data, save the object at this
point. It will be needed for the InferCNV analysis, which is covered
later in this tutorial.

> “Save tonight, and fight the break of dawn. Come tomorrow, tomorrow
> I’ll be gone”
>
> \- Eagle-Eye Cherry, *Save Tonight*

### 12.2 Immune Cell Annotation

The Monaco reference (MonacoImmuneData) (Monaco et al., 2019:
<https://doi.org/10.1016/j.celrep.2019.01.041>) is an immune-specific
reference built from purified human immune cell populations. Because it
focuses only on immune cells, it can separate them into detailed
subtypes, such as naive and memory T cells or different monocyte groups,
at much higher resolution than a general reference like HPCA. However,
Monaco only knows immune cell types. Whatever the cell types in our
dataset actually are, SingleR can only choose a label from the cell
types that exist in its reference. This means that non-immune clusters,
such as tumor, epithelial, or stromal cells, will still receive an
immune label, simply because it is the closest match available. These
labels can therefore be misleading if they are read without care. For
this reason, the Monaco annotation should only be interpreted for
datasets that feature only immune cell types or for clusters that were
already identified as immune cells with the general HPCA annotation.

``` r
refMonaco <- MonacoImmuneData()
```

Using similar logic, the Monaco Immune Cell Atlas is downloaded from
celldex.

``` r
sce <- GetAssayData(object = seurat_obj, assay = "RNA", layer = "data")
```

Here we take the normalized expression values out of the Seurat object,
same as HPCA. The result is a matrix where rows are genes and columns
are cells. We use the “data” layer because SingleR needs normalized,
log-transformed values instead of raw counts.

``` r
prediction_Monaco_fine <- SingleR(test=sce, ref=refMonaco, clusters=Idents(seurat_obj), labels=refMonaco$label.fine)
prediction_Monaco_main <- SingleR(test=sce, ref=refMonaco, clusters=Idents(seurat_obj), labels=refMonaco$label.main)
```

Similar to the HPCA workflow, these lines with SingleR compare the
reference atlas and our data both in broad immune cell annotation and in
fine immune cell annotation. You might be wondering if it’s just
assigning immune cells, isn’t that fine annotation anyway? But if we
have to answer, we could say no. The difference between HPCA and
MonacoImmuneData is that MonacoImmuneData always annotates immune cells
even if it’s wrong; thus, you must be careful. You must use it if and
only if your clusters are immune cell based.

``` r
seurat_obj$Monaco_main <- prediction_Monaco_main$labels[Idents(seurat_obj)]
seurat_obj$Monaco_fine <- prediction_Monaco_fine$labels[Idents(seurat_obj)]
```

Again, SingleR works at the cluster level. For each cluster, it
calculates a score against every cell type in the reference, and the
label we get is the one with the highest score. These two lines transfer
the label of each cluster to every cell inside that cluster. The labels
are stored as new metadata columns called `Monaco_main` and
`Monaco_fine` so we can use them later for plotting and analysis.

``` r
DimPlot(seurat_obj, reduction = "umap_harmony", group.by = "Monaco_main", label = TRUE, pt.size = 0.5) + NoLegend()
```

![](Road2torial_scRNA_files/figure-commonmark/unnamed-chunk-46-1.png)

``` r
DimPlot(seurat_obj, reduction = "umap_harmony", group.by = "Monaco_fine", label = TRUE, pt.size = 0.5) + NoLegend()
```

![](Road2torial_scRNA_files/figure-commonmark/unnamed-chunk-46-2.png)

## 13. Identifying Malignant Cells with InferCNV (Optional)

> [!NOTE]
>
> ### Optional section
>
> InferCNV is recommended when you work with cancer data, because it
> helps separate malignant cells from normal cells of the same lineage.
> If your data do not come from a tumor, you can skip this section. In
> this tutorial, we ran it, and its results are shown below.

Most human cancers are carcinomas, which means they arise from
epithelial cells. Epithelial cells line the surfaces of organs and body
cavities, such as the inner wall of the colon. Colorectal cancer is also
a carcinoma, and it develops from the epithelial cells of the colon.
Other cancer types exist as well. Leukemias and lymphomas arise from
blood and immune cells, and sarcomas arise from connective tissue, but
these are much less common.

During the transformation into a cancer cell, epithelial cells often
gain large changes in their DNA. Whole chromosomes or large chromosomal
segments can be gained, resulting in extra copies, or lost, resulting in
a reduced copy number (see also: Pino, M. S., & Chung, D. C. (2010). The
chromosomal instability pathway in colon cancer. *Gastroenterology*,
138(6), 2059–2072. <https://doi.org/10.1053/j.gastro.2009.12.065>).

Some cells gain extra copies of a region of their DNA (copy number
gain), and others lose copies of a region (copy number loss). When a
cell has more copies of a region, the genes located there tend to be
expressed at higher levels. When it has fewer copies, they tend to be
expressed at lower levels. However, the expression of a single gene can
change for many other reasons, such as normal gene regulation or
technical noise in the measurement. So a higher or lower expression in
one gene alone does not tell us whether there is a CNV. A CNV works
differently. It changes the number of copies of a whole region of a
chromosome, and this region usually contains many genes. When a region
has extra copies, the genes inside it are transcribed more, and their
expression goes up together. When a copy is lost, their expression goes
down together. This is known as the copy number dosage effect. So
instead of looking at genes one by one, we sort the genes by their
position on the chromosome and look at neighboring genes as a group. If
a long stretch of neighboring genes shows higher or lower expression
than in normal cells, this pattern is very unlikely to come from
regulation alone. It is a strong sign of a CNV.

The figure below walks through this idea step by step on simulated data.

<img src="images/infercnv_logic.png"
data-fig-alt="Four panels showing how inferCNV turns noisy expression data into a heatmap of copy number gains and losses."
alt="The logic of inferCNV in four steps. Simulated data for illustration." />

The first two panels show why single genes are not enough. Even after we
subtract the reference average, the values are too noisy to read.
Averaging over neighboring genes is what turns them into clear blocks of
red (gains) and blue (losses). Panel 4 has the same layout as the
heatmap inferCNV creates, so you can use it as a guide when we look at
our own results. Also notice the epithelial rows at the bottom that stay
pale. Not every epithelial cell in a tumor sample is a cancer cell, and
we will use this later to label the cancer cells. Why we use immune
cells as the reference is explained in the next section.

This is important because a tumor sample does not only contain cancer
cells. During surgery for the removal of the tumor, it is removed
together with a margin of the surrounding healthy tissue to make sure
that no cancer cells are left behind. As a result, the sample also
contains normal cells, including normal epithelial cells mixed with the
malignant ones. The two can look very similar in terms of gene
expression, so an automatic cell type annotation would call both of them
“Epithelial cells”. CNV analysis helps us separate the malignant
epithelial cells from the normal ones. Immune cells in the tumor, on the
other hand, are recruited from the body and are not part of the cancer,
so they are not expected to carry tumor CNVs. This makes them a good
normal reference.

See more;

- inferCNV wiki, Running InferCNV:
  <https://github.com/broadinstitute/inferCNV/wiki/Running>

- InferCNV - inferCNV wiki, Interpreting the figure:
  <https://github.com/broadinstitute/inferCNV/wiki/Interpreting-the-figure>

### 13.1 What Is InferCNV?

inferCNV is an R package that estimates copy number variations (CNVs)
from scRNA-seq data (<https://github.com/broadinstitute/inferCNV>; the
approach was first applied to tumors by Tirosh et al., 2016:
<https://doi.org/10.1126/science.aad0501>). When a region of a
chromosome is gained, the genes in that region exist in more copies, so
they tend to be expressed at higher levels. When a region is lost, the
genes in that region tend to be expressed at lower levels. inferCNV uses
this to find CNVs. It needs a group of reference cells, which are cells
assumed to have a normal (diploid) genome, meaning they carry the usual
two copies of each chromosome and no copy number changes. The average
expression of each gene in these cells is used as the baseline. inferCNV
first orders all genes by their position on the chromosomes. It then
compares the expression of each gene in each cell with its baseline
expression in the reference cells. Because the expression of a single
gene can vary for many reasons, inferCNV averages these differences over
many neighboring genes. If a whole region of neighboring genes is
expressed consistently higher than in the reference cells, it is shown
as a gain. If it is expressed consistently lower, it is shown as a loss.
The result is a heatmap where each row is a cell, and each column is a
gene, ordered by its position on the genome.

inferCNV needs three inputs:

- the raw count matrix,
- an annotation file that tells which cell belongs to which cell type,
- a gene order file that tells the chromosome and position of each gene.

which we’ll extract from our Seurat object.

> “Take these broken wings and learn to fly”
>
> \- The Beatles, *Blackbird*

### 13.2 Preparing and Running InferCNV

Similar to previous workflows, there are some R packages we must install
and run before we proceed. Most of these packages can be installed
directly from R. There are two exceptions, JAGS and Python, which are
separate programs and must be installed on the computer first.

JAGS is needed by rjags, which inferCNV uses for one of its statistical
steps. You can download it from the JAGS project page:
<https://sourceforge.net/projects/mcmc-jags/>. Python is also needed
because inferCNV depends on an R package called argparse. This package
does not do the work itself in R. Instead, it passes the task to the
argparse module of Python, so it only works if Python is available on
the computer. Python 3 can be downloaded from
<https://www.python.org/downloads/>. Note that Python must be installed
separately and not through Anaconda. Anaconda does not add Python to the
system PATH by default, so R often cannot detect it, and inferCNV fails
to load. During installation, make sure to tick the “Add python.exe to
PATH” box.

**rjags** connects R to JAGS, a separate program for Bayesian
statistics. We do not use it directly, but inferCNV needs it in the
background for one of its statistical steps. Without JAGS installed on
the computer, inferCNV will not run.

**infercnv** is the package that performs the CNV analysis. It takes the
expression matrix, the gene positions, and the reference cells, and
estimates which regions of the genome are gained or lost in each cell.

**Seurat** is the main toolkit we use throughout this tutorial to store,
process, and visualize single-cell data.

**Matrix** lets R work with sparse matrices. In single-cell data, most
values are zero, because each cell expresses only a fraction of all
genes. A sparse matrix stores only the non-zero values, which saves a
lot of memory.

**presto** provides a very fast version of the Wilcoxon test (Korsunsky
et al., 2019: <https://doi.org/10.1101/653253>). When it is installed,
Seurat uses it automatically while finding marker genes, which makes
this step much faster on large datasets.

You can install these packages with the code below:

``` r
install.packages("rjags")
BiocManager::install("infercnv")
```

``` r
library(rjags)
library(infercnv)
library(Seurat)
library(Matrix)
```

``` r
seurat_obj$cell_type_refined <- seurat_obj$HPCA_main
```

This line copies the HPCA main annotation into a new metadata column
called `cell_type`. inferCNV will use these labels to know which cells
are reference (healthy) cells and which cells should be tested.

``` r
# REMOVE invalid cells FIRST from Seurat object
seurat_obj <- subset(seurat_obj, subset = !is.na(cell_type_refined) & cell_type_refined != "")
```

This line removes cells that have no cell type label (empty or `NA`).
inferCNV needs a label for every cell, so cells without one would cause
an error.

``` r
# NOW build metadata AFTER subsetting
metadata <- data.frame(
  cell_id = colnames(seurat_obj),
  cell_type = seurat_obj$cell_type_refined,
  stringsAsFactors = FALSE
)
metadata$cell_type <- factor(metadata$cell_type)
```

Here we create a simple table with two columns. The first column is the
cell barcode (the unique name of each cell) and the second column is its
cell type. We build this table after subsetting so that it only contains
the cells that are still in the object. The last line turns the cell
type column into a factor, which is R’s format for categories.

``` r
rawcounts <- GetAssayData(seurat_obj, assay = "RNA", layer = "counts")
# ensure matrix compatibility
colnames(rawcounts) <- colnames(seurat_obj)
rownames(rawcounts) <- rownames(seurat_obj)
```

inferCNV works with raw counts, not with normalized data, because it
performs its own normalization. The first line takes the raw count
matrix from the object. The next two lines make sure that the cell names
(columns) and gene names (rows) of the matrix are exactly the same as in
your seurat_obj.

``` r
# CRITICAL CHECK (must pass TRUE)
stopifnot(all(colnames(rawcounts) == metadata$cell_id))
```

This line is a safety check. It confirms that the cells in the count
matrix are in the same order as the cells in the annotation table. If
they do not match, the script stops with an error instead of continuing
with wrong labels.

``` r
write.table(metadata[, c("cell_id","cell_type")],
            "cell_metadata.txt",
            sep = "\t",
            quote = FALSE,
            row.names = FALSE,
            col.names = FALSE)
```

inferCNV reads the cell annotations from a text file, not from R
directly. This line saves the table as a tab-separated file with no
header and no quotes, which is the format inferCNV expects (ps: it’s in
your working directory).

``` r
ref_group_names <- c(
  "T_cells",
  "B_cell",
  "NK_cell",
  "Monocyte",
  "Macrophage",
  "Fibroblasts",
  "Chondrocytes")
```

To find CNVs, inferCNV needs a group of reference cells that we know are
not cancerous. Their expression serves as the baseline, and every other
cell is compared against it. Ideally, this would be healthy epithelial
cells, but after filtering, our dataset only contains tumor (CRC) and
liver metastasis (LM) samples. To our understanding, the second-best
option is to use immune cells and stromal cells (Fibroblasts and
Chondrocytes) instead. The immune cells in our samples are not cancer
cells. Colorectal cancer starts in the epithelial cells of the colon,
and the CNVs we are looking for build up in these cells as they become
malignant. Immune cells come from a different lineage. They develop in
the bone marrow and enter the tumor later from the bloodstream. Since
they do not descend from the cancer cells, they do not carry the tumor’s
CNVs, which makes them a safe reference. Be careful that the name of the
cells must be written exactly as they appear in the `cell_type` column.

``` r
# IMPORTANT: verify match
stopifnot(all(ref_group_names %in% unique(seurat_obj$cell_type_refined)))
```

This check confirms that every reference group name actually exists in
the data. A single typo would otherwise cause inferCNV to fail later.

``` r
library(org.Hs.eg.db)
library(AnnotationDbi)
```

Before running the CNV analysis, we need to know where each gene is
located on the chromosomes. Our data only gives us gene names, so we use
two Bioconductor packages to look up this information.

**org.Hs.eg.db** is a database of human gene identifiers. The same gene
can be written in different ways, for example, as a gene symbol (like
TP53) or as an Ensembl ID (like ENSG00000141510). This package lets us
translate between these identifiers.

**AnnotationDbi** does not hold any data itself. It provides functions,
such as mapIds() and select(), that we use to ask org.Hs.eg.db for the
information we need.

To download, please run the line,

``` r
BiocManager::install(c("org.Hs.eg.db", "AnnotationDbi"))
```

``` r
genes <- rownames(seurat_obj)
```

This line takes the list of all gene names in our data for further use.

``` r
chromosomes <- mapIds(org.Hs.eg.db,
                      keys = genes,
                      column = "CHR",
                      keytype = "SYMBOL",
                      multiVals = "first")
start_pos <- mapIds(org.Hs.eg.db,
                    keys = genes,
                    column = "CHRLOC",
                    keytype = "SYMBOL",
                    multiVals = "first")
end_pos <- mapIds(org.Hs.eg.db,
                  keys = genes,
                  column = "CHRLOCEND",
                  keytype = "SYMBOL",
                  multiVals = "first")
```

These three lines look up each gene in the database. The first one
returns the chromosome of each gene, the second one returns its start
position, and the third one returns its end position.

- `keys` is the list of genes we search for.
- `keytype = "SYMBOL"` tells the database that our genes are written as
  gene symbols (e.g., TP53).
- `column` is the information we want to get back.
- `multiVals = "first"` means that if a gene has more than one result,
  only the first one is kept.

``` r
gene_order_df <- data.frame(
  gene  = genes,
  chrom = paste0("chr", chromosomes),
  start = abs(as.numeric(start_pos)),
  end   = abs(as.numeric(end_pos))
)
```

inferCNV looks for CNVs by checking whether genes that sit next to each
other on a chromosome show higher or lower expression together. For
this, it needs to know where each gene is located. This code builds that
information as a table with one row per gene. The columns are filled as
follows:

`chrom = paste0("chr", chromosomes)` stores the chromosome each gene is
on. The database gives only the chromosome number (for example, `7`),
and `paste0()` joins the text “chr” to it (for example, `chr7`), which
is the standard way chromosome names are written.

`start = abs(as.numeric(start_pos))` stores the position on the
chromosome where the gene begins. `as.numeric()` makes sure the position
is stored as a number and not as text. DNA has two strands, and a gene
can be located on either of them. The database marks genes on the
reverse strand with a minus sign in front of their position, but the
location itself is the same. inferCNV only needs the location, so
`abs()` removes the minus sign.

`end = abs(as.numeric(end_pos))` does the same for the position where
the gene ends.

``` r
gene_order_df <- gene_order_df[complete.cases(gene_order_df), ]
```

Some genes could not be found in the database and have missing values.
This line removes them, since inferCNV cannot place a gene without a
known position.

``` r
write.table(gene_order_df,
            "gene_order.txt",
            sep = "\t",
            quote = FALSE,
            row.names = FALSE,
            col.names = FALSE)
```

This command writes the gene order file. The gene order table is saved
as a tab-separated text file in the format inferCNV expects. It combines
what we have arranged so far.

``` r
infercnv_obj <- CreateInfercnvObject(
  raw_counts_matrix = rawcounts,
  annotations_file  = "cell_metadata.txt",
  delim             = "\t",
  gene_order_file   = "gene_order.txt",
  ref_group_names   = ref_group_names
)
```

This part here is where everything we’ve done so far comes together.
This function collects all inputs into a single inferCNV object (similar
logic to a Seurat object).

- `raw_counts_matrix` is the raw count matrix.
- `annotations_file` is the cell type file we wrote.
- `delim = "\t"` tells inferCNV that the files are tab-separated.
- `gene_order_file` is the gene position file we wrote.
- `ref_group_names` tells inferCNV which cell types are the normal
  reference.

**Important Remark:** At this point, the infercnv_obj contains
everything needed to run the inferCNV analysis. This step can take
several hours and uses a large amount of memory (RAM) depending on the
computer you use, so it is a good idea to prepare your computer before
starting it.

If you are using macOS, R sets a default upper limit on how much memory
it is allowed to use. This protects the system, but it can stop large
analyses with the error “vector memory exhausted (limit reached?)”. You
can raise this limit for the current session with the following command:

``` r
mem.maxVSize(61000)
```

    [1] 61000

This command does not add extra RAM to your computer. It only allows R
to use more of the memory that is already available as free storage. If
the analysis needs more memory than your computer physically has, macOS
will start using the disk as temporary memory, which makes the analysis
much slower.

If you are using Windows, this step is not needed. Since R version 4.2,
R on Windows can already use all available memory by default. The older
`memory.limit()` command that you may see in other tutorials no longer
has any effect.

Finally, make sure your computer or workstation is plugged in and won’t
go to sleep or shut down during the analysis. If the session is
interrupted, you have to run the command again, but don’t worry,
inferCNV saves its intermediate results in out_dir and continues from
the last completed step.

``` r
# RUN INFERCNV
infercnv_obj <- infercnv::run(
  infercnv_obj,
  cutoff            = 0.1,
  out_dir           = "InferCNV_output_crc_reference_celltypes",
  cluster_by_groups = TRUE,
  denoise           = TRUE,
  HMM               = FALSE,
  num_threads       = 10,
  analysis_mode     = "samples")
```

This line runs the full CNV analysis. It can take a long time depending
on the number of cells your dataset has thus in the meantime you can
take a look at our *culture picks*✨

- `cutoff` removes genes with very low average expression, because they
  add mostly noise. For 10x data and other droplet-based methods, where
  the count matrix is sparser, a value of 0.1 generally works well. For
  Smart-seq2 data, a value of 1 is recommended. (See more at inferCNV
  [documentation](https://github.com/broadinstitute/inferCNV/wiki))
- `out_dir` is the folder where all results and heatmaps are saved. This
  command will create a folder named
  “InferCNV_output_crc_reference_celltypes” so you don’t have to create
  it beforehand.
- `cluster_by_groups = TRUE` clusters the cells separately within each
  group defined in the annotation file, so cells of the same type stay
  together in the heatmap.
- `denoise = TRUE` reduces background noise so that real CNV signals
  stand out more clearly.
- `HMM = FALSE` skips the HMM step, which would predict discrete CNV
  states (such as loss, neutral or gain) for each region. Tumors often
  contain subclones, which are groups of tumor cells that share their
  own CNV pattern. In subcluster mode, inferCNV first splits the tumor
  cells into these groups, and the HMM then predicts CNV states for each
  subcluster instead of the whole sample. Subclones can still be seen in
  the heatmap as blocks of cells with similar patterns, but without the
  HMM we do not get CNV states for them. This step is optional and slow,
  so it is turned off here.
- `num_threads` sets how many CPU cores are used to speed up the
  analysis. Note that you should adjust this value according to your own
  computer.
- `analysis_mode = "samples"` treats all cells of the same type within a
  sample as one group. This is the fastest option and is used here.
  Alternatively, `analysis_mode = "subclusters"` divides the cells into
  smaller groups with similar CNV patterns. This can be useful when a
  tumor contains subpopulations with different CNVs.

<img src="images/infercnv_heatmap.png"
data-fig-alt="Final inferCNV heatmap of the tutorial data"
alt="Final inferCNV heatmap from our run (infercnv.png in out_dir)" />

> “Let it happen, let it happen”
>
> \- Tame Impala, *Let It Happen*

### 13.3 Statistical Analysis of CNV Results

``` r
library(Seurat)
library(ggplot2)
library(dplyr)
```

``` r
base_dir <- "InferCNV_output_crc_reference_celltypes"
infer_file <- file.path(base_dir, "run.final.infercnv_obj")
```

``` r
infer_obj <- readRDS(infer_file) #Read inferCNV object

if (!is.null(infer_obj@expr.data)) {
  mat <- as.matrix(infer_obj@expr.data)
} else {
  stop("infer_obj@expr.data not found. The slot name may be different. Check slotNames(infer_obj).")
} # expr matrix extraction (genes x cells)
```

The CNV values are stored inside the object in a slot called
`expr.data`. This is a matrix where rows are genes and columns are
cells. The code takes this matrix if it exists, and stops with an
explanatory message if it does not.

``` r
# cell based CNV scores
# baseline = 1: inferCNV generally normalizes around 1
baseline <- 1
centered <- mat - baseline
```

In the final inferCNV output, values are centered around 1. A value of 1
means no change compared to the reference cells. Values above 1 suggest
a gain, and values below 1 suggest a loss. Subtracting 1 shifts the
baseline to 0, so the result directly shows how far each value is from
normal.

``` r
all_scores <- data.frame(
  cell = colnames(mat),
  cnv_mean_abs = colMeans(abs(centered), na.rm = TRUE),
  cnv_rms      = sqrt(colMeans(centered^2, na.rm = TRUE)),
  stringsAsFactors = FALSE
)
```

This table gives each cell two scores that summarize how much CNV signal
it has across all genes. It takes the average distance from normal and
makes gains and losses both count as positive changes, so they do not
cancel each other out. Root mean square is similar, but it weights large
changes more heavily. A healthy cell should have scores close to 0. A
cell with many CNVs (malignant) will have higher scores.

``` r
stopifnot(nrow(all_scores) > 0)
head(all_scores)
```

                                                     cell cnv_mean_abs     cnv_rms
    AAACCTGAGAAACCTA_COL07_CRC AAACCTGAGAAACCTA_COL07_CRC  0.005242203 0.017505962
    AAACCTGAGACAATAC_COL07_CRC AAACCTGAGACAATAC_COL07_CRC  0.001257519 0.006105181
    AAACCTGAGCAGATCG_COL07_CRC AAACCTGAGCAGATCG_COL07_CRC  0.018683259 0.034688803
    AAACCTGAGGACATTA_COL07_CRC AAACCTGAGGACATTA_COL07_CRC  0.007363469 0.018173031
    AAACCTGAGGATGGTC_COL07_CRC AAACCTGAGGATGGTC_COL07_CRC  0.006110283 0.018751525
    AAACCTGAGGATTCGG_COL07_CRC AAACCTGAGGATTCGG_COL07_CRC  0.012398850 0.029322067

The first line checks that the table is not empty. head() shows the
first rows so we can quickly see what the scores look like.

``` r
# Extract Ref cells from seurat
ref_types <- c(
  "T_cells",
  "B_cell",
  "NK_cell",
  "Monocyte",
  "Macrophage",
  "Fibroblasts",
  "Chondrocytes")

ref_cells <- WhichCells(
  seurat_obj,
  expression = cell_type_refined %in% ref_types
)
length(ref_cells)
```

    [1] 42458

``` r
# do these cell exist in all_scores
cat("ref_cells in all_scores:", sum(ref_cells %in% all_scores$cell), "/", length(ref_cells), "\n")
```

    ref_cells in all_scores: 42458 / 42458 

``` r
# Threshold wrt ref. cells
ref_scores <- all_scores %>%
  filter(cell %in% ref_cells) %>%
  pull(cnv_mean_abs)
stopifnot(length(ref_scores) > 50) # If too low then a cell match problem
```

Here we take the CNV scores of the reference cells only. Since these
cells are assumed to be healthy, their scores show how much “CNV signal”
we can expect just from noise. The check makes sure we have enough
reference cells. If there are very few, it usually means the cell names
did not match between the objects.

``` r
thr_mad <- median(ref_scores, na.rm = TRUE) +
  3 * mad(ref_scores, constant = 1, na.rm = TRUE)
thr_q95 <- as.numeric(quantile(ref_scores, 0.95, na.rm = TRUE))
threshold <- max(thr_mad, thr_q95)
threshold
```

    [1] 0.01319669

These lines calculate a threshold above which a cell is considered to
have an abnormal CNV signal. Two different thresholds are calculated
from the reference scores.

- `thr_mad` is the median plus three times the median absolute deviation
  (MAD). MAD measures the spread of the values and is less affected by
  extreme values than the standard deviation.
- `thr_q95` is the 95th percentile, meaning that 95% of reference cells
  have a lower score.

The final threshold is the higher of the two. Choosing the stricter
value reduces the chance of wrongly calling normal cells malignant.

``` r
all_scores$malignant <- all_scores$cnv_mean_abs > threshold  # label malignant cells
table(all_scores$malignant)
```

    FALSE  TRUE 
    45783  3301 

Every cell with a score above the threshold is labeled TRUE (malignant),
and every other cell is labeled FALSE. `table()` counts how many cells
fall into each group. A threshold alone is not perfect, though. Some
non-malignant cells, such as immune or stromal cells, can also land
above it. These are false positives and should not be counted as
malignant. They can be spotted by checking the TRUE cells against their
cell type annotations.

``` r
# Add the results to the Seurat object
seurat_obj$cnv_mean_abs  <- all_scores$cnv_mean_abs[match(colnames(seurat_obj), all_scores$cell)]
seurat_obj$cnv_rms       <- all_scores$cnv_rms[match(colnames(seurat_obj), all_scores$cell)]
seurat_obj$cnv_malignant <- all_scores$malignant[match(colnames(seurat_obj), all_scores$cell)]
# Control
table(seurat_obj$cnv_malignant, useNA = "ifany")
```

    FALSE  TRUE 
    45783  3301 

These lines store the CNV scores and the malignancy label as new
metadata columns in seurat_obj. The order of cells in the score table
may differ from the order in the Seurat object. `match()` finds the
correct row for each cell, so every cell gets its own value. The last
line counts the results, and `useNA = "ifany"` also shows cells that did
not receive a value.

``` r
tab_ct <- table(seurat_obj$cell_type_refined, seurat_obj$cnv_malignant)
tab_ct
```

                      
                       FALSE  TRUE
      B_cell            3085    51
      Chondrocytes       601    14
      Epithelial_cells  5325  1301
      Fibroblasts         24     0
      Macrophage        3045   102
      Monocyte          2505    61
      NK_cell            211     1
      T_cells          30987  1771

This table shows, for each cell type, how many cells were called
malignant and how many were not. In a successful analysis, malignant
cells should be found mostly in epithelial cells, while immune cells
should be almost entirely non-malignant.

``` r
DimPlot( seurat_obj,
       reduction = "umap_harmony",
       group.by = "cnv_malignant",
       pt.size = 0.3)
```

![](Road2torial_scRNA_files/figure-commonmark/unnamed-chunk-78-1.png)

This plot colors the UMAP by the malignancy label, so we can see where
the malignant cells are located and whether they form their own
clusters.

``` r
seurat_obj$cell_type_refined[seurat_obj$HPCA_main == "Epithelial_cells" &
                               seurat_obj$cnv_malignant == TRUE] <- "Cancer Cell"
table(seurat_obj$HPCA_main, seurat_obj$cell_type_refined)
```

                      
                       B_cell Cancer Cell Chondrocytes Epithelial_cells Fibroblasts
      B_cell             3136           0            0                0           0
      Chondrocytes          0           0          615                0           0
      Epithelial_cells      0        1301            0             5325           0
      Fibroblasts           0           0            0                0          24
      Macrophage            0           0            0                0           0
      Monocyte              0           0            0                0           0
      NK_cell               0           0            0                0           0
      T_cells               0           0            0                0           0
                      
                       Macrophage Monocyte NK_cell T_cells
      B_cell                    0        0       0       0
      Chondrocytes              0        0       0       0
      Epithelial_cells          0        0       0       0
      Fibroblasts               0        0       0       0
      Macrophage             3147        0       0       0
      Monocyte                  0     2566       0       0
      NK_cell                   0        0     212       0
      T_cells                   0        0       0   32758

These lines relabel only the epithelial cells that were malignant as
“Cancer Cell”. Other cell types keep their original label, even if a few
of their cells crossed the threshold. This is because tumors in this
setting originate from epithelial cells, so high CNV signals in immune
or stromal cells should be considered false-positive results. At this
point, you must keep in mind that you should logically NOT label your
reference cell types as “Cancer Cell”, since they were used as the
normal baseline of the analysis. Similarly, you should NOT label a cell
type as “Cancer Cell” if it is not known to be the cell of origin for
this tumor type. For example, we know that colorectal tumors develop
from epithelial cells, so non-epithelial cells with a high CNV score
should still keep their original label (see more at Fearon, E. R., &
Vogelstein, B. (1990). A genetic model for colorectal tumorigenesis.
*Cell*, 61(5), 759–767. <https://doi.org/10.1016/0092-8674(90)90186-I>)

One may ask here “OK but how can I be sure if I assigned the cell types
correctly?”. As an answer we can say that you can only be so sure about
the cell type assignment. If you did everything correctly, checked every
parameter, ran your code in order, double checked everything with marker
genes etc. then you must move on to the downstream analysis.
Unfortunately sometimes the cell types assignments turn out to be wrong
based only on the downstream analysis results. So best of luck in the
future… And to answer the question, as Bob Dylan once said:

> “The answer is blowin’ in the wind”
>
> — Bob Dylan, *Blowin’ in the Wind*

Following, the table compares the original and refined labels, so we can
check that only malignant epithelial cells were changed to cancer cells.
This refined annotation (cell_type_refined) is used for the DEG analysis
in Section 14, and the resulting gene lists can be used for GO/KEGG
enrichment.

``` r
saveRDS(seurat_obj, file = "seurat_obj_processed_annotated.rds")
```

This object is now quality-controlled, normalized, batch-corrected,
clustered, and annotated (including malignant cells), so it is the
starting point for any further downstream analysis.

## 14. Differential Expression in scRNA-seq

As explained in the bulk RNA-seq section, differential expression
analysis is used to identify genes that show significant expression
differences between experimental conditions. In bulk RNA-seq, these
differences are measured across a mixture of many cell types. In
scRNA-seq, each cell is measured separately, but the comparison is still
made between groups of cells. This lets us compare gene expression
between specific cell types or clusters, or between conditions within
the same cell type. This makes it possible to identify gene expression
changes within specific cell types that may be hidden in bulk RNA-seq
analysis. In this tutorial, differential expression analysis is
performed to investigate gene expression changes in liver metastasis
(LM) compared with primary colorectal cancer (CRC) within the same cell
type (LM vs CRC: a positive log2 fold change means higher expression in
LM). For each annotated cell type, CRC and LM cells are compared to
identify genes that show significantly increased or decreased expression
between these two conditions. Therefore, the analysis focuses on
condition-specific gene expression differences rather than differences
between distinct cell types. The DEG analysis in this section is based
on the “DE analysis within the same cell type across conditions”
approach from the official Seurat differential expression vignette. For
this analysis, Seurat’s FindMarkers() function with the Wilcoxon
rank-sum test was used to identify differentially expressed genes
between CRC and LM cells of the same cell type. However, an important
limitation of this approach is that individual cells are treated as
independent observations, even when they originate from the same patient
(<https://satijalab.org/seurat/articles/de_vignette>).

An alternative approach is pseudobulk analysis, which combines raw gene
counts from cells belonging to the same cell type within each biological
sample. In this way, a separate gene expression profile is generated for
each sample and cell type, preserving cell-type-specific information
while allowing biological samples to be used as independent
observations. Although DESeq2 was also used in the bulk RNA-seq section,
the main difference lies in how the input data are obtained. In bulk
RNA-seq, DESeq2 was applied to gene counts from whole tissue samples
without distinguishing individual cell types. In contrast, pseudobulk
analysis starts with scRNA-seq data and applies DESeq2 separately to the
aggregated profiles of each cell type to compare CRC and LM. This
approach accounts for variability between biological samples and reduces
the risk of false-positive results associated with treating individual
cells as independent replicates (Squair et al., 2021:
<https://doi.org/10.1038/s41467-021-25960-2>).

### 14.1 DEG Lists by Cell Type

``` r
library(Seurat)
library(presto)   # makes the default Wilcoxon test faster
# new column: refined cell type + tissue (e.g., "Cancer Cell_LM")
seurat_obj$celltype.type <- paste(seurat_obj$cell_type_refined, seurat_obj$type, sep = "_")
Idents(seurat_obj) <- "celltype.type"
# all refined cell types (HPCA labels + "Cancer Cell" from Section 13)
celltypes <- sort(unique(as.character(seurat_obj$cell_type_refined)))
celltypes
```

    [1] "B_cell"           "Cancer Cell"      "Chondrocytes"     "Epithelial_cells"
    [5] "Fibroblasts"      "Macrophage"       "Monocyte"         "NK_cell"         
    [9] "T_cells"         

``` r
dir.create("DE_results", showWarnings = FALSE)   # folder for all DE results in Section 14
sc_deg_list <- list()
for (ct in celltypes) {
  id_LM  <- paste0(ct, "_LM")
  id_CRC <- paste0(ct, "_CRC")
  # FindMarkers needs at least 3 cells in each group
  n_cells <- table(Idents(seurat_obj))
  if (!all(c(id_LM, id_CRC) %in% names(n_cells)) ||
      n_cells[id_LM] < 3 || n_cells[id_CRC] < 3) {
    message(ct, ": skipped (no or too few LM / CRC cells)")
    next
  }
  deg <- FindMarkers(
    seurat_obj,
    ident.1         = id_LM,    # positive avg_log2FC = higher in LM
    ident.2         = id_CRC,
    test.use        = "wilcox", # default test
    logfc.threshold = 0.25,
    min.pct         = 0.1,
    verbose         = FALSE
  )
  sc_deg_list[[ct]] <- deg
  safe_name <- gsub("[^[:alnum:]_-]", "_", ct)   # safe file name
  write.csv(deg, paste0("DE_results/scDEG_", safe_name, "_LM_vs_CRC.csv"))
  message(ct, ": ", sum(deg$p_val_adj < 0.05), " significant genes (p_val_adj < 0.05)")
}
```

    B_cell: 1164 significant genes (p_val_adj < 0.05)

    Cancer Cell: 2546 significant genes (p_val_adj < 0.05)

    Chondrocytes: 114 significant genes (p_val_adj < 0.05)

    Epithelial_cells: 3047 significant genes (p_val_adj < 0.05)

    Fibroblasts: 0 significant genes (p_val_adj < 0.05)

    Macrophage: 1150 significant genes (p_val_adj < 0.05)

    Monocyte: 733 significant genes (p_val_adj < 0.05)

    NK_cell: 8 significant genes (p_val_adj < 0.05)

    T_cells: 959 significant genes (p_val_adj < 0.05)

``` r
head(sc_deg_list[["Cancer Cell"]], n = 10)
```

                      p_val avg_log2FC pct.1 pct.2    p_val_adj
    SPINK1     5.552825e-71  2.1721197 0.718 0.225 1.867082e-66
    AC011513.3 1.393368e-67  1.5125895 0.851 0.341 4.685061e-63
    RPL10      3.785785e-64  0.8196944 0.995 0.986 1.272932e-59
    STARD3     7.548537e-64  2.3954094 0.610 0.166 2.538120e-59
    DISP2      9.455442e-64  1.5365755 0.923 0.528 3.179298e-59
    MUC3A      8.151948e-63  1.8901652 0.656 0.189 2.741011e-58
    TSPAN8     2.807233e-61  1.4147167 0.936 0.528 9.439039e-57
    GPR160     1.792511e-60  2.3097084 0.579 0.151 6.027141e-56
    TMEM176B   1.624268e-58  1.5144284 0.872 0.505 5.461439e-54
    CDX1       1.536810e-57  2.0668398 0.603 0.161 5.167369e-53

In this step, differential gene expression analysis is performed
separately for each cell type to identify gene expression differences
between liver metastasis (LM) and primary colorectal cancer (CRC).
First, the refined cell types from Section 13 (cell_type_refined: the
HPCA labels, with malignant epithelial cells relabeled as “Cancer Cell”)
are combined with the tissue labels (type) to create new cell
identities, such as “Cancer Cell_LM” and “Cancer Cell_CRC”. All refined
cell types are included instead of a manually selected list. For each
cell type, LM and CRC cells are compared with FindMarkers() using the
Wilcoxon rank-sum test, and cell types with fewer than three cells in
either group are skipped. A positive avg_log2FC means higher expression
in LM, and a negative value means higher expression in CRC. The full
results are saved for each cell type in the DE_results folder, and the
number of significant genes (p_val_adj \< 0.05) is reported. Finally,
the first ten results for the cancer cells are displayed.

KEY PARAMETERS:

- `paste(seurat_obj$cell_type_refined, seurat_obj$type, sep = "_")`:
  Combines the refined cell type and the tissue label into one identity
  (e.g., Cancer Cell_LM).
- `Idents(seurat_obj) <- "celltype.type"`: Sets these combined labels as
  the active cell identities used for the comparison.
- `sort(unique(as.character(seurat_obj$cell_type_refined)))`: Selects
  all refined cell types and sorts them alphabetically.
- `dir.create("DE_results", showWarnings = FALSE)`: Creates the folder
  where all DE results in Section 14 are saved. showWarnings = FALSE
  avoids a warning if the folder already exists.
- `n_cells < 3`: Skips cell types with fewer than three cells in either
  the LM or the CRC group.
- `ident.1 = id_LM / ident.2 = id_CRC`: Compares LM cells against CRC
  cells within the same cell type (LM vs CRC).
- `test.use = "wilcox"`: Uses the Wilcoxon rank-sum test (the default).
- `logfc.threshold = 0.25`: Tests only genes with an absolute log2 fold
  change of at least 0.25.
- `min.pct = 0.1`: Tests only genes detected in at least 10% of the
  cells in either group.
- `avg_log2FC`: Shows the direction and size of the change. Positive
  values mean higher expression in LM.
- `p_val_adj < 0.05`: Counts genes with a significant adjusted p-value
  (Seurat uses the Bonferroni correction).
- `write.csv()`: Saves the full DEG table of each cell type as a
  separate CSV file in DE_results.

**Wilcoxon rank-sum:** is a non-parametric statistical method used by
Seurat to identify differentially expressed genes (DEGs) between two
groups of cells. It compares the ranks of gene expression values rather
than assuming a normal distribution.

(<https://satijalab.org/seurat/articles/de_vignette> ,
<https://github.com/satijalab/seurat/blob/HEAD/vignettes/de_vignette.Rmd>
)

DEGs can be classified into two main categories:

- Upregulated genes: Genes with higher average expression in one group
  with respect to another.
- Downregulated genes: Genes with lower average expression in one group
  with respect to another.

DEG analysis results in your desired output for whichever genes are
changed between conditions. But you must proceed with the enrichment
analysis below to understand which biological processes and pathways
these genes are involved in.

> “Talk and song from tongues of lilting grace whose sounds caress my
> ear. And not a word I heard could I relate. The story was quite clear”
>
> \- Led Zeppelin, *Kashmir*

### 14.2 DEG vs Marker Genes

**Marker Genes:** They can be described as the genes that are used to
identify a specific cell type or biological characteristic from other
cells. In our body, we have many different cell types; these cells share
the same DNA, but the same gene is not expressed at the same level in
each cell. For example, in cell A, gene X has a high expression level,
while in cell B it has a low expression level, so we can say that this
gene is a possible marker gene for cell A.

| Feature | Marker Gene | DEG |
|:---|:---|:---|
| **Aim** | Identifying a specific cell type. | Finding the expression differences between conditions. |
| **Compare** | A cell vs. other cells | Conditions (LM vs CRC in this tutorial) |
| **Result** | Genes that are related to a specific cell type | Upregulated / Downregulated genes |
| **Significance** | It changes according to the method that is used for identifying the marker gene. | P-value, P_adjusted, log2 fold change |

To examine the biological pathways for the DEGs obtained, the Metascape
(<https://metascape.org/gp/index.html#/main/step1>) database can be
used. By uploading a DEG list, researchers can identify enriched
biological processes, molecular functions, and pathways using databases
such as Gene Ontology (GO), KEGG, and Reactome. Metascape also provides
visualizations, including enrichment bar plots.

If a small number of differentially expressed genes (DEGs) are
identified using the selected significance criteria (adjusted p-value \<
0.05 and log fold-change threshold = 0.25), this does not necessarily
indicate a problem with the analysis. A low DEG count may reflect
limited statistical power, biological similarity between the compared
conditions, or variability between samples. However, the selected
thresholds should be applied consistently, and the results should be
interpreted in the context of the dataset rather than modifying the
thresholds solely to increase the number of identified DEGs.

> “You can’t always get what you want
>
> But if you try sometimes, well, you might find”
>
> \- The Rolling Stones, *You Can’t Always Get What You Want*

This quote reminds us that the results obtained in the DEG analysis vary
depending on the selected threshold values.

### 14.3 Finding Marker Genes For Each Cluster

``` r
library(dplyr)   # for %>%, group_by() and slice_max()
# 1a) Marker genes for all clusters (each cluster vs all other cells)
Idents(seurat_obj) <- "seurat_clusters"
cluster.markers <- FindAllMarkers(
  seurat_obj,
  only.pos        = TRUE,   # keep only genes HIGHER in the cluster
  min.pct         = 0.25,   # gene must be expressed in at least 25% of cells
  logfc.threshold = 0.25    # minimum log2 fold change
)
write.csv(cluster.markers, "DE_results/markers_all_clusters.csv")
# Top 5 markers for each cluster
top5 <- cluster.markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 5)
DotPlot(seurat_obj, features = unique(top5$gene)) + RotatedAxis()
```

![](Road2torial_scRNA_files/figure-commonmark/unnamed-chunk-82-1.png)

**How to read the dot plot**

Each row is a cluster and each column is a gene. So every dot answers
one question: how is this gene expressed in this cluster? The dot
answers it in two ways, with its size and its color.

Dot size: how many cells express the gene. Size shows the percentage of
cells in the cluster where the gene is detected at all. A big dot means
most cells in that cluster express the gene. A small dot means only a
few do. If no cell in the cluster expresses it, there is no dot.

Dot color: how strongly the gene is expressed compared with other
clusters. Color shows the average expression of the gene in the cluster,
but this average is scaled separately for each gene. Seurat looks at the
gene across all clusters and shows how far each cluster sits above or
below that gene’s usual level. That is why the color legend can show
negative numbers. Zero means the gene’s usual level. Dark blue means
higher than in other clusters and light gray means lower.

This scaling has two consequences. You can compare colors down a column,
because that is the same gene in different clusters. You cannot compare
colors across a row, because each gene has its own scale. A gene that is
weakly expressed overall will still look dark blue in the cluster where
it is highest.

Putting size and colour together

Big and dark: most cells express the gene, and at a higher level than in
other clusters. This is what a good marker looks like. Big and light:
most cells express the gene, but not more than elsewhere. Genes
expressed in almost every cell look like this, so they do not help tell
clusters apart. Small and dark: only a few cells express the gene, but
strongly enough to raise the cluster average. This can point to a small
subgroup inside the cluster. Small and light, or no dot: the gene is
barely expressed in this cluster.

Two ways to read the plot

Down a column: pick a gene and look for its big, dark dots. Those are
the clusters this gene marks. Across a row: pick a cluster and see which
markers are big and dark there. A cluster that is dark for several T
cell markers is probably made of T cells.

Reading across rows is how a dot plot helps with cell type annotation.
But the plot only shows the genes you chose to put on it. Treat it as a
quick visual check, not as proof of what a cell is.

Check OUT, Seurat DotPlot()
[documentation](https://satijalab.org/seurat/reference/dotplot) for
more.

``` r
# 1b) Marker genes for each cell type (HPCA_main)
Idents(seurat_obj) <- "HPCA_main"
celltype.markers <- FindAllMarkers(
  seurat_obj,
  only.pos        = TRUE,
  min.pct         = 0.25,
  logfc.threshold = 0.25
)
write.csv(celltype.markers, "DE_results/markers_HPCA_main.csv")
# 1c) Vignette example: one group vs all other cells (ident.2 = NULL)
epi.markers <- FindMarkers(
  seurat_obj,
  ident.1  = "Epithelial_cells",
  ident.2  = NULL,          # NULL = all other cells
  only.pos = TRUE
)
head(epi.markers)
```

                  p_val avg_log2FC pct.1 pct.2 p_val_adj
    YIF1B             0   4.583831 0.959 0.054         0
    LINC00974         0   5.157638 0.971 0.085         0
    RP11-127I20.5     0   4.368754 0.914 0.032         0
    EPCAM             0   4.828200 0.939 0.059         0
    ELF3              0   4.641119 0.948 0.079         0
    KRT18             0   5.009951 0.987 0.143         0

``` r
# 1d) Vignette example: compare two cell types
mono_vs_macro <- FindMarkers(
  seurat_obj,
  ident.1 = "Monocyte",
  ident.2 = "Macrophage"
)
head(mono_vs_macro)
```

                 p_val avg_log2FC pct.1 pct.2 p_val_adj
    C1QC             0  -3.161574 0.190 0.768         0
    C1QA             0  -2.972330 0.250 0.803         0
    C1QB             0  -3.202227 0.231 0.773         0
    GPNMB            0  -2.579707 0.300 0.824         0
    HIPK4            0  -3.231511 0.228 0.736         0
    RP11-666O2.2     0  -3.000148 0.117 0.622         0

In this step, marker genes were identified using the FindAllMarkers()
and FindMarkers() functions in Seurat. First, FindAllMarkers() was used
to identify genes that were more highly expressed in each cluster
compared with all other cells. The top five marker genes for each
cluster were then selected based on their average log2 fold change
(avg_log2FC) and visualized using a DotPlot. Next, the analysis was
repeated using the previously assigned cell type labels (HPCA_main) to
identify marker genes for each annotated cell type. Finally,
FindMarkers() was used to perform two specific comparisons. The results
were used to examine gene expression differences between these cell
populations.

KEY PARAMETERS:

- `Idents(seurat_obj)`: Defines cell groups based on cluster identities
  (seurat_clusters) or annotated cell types (HPCA_main).
- `only.pos = TRUE`: Identifies only genes with higher expression in the
  target group.
- `min.pct = 0.25`: Includes genes expressed in at least 25% of cells in
  either compared group.
- `logfc.threshold = 0.25`: Sets the minimum absolute log2 fold change
  for testing genes.
- `slice_max(order_by = avg_log2FC, n = 5)`: Selects the top five marker
  genes per cluster based on average log2 fold change (including ties).
- `ident.1 / ident.2`: Specify the cell populations being compared. When
  ident.2 = NULL, the first group is compared with all remaining cells.

### 14.4 Pseudobulk DEG

What is a pseudobulk? Pseudobulk analysis is an approach used in
single-cell RNA sequencing (scRNA-seq) to identify differentially
expressed genes between biological conditions. Unlike cell-level
differential expression analysis, which treats individual cells as
observations, pseudobulk analysis combines raw gene expression counts
from cells of the same cell type within each biological sample. This
creates sample-level expression profiles that can be analyzed using bulk
RNA-seq methods such as DESeq2 or edgeR. The main advantage of
pseudobulk analysis is that it accounts for biological variability
between samples and reduces the risk of false-positive results caused by
treating cells from the same sample as independent biological
replicates. This approach is particularly useful for comparing gene
expression between conditions, such as primary colorectal cancer (CRC)
and liver metastasis (LM), within specific cell types.

``` r
library(DESeq2)
# Create pseudobulk profiles
pseudo_obj <- AggregateExpression(
  seurat_obj,
  assays = "RNA",
  return.seurat = TRUE,
  group.by = c("type", "COL", "cell_type_refined")
)
```

    Names of identity class contain underscores ('_'), replacing with dashes ('-')
    Centering and scaling data matrix

    This message is displayed once every 8 hours.

``` r
# Each "cell" = one patient-tissue-cell type profile
tail(Cells(pseudo_obj))
```

    [1] "LM_COL16_Epithelial-cells" "LM_COL16_Fibroblasts"     
    [3] "LM_COL16_Macrophage"       "LM_COL16_Monocyte"        
    [5] "LM_COL16_NK-cell"          "LM_COL16_T-cells"         

``` r
# Check cell type names
unique(pseudo_obj$cell_type_refined)
```

    [1] "B-cell"           "Cancer Cell"      "Chondrocytes"     "Epithelial-cells"
    [5] "Fibroblasts"      "Macrophage"       "Monocyte"         "NK-cell"         
    [9] "T-cells"         

``` r
# Check the number of samples per cell type
table(pseudo_obj$cell_type_refined, pseudo_obj$type)
```

                      
                       CRC LM
      B-cell             3  3
      Cancer Cell        3  3
      Chondrocytes       3  3
      Epithelial-cells   3  3
      Fibroblasts        3  2
      Macrophage         3  3
      Monocyte           3  3
      NK-cell            3  3
      T-cells            3  3

``` r
# Extract raw counts and metadata
pb_counts <- LayerData(
  pseudo_obj,
  assay = "RNA",
  layer = "counts"
)
pb_meta <- pseudo_obj@meta.data
stopifnot(identical(colnames(pb_counts), rownames(pb_meta)))
bulk_deg_list <- list()
# Use the celltypes vector created in Section 14.1
for (ct in celltypes) {
  ct_pb <- gsub("_", "-", ct)
  # Select samples for each cell type
  idx <- which(
    pb_meta$cell_type_refined == ct_pb &
    pb_meta$type %in% c("LM", "CRC")
  )
  meta_ct <- pb_meta[idx, c("COL", "type"), drop = FALSE]
  # Define patient identity and tissue groups
  meta_ct$COL <- factor(meta_ct$COL)
  meta_ct$type <- factor(meta_ct$type, levels = c("CRC", "LM"))
  # Identify patients with both LM and CRC samples
  pair_table <- table(meta_ct$COL, meta_ct$type)
  paired_patients <- rownames(pair_table)[
    pair_table[, "LM"] == 1 &
    pair_table[, "CRC"] == 1
  ]
  # Require at least two paired patients
  if (length(paired_patients) < 2) {
    message(ct, ": skipped (needs at least 2 paired patients)")
    next
  }
  # Retain complete patient pairs
  meta_ct <- meta_ct[
    as.character(meta_ct$COL) %in% paired_patients,
    ,
    drop = FALSE
  ]
  meta_ct <- droplevels(meta_ct)
  counts_ct <- pb_counts[, rownames(meta_ct), drop = FALSE]
  # Construct DESeq2 dataset with paired design
  dds <- DESeqDataSetFromMatrix(
    countData = as.matrix(counts_ct),
    colData = meta_ct,
    design = ~ COL + type
  )
  # Perform differential expression analysis
  dds <- DESeq(dds)
  # LM vs CRC comparison
  res <- results(
    dds,
    contrast = c("type", "LM", "CRC")
  )
  bulk_deg <- as.data.frame(res)
  # Maintain compatibility with previous analysis
  bulk_deg$p_val <- bulk_deg$pvalue
  bulk_deg$p_val_adj <- bulk_deg$padj
  bulk_deg$avg_log2FC <- bulk_deg$log2FoldChange
  # Store results
  bulk_deg_list[[ct]] <- bulk_deg
  # Export results
  safe_name <- gsub("[^[:alnum:]_-]", "_", ct)
  write.csv(
    bulk_deg,
    paste0("DE_results/pseudobulk_", safe_name, "_LM_vs_CRC.csv")
  )
  # Report significant genes
  message(
    ct, ": ",
    sum(bulk_deg$p_val_adj < 0.05, na.rm = TRUE),
    " significant genes (p_val_adj < 0.05); ",
    length(paired_patients),
    " paired patients"
  )
}
```

    converting counts to integer mode
    estimating size factors
    estimating dispersions
    gene-wise dispersion estimates
    mean-dispersion relationship
    final dispersion estimates
    fitting model and testing
    B_cell: 1 significant genes (p_val_adj < 0.05); 3 paired patients
    converting counts to integer mode
    estimating size factors
    estimating dispersions
    gene-wise dispersion estimates
    mean-dispersion relationship
    final dispersion estimates
    fitting model and testing
    Cancer Cell: 69 significant genes (p_val_adj < 0.05); 3 paired patients
    converting counts to integer mode
    estimating size factors
    estimating dispersions
    gene-wise dispersion estimates
    mean-dispersion relationship
    final dispersion estimates
    fitting model and testing
    Chondrocytes: 43 significant genes (p_val_adj < 0.05); 3 paired patients
    converting counts to integer mode
    estimating size factors
    estimating dispersions
    gene-wise dispersion estimates
    mean-dispersion relationship
    final dispersion estimates
    fitting model and testing
    Epithelial_cells: 131 significant genes (p_val_adj < 0.05); 3 paired patients
    converting counts to integer mode
    estimating size factors
    estimating dispersions
    gene-wise dispersion estimates
    mean-dispersion relationship
    final dispersion estimates
    fitting model and testing
    Fibroblasts: 0 significant genes (p_val_adj < 0.05); 2 paired patients
    converting counts to integer mode
    estimating size factors
    estimating dispersions
    gene-wise dispersion estimates
    mean-dispersion relationship
    final dispersion estimates
    fitting model and testing
    Macrophage: 150 significant genes (p_val_adj < 0.05); 3 paired patients
    converting counts to integer mode
    estimating size factors
    estimating dispersions
    gene-wise dispersion estimates
    mean-dispersion relationship
    final dispersion estimates
    fitting model and testing
    Monocyte: 88 significant genes (p_val_adj < 0.05); 3 paired patients
    converting counts to integer mode
    estimating size factors
    estimating dispersions
    gene-wise dispersion estimates
    mean-dispersion relationship
    final dispersion estimates
    fitting model and testing
    NK_cell: 0 significant genes (p_val_adj < 0.05); 3 paired patients
    converting counts to integer mode
    estimating size factors
    estimating dispersions
    gene-wise dispersion estimates
    mean-dispersion relationship
    final dispersion estimates
    fitting model and testing
    T_cells: 112 significant genes (p_val_adj < 0.05); 3 paired patients

``` r
head(bulk_deg_list[["Cancer Cell"]], n = 10)
```

                  baseMean log2FoldChange     lfcSE       stat    pvalue padj
    RP11-34P13.3   0.00000             NA        NA         NA        NA   NA
    FAM138A        0.00000             NA        NA         NA        NA   NA
    OR4F5          0.00000             NA        NA         NA        NA   NA
    RP11-34P13.7   0.00000             NA        NA         NA        NA   NA
    RP11-34P13.8   0.00000             NA        NA         NA        NA   NA
    RP11-34P13.14  0.00000             NA        NA         NA        NA   NA
    RP11-34P13.9   0.00000             NA        NA         NA        NA   NA
    FO538757.3     0.00000             NA        NA         NA        NA   NA
    FO538757.2    24.98333     0.01262989 0.6294393 0.02006531 0.9839913   NA
    AP006222.2    15.67586     0.70981371 0.7751563 0.91570399 0.3598222   NA
                      p_val p_val_adj avg_log2FC
    RP11-34P13.3         NA        NA         NA
    FAM138A              NA        NA         NA
    OR4F5                NA        NA         NA
    RP11-34P13.7         NA        NA         NA
    RP11-34P13.8         NA        NA         NA
    RP11-34P13.14        NA        NA         NA
    RP11-34P13.9         NA        NA         NA
    FO538757.3           NA        NA         NA
    FO538757.2    0.9839913        NA 0.01262989
    AP006222.2    0.3598222        NA 0.70981371

In this step, pseudobulk differential expression analysis was performed
to compare gene expression between liver metastasis (LM) and primary
colorectal cancer (CRC) at the patient-sample level. First, the
AggregateExpression() function was used to sum the raw gene counts of
cells that share the same tissue type, patient, and refined cell type
(cell_type_refined). Each resulting pseudobulk profile represents a
specific patient–tissue–cell type combination. Then, all previously
identified cell types were analyzed separately using DESeq2 with a
paired experimental design (design = ~ COL + type). Since LM and CRC
samples were obtained from the same patients, patient identity (COL) was
included in the statistical model to account for patient-specific
differences. Only patients with both LM and CRC samples were included,
and cell types with fewer than two complete patient pairs were excluded
from the analysis. The comparison was performed as LM vs CRC, with CRC
serving as the reference group. The results were saved separately for
each cell type, and the number of statistically significant genes
(p_val_adj \< 0.05) was reported. However, since only two or three
paired patients were available for each analyzed cell type, the
statistical power of the analysis was limited. Therefore, relatively few
statistically significant DEGs may be identified, and the absence of
significant DEGs does not necessarily indicate the absence of biological
differences.

In an ideal dataset, tissue type would be the only thing that differs
systematically between the CRC and LM samples. Real samples also differ
in other ways, such as the patient’s age and sex or the timing of sample
collection. If these factors are left unaccounted for, their effect on
gene expression can be mistaken for a tissue effect. In DESeq2, a known
factor is accounted for by adding it to the design formula before the
variable of interest (e.g., ~ batch + type).

See more

- Love MI, Huber W, Anders S. Moderated estimation of fold change and
  dispersion for RNA-seq data with DESeq2. Genome Biology. 2014;15:550.
  <https://doi.org/10.1186/s13059-014-0550-8>

- DESeq2 vignette (sections “Multi-factor designs” and “Model matrix not
  full rank”).
  <https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html>

- Leek JT. svaseq: removing batch effects and other unwanted noise from
  sequencing data. Nucleic Acids Research. 2014;42(21):e161.
  <https://doi.org/10.1093/nar/gku864>

- Risso D, Ngai J, Speed TP, Dudoit S. Normalization of RNA-seq data
  using factor analysis of control genes or samples. Nature
  Biotechnology. 2014;32(9):896–902. <https://doi.org/10.1038/nbt.2931>

KEY PARAMETERS:

- `library(DESeq2)`: Loads DESeq2, which must be installed (see Module
  1, Section 2).
- `AggregateExpression()`: Aggregates gene expression counts to create
  pseudobulk profiles.
- `assays = "RNA"`: Specifies the RNA assay for aggregation.
- `return.seurat = TRUE`: Returns the aggregated data as a Seurat
  object.
- `group.by = c("type", "COL", "cell_type_refined")`: Groups cells by
  tissue type, patient, and refined cell type.
- `LayerData()`: Extracts raw aggregated gene counts from the RNA assay.
- `layer = "counts"`: Specifies that raw counts are used for DESeq2
  analysis.
- `levels = c("CRC", "LM")`: Defines CRC as the reference group.
- `paired_patients`: Identifies patients with both LM and CRC samples
  within the same cell type.
- `length(paired_patients) < 2`: Excludes cell types with fewer than two
  complete patient pairs.
- `DESeqDataSetFromMatrix()`: Constructs a DESeq2 dataset using the
  aggregated raw counts and corresponding sample metadata.
- `design = ~ COL + type`: Implements a paired experimental design by
  accounting for patient-specific differences when comparing tissue
  types.
  - **COL:** Controls for individual differences between patients.

  - **type:** Evaluates gene expression differences between LM and CRC.
- `DESeq()`: Performs differential expression analysis using a negative
  binomial model.
- `p_val_adj < 0.05`: Counts statistically significant genes based on
  adjusted p-values.
- `celltypes`: The vector of refined cell types created in Section 14.1,
  so Section 14.1 must be run before this step.

> “As the Radiohead song goes, we wish you “No alarms and no surprises,
> silent” in your future downstream analyses.”
>
> \- Radiohead, *No Surprises*
