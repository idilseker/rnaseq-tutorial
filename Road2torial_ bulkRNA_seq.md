# Module 1 – Bulk RNA-seq Analysis

## 1. Introduction to Bulk Transcriptomics

> “Welcome to the jungle we got fun and games.
>
> We got everything you want, honey we know the names ”
>
> – Guns N’ Roses, *Welcome to the Jungle*

### 1.1 What is Bulk Transcriptomics?

Bulk transcriptomics is an approach used to study gene expression profiles by measuring mRNA levels in biological samples. Bulk transcriptomics provides information about which genes are expressed in the samples and how the average expression levels change under different biological conditions.

Bulk RNA-seq is used widely to identify differentially expressed genes (DEGs), compare groups (experimental groups such as tumor vs control), and investigate biological processes depending on different conditions.

![Bulk RNA-seq: what the data is and how it is made](images/bulk_rnaseq_overview.png)

This figure walks through the bulk RNA-seq workflow using the GSE145429 dataset. The dataset has 22 tissue samples, each from a different patient: 12 primary colorectal tumors (CRC) and 10 liver metastases (LM). In the wet lab, RNA is extracted from each tissue piece, mRNA is selected, and a sequencing library is prepared and sequenced. The reads are then processed with Salmon and tximport, a step the data authors already did for us. The result is a count matrix with genes in rows and samples in columns (which you’ll be downloading from NCBI GEO). Together with the sample information table, this matrix is the starting point for differential expression analysis with DESeq2.

### 1.2 General Workflow of Bulk RNA-Seq

Bulk RNA-seq analyses have several steps, from sample preparation to biological interpretation. The aim is to convert mRNA sequencing data into meaningful biological information.

In this tutorial, we will perform bulk RNA-seq data analysis in R using a few additional packages. We start directly from a pre-processed gene count matrix obtained from GEO, so upstream steps such as raw read quality control, adapter trimming, read alignment, and gene quantification are not covered.

The general workflow includes:

1.  **Data Loading:** Importing the gene count matrix.
2.  **Sample Selection and Experimental Design:** Defining groups and preparing sample metadata.
3.  **Data Preprocessing:** Filtering low-count genes, preparing the expression matrix, and performing normalization to account for differences in sequencing depth (library size) and RNA composition across samples.
4.  **Data Visualization:** Exploring expression patterns and identifying similarities and differences between samples using Principal Component Analysis (PCA) and UMAP.
5.  **Differential Expression Analysis:** Using DESeq2 to identify genes with significant expression differences between the groups.
6.  **DEG Visualization:** DEGs can be visualized using MD and Volcano plots to understand gene expression changes between experimental groups.
7.  **Functional Enrichment Analysis:** Characterizing the biological processes and pathways associated with the DEGs (GO, KEGG, Reactome) using tools such as Metascape and g:Profiler.
8.  **Protein-Protein Interaction (PPI) Analysis:** Using the STRING database to explore interactions.
9.  **Additional Analysis - Cell-Type Deconvolution:** Bulk RNA-seq data can also be analyzed using cell-type deconvolution methods. Tools such as CIBERSORTx (<https://cibersortx.stanford.edu/>; Newman et al., 2019: <https://doi.org/10.1038/s41587-019-0114-2>) can estimate cell-type proportions by integrating single-cell RNA-seq reference data.

### 1.3 Loading Data from GEO (GSE / GSM / GPL)

Gene Expression Omnibus (GEO) is a public database maintained by the National Center for Biotechnology Information (NCBI). GEO stores high-throughput functional genomics data, including microarray and RNA-seq experiments (Barrett et al., 2013: <https://doi.org/10.1093/nar/gks1193>).

GEO allows researchers to access publicly available datasets and reuse them for bioinformatic analyses.

In GEO, datasets are organized using accession numbers:

- **GSE (series):** Represents a study containing related samples.
- **GSM (sample):** Represents an individual biological sample.
- **GPL (platform):** Describes the technology used to generate the data.

In this tutorial, the RNA-seq dataset is obtained from GEO with accession number GSE145429 (<https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE145429> ). The authors investigated gene expression differences between primary colorectal cancer (CRC) tumors and colorectal cancer liver metastases (LM) (Shen et al., 2020, Cancer Cell: <https://doi.org/10.1016/j.ccell.2020.05.005>). Details are given in the table below.

|       Feature       | Description  |
|:-------------------:|:------------:|
|    **Organism**     | Homo sapiens |
|    **Data Type**    | Bulk RNA-seq |
|  **Total Samples**  |      22      |
|    **CRC Group**    |  12 samples  |
|    **LM Group**     |  10 samples  |
| **Analysis method** |    DESeq2    |

## 2. Setup: Installing and Loading Packages

The packages needed before the bulk analysis.

- **CRAN packages**

``` r
install.packages("data.table")
install.packages("R.utils")
install.packages("ggplot2")
install.packages("umap")
install.packages("pheatmap")
install.packages("BiocManager")
```

- **Bioconductor packages**

``` r
BiocManager::install("GEOquery")
BiocManager::install("Biobase")
BiocManager::install("AnnotationDbi")
BiocManager::install("org.Hs.eg.db")
BiocManager::install("DESeq2")
```

Before starting the analysis, the required R packages must be installed.

**data.table** is used to efficiently import and manage large datasets. **R.utils** allows data.table to read compressed (.gz) files, such as the GEO count table, directly. **ggplot2** is used to create data visualizations. The **umap** package helps visualize similarities and differences between samples in a two-dimensional space. **BiocManager** allows the installation and management of Bioconductor packages. **GEOquery** is used to access and download datasets from the Gene Expression Omnibus (GEO), and **Biobase** provides data structures and tools for managing biological expression data. Additionally, **org.Hs.eg.db** provides human gene annotation information, allowing gene identifiers to be mapped to gene symbols and other biological annotations. **DESeq2** is used for normalization and differential expression analysis of RNA-seq count data using a negative binomial model.

## 3. Expression Matrix and Quality Control

### 3.1 Loading the Count Matrix

- packages loading

``` r
library(data.table)
# load counts table from GEO
urld <- "https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=rnaseq_counts"
path <- paste(urld, "acc=GSE145429", "file=GSE145429_raw_counts_GRCh38.p13_NCBI.tsv.gz", sep="&");
tbl <- as.matrix(data.table::fread(path, header = T, colClasses="integer"), rownames="GeneID")
```

In this step, we download the raw RNA-seq count data from the GEO database and load it into the R environment as an expression matrix for analysis.

KEY PARAMETERS:

- `header = TRUE`: Uses the first row as column names.
- `colClasses = "integer"`: Reads the count values as integers, which DESeq2 requires.
- `rownames = "GeneID"`: Uses Gene IDs as row names of the expression matrix.
- `as.matrix()`: Converts the imported data into a matrix for further analysis.

### 3.2 What Is an Expression Matrix?

An expression matrix summarizes gene expression measurements across samples. In this tutorial, the expression matrix contains raw read counts from RNA-seq, where rows represent genes and columns represent samples. Each value shows the number of sequencing reads assigned to a gene in a sample.

### 3.3 Defining Sample Groups

1.  Identifying Sample Groups

Before looking for differentially expressed genes, we need to tell the analysis which group each sample belongs to. This grouping defines the comparison we are making. In our case, we compare primary colorectal cancer (CRC) samples with liver metastasis (LM) samples.

``` r
# sample selection
gsms <- "0000000000001111111111"
sml <- strsplit(gsms, split="")[[1]]
# group membership for samples
gs <- factor(sml)
groups <- make.names(c("CRC", "LM"))
levels(gs) <- groups
sample_info <- data.frame(Group = gs, row.names = colnames(tbl))
```

KEY PARAMETERS:

- `gsms`: Defines the group membership of each sample. (0 represents CRC, 1 represents LM)
- `groups`: Assigns the experimental group names CRC and LM.
- `sample_info`: Stores the group information for each sample.

### 3.4 Filtering Low-Count Genes and Fitting the DESeq2 Model

DESeq2 is an R/Bioconductor package used for differential expression analysis of RNA-seq count data (Love et al., 2014: <https://doi.org/10.1186/s13059-014-0550-8>). Raw counts are used as input. The DESeq() function estimates size factors to normalize samples, estimates gene-level variability, fits a negative binomial generalized linear model for each gene and tests differential expression using the Wald test.

Before fitting the statistical model, genes with low counts are filtered out. This reduces the number of genes with very limited expression information.

``` r
library (DESeq2)
# pre-filter low count genes
# keep genes with at least N counts >= 10, where N = size of smallest group
keep <- rowSums( tbl >= 10 ) >= min(table(gs))
tbl <- tbl[keep, ]
ds <- DESeqDataSetFromMatrix(countData=tbl, colData=sample_info, design= ~Group)
ds <- DESeq(ds, test="Wald", sfType="poscount")
```

> “Sözlerimi geri alamam, yazdığımı yeniden yazamam, çaldığımı baştan çalamam, bir daha geri dönemem“
>
> – Bulutsuzluk Özlemi, *Sözlerimi Geri Alamam*

KEY PARAMETERS:

- `rowSums(tbl >= 10) >= min(table(gs))`: Keeps a gene only if it has at least 10 counts in at least as many samples as the smallest group has (here, the 10 LM samples).
- `tbl >= 10`: Identifies genes with at least 10 counts in a sample. Low-count genes often provide limited statistical information and may introduce noise.
- `design = ~Group`: Specifies the experimental variable used in the statistical model. Here, Group represents the two conditions (CRC and LM) being compared.
- `DESeq()`: Performs differential expression analysis using a negative binomial model. It includes three main steps: estimating size factors for normalization, estimating gene-wise dispersion, and fitting a statistical model to test for differences in gene expression.
- `ds`: The DESeqDataSet object containing the count data, sample information, and experimental design.
- `test = "Wald"`: Specifies the statistical test used to identify differentially expressed genes. The Wald test divides the estimated log2 fold change by its standard error and evaluates whether it is significantly different from zero.
- `sfType = "poscount"`: Specifies the method used to estimate size factors for normalization. R completes “poscount” to the DESeq2 option “poscounts”. The positive-count method is selected because RNA-seq count matrices may contain many zero values. It calculates size factors using a modified approach that can handle genes with zero counts in some samples.

**Wald test:** is a statistical method used by DESeq2 to evaluate whether the estimated log2 fold change of a gene is significantly different from zero. It compares the estimated effect with its standard error to calculate a test statistic and p-value, helping identify differentially expressed genes (DEGs).

(<https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html> )

### 3.5 Normalization, Boxplot, and Density Plot

Normalization is an essential step in bulk RNA-seq analysis because raw read counts are affected by technical differences between samples, such as sequencing depth and mRNA composition. These differences may influence gene expression comparisons and lead to misleading results. Therefore, normalization is performed to make samples more comparable and ensure that observed differences reflect biological variation rather than technical factors. Normalization has already been performed in the previous DESeq2 analysis using the DESeq() function, which estimates size factors to account for differences between samples. After normalization, boxplots and density plots can be used to examine expression distributions.

> “Is this real life? Is this just fantasy?”
>
> – Queen, *Bohemian Rhapsody*

**BOXPLOT:** A boxplot shows the distribution of gene expression values for each sample. It provides information about the median, interquartile range (IQR), and variability of expression levels.

``` r
# box-and-whisker plot
dat <- log10(counts(ds, normalized = T) + 1) # extract normalized counts
dat <- dat[!duplicated(dat), ] # first remove duplicates
dat <- dat[apply(dat, 1, var) > 0, ] # remove zero-variance genes
ord <- order(gs)         # order samples by group
palette(c("#1B9E77", "#7570B3", "#E7298A", "#E6AB02", "#D95F02",
          "#66A61E", "#A6761D", "#B32424", "#B324B3", "#666666"))
par(mar=c(7,4,2,1))
boxplot(dat[,ord], boxwex=0.6, notch=T, main="GSE145429", ylab="lg(norm.counts)", outline=F, las=2, col=gs[ord])
legend("topleft", groups, fill=palette(), bty="n")
```

![](Road2torial_-bulkRNA_seq_files/figure-commonmark/unnamed-chunk-6-1.png)

KEY PARAMETERS:

- `counts()`: Extracts the gene expression count matrix from the DESeq2 dataset.
- `ds`: Contains the gene expression data and sample information.
- `normalized = T`: Extracts normalized counts instead of raw counts.
- `+ 1`: Adds a pseudocount of 1 to avoid calculating log10(0).
- `log10()`: Applies a base-10 logarithmic transformation to reduce the range of expression values.
- `dat`: Stores the log-transformed normalized gene expression matrix.
- `dat[!duplicated(dat), ]`: Removes duplicated gene expression profiles.
- `apply(dat, 1, var) > 0`: Removes genes with zero variance across samples.
- `ord=order(gs)`: Arranges samples according to their experimental groups.
- `dat[,ord]`: Reorders the expression matrix based on sample groups.
- `boxwex=0.6`: Defines the width of the boxes.
- `notch=TRUE`: Displays notches around the median values.
- `outline=FALSE`: Hides individual outlier points from the plot.
- `las=2`: Displays sample labels perpendicular to the axis.
- `col=gs[ord]`: Colors samples according to their experimental groups.
- `legend()`: Identifies the experimental groups using different colors.

**Boxplot - Plot Interpretation:** The boxplot shows the distribution of log-transformed, normalized gene expression values across 22 samples from the GSE145429 dataset. The **X-axis** represents individual samples, while the **Y-axis** represents log-transformed gene expression values. Primary colorectal cancer (CRC) samples are represented in green, while liver metastasis (LM) samples are shown in purple. The samples exhibit similar median expression levels and comparable overall expression distributions following normalization. This suggests that sample-level technical differences have been reduced, supporting the comparability of expression values across samples. However, boxplots alone are not sufficient to identify outlier samples. Further analyses, such as PCA, can be used to investigate sample-level differences.

**Density Plot:** A density plot is a graphical method used to visualize the distribution of gene expression values across samples. In bulk RNA-seq analysis, density plots help compare expression distributions and identify potential differences between samples.

``` r
library(ggplot2)
# density plot
df <- data.frame(
  value = as.vector(dat),
  sample = rep(colnames(dat), each = nrow(dat)),
  group = rep(gs, each = nrow(dat))
)
p <- ggplot(df, aes(x = value, group = sample, color = group)) +
  geom_density() +
  scale_color_manual(values = c("red", "blue")) +
  labs(title = "GSE145429 Density Plot", x = "log10(norm.counts + 1)", y = "Density") +
  theme_minimal()
print(p)
```

![](Road2torial_-bulkRNA_seq_files/figure-commonmark/unnamed-chunk-7-1.png)

KEY PARAMETERS:

- `as.vector(dat)`: Converts the gene expression matrix into a single vector containing all expression values.
- `sample = rep(colnames(dat), each = nrow(dat))`: Assigns each gene expression value to its corresponding sample.
- `group = rep(gs, each = nrow(dat))`: Assigns each sample to its experimental group (CRC or LM).
- `aes(x = value, group = sample, color = group)`: Uses gene expression values on the x-axis, creates a separate density curve for each sample, and colors the curves according to their experimental groups.
- `geom_density()`: Generates density curves to visualize the distribution of gene expression values.
- `scale_color_manual(values = c("red", "blue"))`: Assigns red and blue colors to distinguish the experimental groups.

**Density Plot Interpretation:** The density plot shows the distribution of log10-transformed normalized gene expression values across CRC (red) and LM (blue) samples. Most curves overlap and display similar distribution patterns, with the main peaks located around a log10 expression value of 3. Although small differences in peak heights and curve shapes are observed, there is no clear separation between the CRC and LM groups. These results suggest that the normalized expression distributions are generally comparable across samples. However, further analyses, such as PCA, are needed to investigate sample-level differences.

## 4. Exploratory Visualization

### 4.1 Principal Component Analysis (PCA)

Principal Component Analysis (PCA) is a linear dimensional reduction method used to simplify high-dimensional datasets while preserving as much variation as possible. In bulk RNA-seq analysis, PCA helps visualize similarities and differences between samples based on their overall gene expression profiles. PCA transforms the original gene expression data into new variables called principal components (PCs). The first principal component (PC1) captures the largest possible amount of variance, while the second principal component (PC2) captures the largest remaining variance and is uncorrelated with PC1. Each principal component explains a certain percentage of the total variance in the dataset. By plotting samples using PC1 and PC2, PCA allows us to examine sample clustering, group separation, and potential outliers. Samples with similar gene expression profiles tend to appear closer together, while samples with different expression patterns may appear farther apart.

1)  Preparing Data for PCA

Before performing Principal Component Analysis (PCA), the expression matrix must be prepared to ensure reliable results. These preparation steps were already performed in Section 3.5. This includes removing duplicated gene expression profiles and genes with zero variance, as they do not provide additional information about differences between samples. PCA is then performed on the transposed expression matrix, where samples are represented as rows and genes as columns. The data are centered and scaled to prevent genes with larger expression variability from dominating the analysis. Finally, the percentage of variance explained by each principal component is calculated to help interpret the distribution of samples in the PCA plot.

2)  Running PCA in R

``` r
# PCA plot
par(mar=c(4,4,2,6), xpd=TRUE, cex.main=1.5)
pca <- prcomp(t(dat), center=TRUE, scale.=TRUE)
pv <- round(100 * pca$sdev^2/sum(pca$sdev^2), 1)
plot(pca$x[,1], pca$x[,2], main="PCA plot",
     xlab=paste0("PC1 (", pv[1], "%)"), ylab=paste0("PC2 (", pv[2], "%)"),
     col=c("red", "blue")[as.numeric(as.factor(gs))],
     pch=20, cex=3)
legend("topright", inset=c(-0.15,0), legend=groups, pch=20,
       col=c("red", "blue"), title="Group", pt.cex=1.5)
```

![](Road2torial_-bulkRNA_seq_files/figure-commonmark/unnamed-chunk-8-1.png)

KEY PARAMETERS:

- `t(dat)`: Transposes the expression matrix so that samples are represented as rows.
- `center = TRUE`: Centers each gene’s expression values around zero by subtracting the mean.
- `scale. = TRUE`: Standardizes each gene’s expression values by dividing by its standard deviation.
- `prcomp()`: Performs Principal Component Analysis (PCA) on the expression matrix.
- `pca$sdev`: Contains the standard deviations of the principal components. Squaring them (pca\$sdev\^2) gives the variance explained by each PC.
- `pv`: Calculates the percentage of total variance explained by each principal component.
- `pca$x[,1]` and `pca$x[,2]`: Represent sample coordinates along the first two principal components (PC1 and PC2).
- `col = c("red", "blue")[as.numeric(as.factor(gs))]`: Colors samples according to their experimental groups.
- `pch = 20`: Displays samples as solid circular points.
- `cex = 3`: Defines the size of the sample points.

3)  Plotting & Interpreting PCA

In this plot, red points represent Primary Colorectal Cancer (CRC) samples, while blue points represent Liver Metastasis (LM) samples. Each point corresponds to an individual sample. In the PCA plot, PC1 explains 16.2% of the total variance, while PC2 explains 12.1%. Together, these two principal components account for 28.3% of the total variance. When examining the sample distribution, most CRC samples are located on the right side of the plot, whereas LM samples are mainly positioned on the left. This suggests a certain degree of separation between the two groups based on their gene expression profiles. Potential outliers can also be observed in the PCA plot. Outliers are samples that appear noticeably distant from other samples within the same experimental group. In this plot, the CRC sample located in the upper-left region and the LM sample located in the lower region show different expression patterns compared with most samples in their respective groups. These samples may represent potential outliers. However, these samples were not removed from the analysis because their separation in the PCA plot alone is not sufficient evidence of technical errors. Such differences may also reflect natural biological variation between samples. Therefore, all 22 samples were retained for the subsequent analyses.

### 4.2 UMAP

Uniform Manifold Approximation and Projection (UMAP) (McInnes et al., 2018: <https://arxiv.org/abs/1802.03426>) is a nonlinear dimension reduction technique used to visualize high-dimensional data in a two-dimensional space. In bulk RNA-seq analysis, UMAP is used to explore similarities between samples, clustering patterns, and relationships between sample groups based on their gene expression profiles. UMAP results depend on parameter choices, such as the number of neighbors, and distances between clusters should not be interpreted directly.

1)  Running UMAP in R

``` r
library(umap)
```

``` r
# UMAP
par(mar=c(3,3,2,6), xpd = TRUE, cex.main = 1.5)
ump <- umap(t(dat), n_neighbors = 9, random_state = 123)
plot(ump$layout, main="UMAP plot, nbrs=9",
     xlab="", ylab="",
     col=c("red", "blue")[as.numeric(as.factor(gs))],
     pch=20, cex=3)
legend("topright", inset=c(-0.15,0), legend=groups, pch=20,
       col=c("red", "blue"), title="Group", pt.cex = 1.5)
```

![](Road2torial_-bulkRNA_seq_files/figure-commonmark/unnamed-chunk-10-1.png)

KEY PARAMETERS:

- `n_neighbors = 9`: Defines the number of neighboring samples considered by UMAP. It balances local versus global structure and must be smaller than the number of samples (22 here).
- `random_state = 123`: Helps make the results reproducible.
- `ump$layout`: Contains the two-dimensional coordinates generated by UMAP.

UMAP results are visualized using a scatter plot. Each point represents a sample, and different colors represent the experimental groups (CRC and LM).

**UMAP plot - Interpretation:** The UMAP plot shows the distribution of 22 samples from the GSE145429 dataset based on their gene expression profiles. Primary colorectal cancer (CRC) samples are represented in red, while liver metastasis (LM) samples are shown in blue. The two groups show a noticeable separation, with CRC samples mainly distributed in the upper-right region and LM samples concentrated in the lower-left region. Additionally, a few samples appear relatively distant from other samples in their respective groups, suggesting possible outliers. Since distances in UMAP depend on parameter choices, these samples are not classified as outliers based on UMAP alone. Potential outliers were assessed using PCA, as described in Section 4.1.

> “Şimdi ben neredeyim, sen nerede?”
>
> – Ahmet Kaya, *Söyle*

### 4.3 PCA vs UMAP

| Feature | PCA | UMAP |
|:----------------------:|:----------------------:|:----------------------:|
| Method | Linear | Nonlinear |
| Main purpose | Identifies major sources of variation | Identifies local similarities and clustering patterns |
| Data structure | Preserves directions of maximum variance | Focuses on preserving local relationships |
| Explained variance | Provides variance percentages (%) | Does not provide explained variance percentages |
| Sample clustering | Reveals broad separation patterns | Can reveal more complex clustering patterns |
| Outlier detection | Useful for identifying potential outliers | Outlier interpretation requires more caution |
| Distance interpretation | Distances reflect differences in projected PC coordinates | Distances between distant clusters may be misleading |
| Application in RNA-seq | Identifying major sources of variation and potential outliers | Exploring nonlinear relationships and local neighborhood samples |

## 5. Differential Expression Analysis

### 5.1 What Is a DEG?

Differentially Expressed Genes (DEGs) are genes whose expression levels differ between the compared sample groups. In bulk RNA-seq analysis, DEG analysis helps us identify genes that may be associated with biological differences between conditions.

<img src="images/deg_up_down.png" style="width:80.0%"
data-fig-alt="Schematic of upregulated and downregulated genes between two groups" />

Identifying DEGs depends on statistical thresholds, mainly the adjusted p-value (padj) and log2 Fold Change (log2FC).

Using a p-value threshold of 0.05 across 20,000 genes could result in approximately 1,000 false positives if all genes were truly non-differentially expressed and the statistical assumptions were satisfied, so relying only on raw p-values can lead to many false-positive results. To reduce this problem, adjusted p-values (padj) are used to account for multiple testing. DESeq2 applies the Benjamini–Hochberg (BH) method (Benjamini & Hochberg, 1995: <https://doi.org/10.1111/j.2517-6161.1995.tb02031.x>) by default to control the false discovery rate (FDR), which represents the expected proportion of false positives among the genes identified as significant.

### 5.2 Understanding Thresholds (log2FC, padj)

DEGs are defined using two main criteria:

- **Adjusted p-value (padj):** indicates statistical significance after correction for multiple testing.
- **Log2 fold change (log2FC):** indicates the direction and magnitude of expression change between groups.

| threshold | interpretation |
|:----------------------------------:|:----------------------------------:|
| padj \< 0.05 | Common significance threshold; approximately 5% of identified DEGs are expected to be false positives |
| padj \< 0.01 | More restrictive threshold; approximately 1% expected false positives |
| abs(log2FC) \>= 1 | At least a twofold increase or decrease |
| abs(log2FC) \>= 2 | At least a fourfold increase or decrease |

In this tutorial, users can adjust the padj and log2FoldChange thresholds depending on their research objectives.

> “…but everything’s depending on the way the wind may blow.”
>
> — Oasis, *Acquiesce*

This quote is here to remind us that the results obtained in the DEG analysis may vary depending on the selected threshold values.

In our GSE145429 analysis, we use an adjusted p-value threshold of 0.05 and an absolute log2 Fold Change threshold of 1 to identify differentially expressed genes (DEGs). The adjusted p-value threshold is used to control the false discovery rate (FDR), while \|log2FC\| ≥ 1 identifies genes showing at least a two-fold difference in expression between the groups. These thresholds were selected to focus on statistically significant genes with relatively large expression changes. However, researchers can modify these thresholds depending on their research objectives. More stringent thresholds generally result in fewer identified DEGs, whereas less stringent thresholds may increase their number.

### 5.3 Extracting DE Results

The DESeq2 model fitted in Section 3.4 contains statistical results for all genes. These results are extracted using the results() function, and genes passing the selected thresholds are identified.

``` r
# DESeq2 results (log2FC = LM / CRC)
r <- results(ds, contrast = c("Group", groups[2], groups[1]),
             alpha = 0.05, pAdjustMethod = "fdr")
```

KEY PARAMETERS:

- `r`: Stores the differential expression results for all analyzed genes.
- `contrast = c("Group", groups[2], groups[1])`: Compares LM against CRC (CRC is the reference group). Positive log2FC means higher expression in LM; negative log2FC means higher expression in CRC.
- `alpha = 0.05`: Sets the significance level used for independent filtering.
- `pAdjustMethod = "fdr"`: Adjusts p-values to control the false discovery rate. “fdr” is the same as the Benjamini–Hochberg (“BH”) method.

### 5.4 Adding Gene Annotation

Gene annotation is the process of adding biological information to gene identifiers. In RNA-seq analysis, genes are often represented by database identifiers, such as Entrez Gene IDs or Ensembl IDs, rather than gene symbols. By adding gene annotations, these IDs are connected to their corresponding gene symbols and descriptions, which makes the DEG list easier to interpret. In this dataset, genes are represented by NCBI (Entrez) Gene IDs, and the org.Hs.eg.db database is used to retrieve human gene annotation information.

``` r
library(org.Hs.eg.db)
library(AnnotationDbi)
```

``` r
# load gene annotation
gene_ids <- rownames(r)
annot <- AnnotationDbi::select(org.Hs.eg.db, keys=gene_ids, columns=c("SYMBOL", "GENENAME"), keytype="ENTREZID")
colnames(annot) <- c("GeneID", "Symbol", "Description")
# Remove duplicate Gene IDs
annot <- annot[!duplicated(annot$GeneID), ]
# Set Gene IDs as row names
rownames(annot) <- annot$GeneID
```

KEY PARAMETERS:

- `keys=gene_ids`: Specifies the Gene IDs to be annotated.
- `columns=c("SYMBOL", "GENENAME")`: Retrieves gene symbols and full gene names.
- `keytype="ENTREZID"`: Specifies that the input identifiers are Entrez Gene IDs.
- `!duplicated(annot$GeneID)`: Removes repeated Gene IDs from the annotation table.

### 5.5 Creating and Exporting the DEG Table

All genes in the DESeq2 results are ranked by adjusted p-value, and the top 250 genes are combined with the annotation table. The final table is displayed in the R console as tab-separated output and can be used for downstream analyses, such as functional enrichment and PPI analysis. Note that this top-250 table is a GEO2R-style preview ranked only by padj; it is not the DEG list defined by our thresholds. The full thresholded DEG list is exported at the end of the code below, and that is the list to use for enrichment and PPI analysis.

``` r
# DEG
# DEG table (top 250 by padj)
deg <- as.data.frame(r)                 # DESeqResults -> data.frame
tT <- head(deg[order(deg$padj), ], 250)
tT <- merge(as.data.frame(tT), annot, by=0, sort=F)
tT <- subset(tT, select=c("GeneID", "padj", "pvalue", "lfcSE", "stat", "log2FoldChange", "baseMean", "Symbol", "Description"))
write.table(tT, file="DEG_top250.tsv", row.names=FALSE, sep="\t", quote=FALSE)
write.csv(tT, file="DEG_top250.csv", row.names=FALSE)
# full DEG list (padj < 0.05 & |log2FC| >= 1) for enrichment and PPI
sig <- subset(r, padj < 0.05 & abs(log2FoldChange) >= 1)
deg_annot <- merge(as.data.frame(sig), annot, by = 0, sort = FALSE)
deg_annot <- deg_annot[order(deg_annot$padj), ]
table(ifelse(deg_annot$log2FoldChange > 0, "up in LM", "up in CRC"))
```

```         
up in CRC  up in LM 
      715       451 
```

``` r
write.csv(deg_annot, "GSE145429_DEGs_LM_vs_CRC.csv", row.names = FALSE)
writeLines(na.omit(deg_annot$Symbol[deg_annot$log2FoldChange > 0]), "genes_up_in_LM.txt")
writeLines(na.omit(deg_annot$Symbol[deg_annot$log2FoldChange < 0]), "genes_up_in_CRC.txt")
# background list: all genes tested after the low-count filter
writeLines(na.omit(annot$Symbol), "background_genes.txt")
```

KEY PARAMETERS:

- `as.data.frame(r)`: Converts the DESeq2 results object into a data frame for easier data manipulation.
- `order(deg$padj)`: Sorts genes by their adjusted p-values in ascending order, placing the most statistically significant genes first.
- `head(..., 250)`: Selects the top 250 genes with the lowest adjusted p-values.
- `tT`: Stores the selected top 250 genes for further analysis.
- `merge()`: Combines the differential expression results with the annotation table using matching identifiers.
- `sort = F`: Disables automatic sorting by the merge key.
- `write.table()`: Saves the top-250 table as a tab-separated file (DEG_top250.tsv) in the working directory.
- `write.csv()` and `writeLines()`: Save the full thresholded DEG table and the gene symbols of the LM-up and CRC-up genes as files that can be uploaded to Metascape, g:Profiler, or STRING.
- `sig`: Keeps only the genes that pass both thresholds (padj \< 0.05 and \|log2FC\| ≥ 1).
- `background_genes.txt`: All genes that passed the low-count filter, used as the background (reference) list in Metascape or g:Profiler.

## 6. Visualization of DE Results

### 6.1 Volcano Plot

A volcano plot is a graphical method used to visualize differential gene expression results between two experimental groups. After obtaining differential expression results, the volcano plot is generated to visualize changes in gene expression in LM compared with CRC samples.

``` r
# volcano plot
old.pal <- palette(c("#00BFFF", "#FF3030")) # low-hi colors
par(mar=c(4,4,2,1), xpd=FALSE, cex.main=1.5)
plot(r$log2FoldChange, -log10(r$padj), main=paste(groups[2], "vs", groups[1]),
     xlab="log2FC", ylab="-log10(Padj)", pch=20, cex=0.5)
abline(h = -log10(0.05), col = "gray40", lty = 2)
abline(v = c(-1,1), col = "gray40", lty = 2)
text(-1, 0.4, "-1", pos=1, cex=0.9, col="gray30")
text(1, 0.4, "+1", pos=1, cex=0.9, col="gray30")
text(par("usr")[2] - 0.3, -log10(0.05),
     "padj = 0.05", pos=3, cex=0.9, col="gray30")
with(subset(r, padj < 0.05 & abs(log2FoldChange) >= 1),
     points(log2FoldChange, -log10(padj),
            pch=20, col=(sign(log2FoldChange)+3)/2, cex=1))
legend("bottomleft", title=paste("Padj<", 0.05, sep=""), legend=c("down", "up"), pch=20,col=1:2)
```

![](Road2torial_-bulkRNA_seq_files/figure-commonmark/unnamed-chunk-15-1.png)

> “Love is a burning thing and it makes a fiery ring
>
> Bound by wild desire, I fell into a ring of fire”
>
> — Johnny Cash, *Ring of Fire*

**Volcano Plot - Plot Interpretation:** The volcano plot shows the differential gene expression in liver metastasis (LM) compared with primary colorectal cancer (CRC) samples from the GSE145429 dataset. The x-axis represents log2 fold change (log2FC), while the y-axis represents the negative logarithm of the adjusted p-value (-log10(padj)). Red points indicate genes significantly upregulated in LM, blue points indicate genes significantly downregulated in LM (i.e., higher in CRC), and black points indicate genes that do not meet both thresholds (padj \< 0.05 and \|log2FC\| ≥ 1). The highest points on the plot represent genes with the smallest adjusted p-values, indicating the strongest statistical evidence for differential expression.

KEY PARAMETERS:

- `r$log2FoldChange`: Represents the log2 fold change values of genes.
- `r$padj`: Contains adjusted p-values used to determine statistical significance.
- `pch = 20`: Displays genes as solid circular points.
- `cex = 0.5`: Defines the size of the points.
- `padj < 0.05`: Defines the statistical significance threshold.
- `abs(log2FoldChange) >= 1`: Selects genes with log2 fold change values ≤−1 or ≥+1.
- `sign(log2FoldChange)`: Distinguishes downregulated and upregulated genes using different colors.
- `abline()`: Adds dashed lines indicating the selected significance and fold change thresholds.

### 6.2 MD Plot

A mean-difference (MD) plot is a visualization used in differential gene expression analysis. It shows the relationship between mean expression of each gene and its log2 fold change. It typically shows that log2 fold change estimates are more variable for genes with low expression.

Plotting the MD plot

``` r
# MD plot
par(mar=c(4,4,2,1), xpd=FALSE, cex.main=1.5)
plot(log10(r$baseMean), r$log2FoldChange,
     main=paste(groups[2], "vs", groups[1]),
     xlab="log10(mean of normalized counts)",
     ylab="log2FoldChange",
     pch=20, cex=0.5, col="black")
# Upregulated genes in LM (red)
with(subset(r, padj < 0.05 & log2FoldChange >= 1),
     points(log10(baseMean), log2FoldChange,
            pch=20, col="red", cex=1))
# Downregulated genes in LM (blue)
with(subset(r, padj < 0.05 & log2FoldChange <= -1),
     points(log10(baseMean), log2FoldChange,
            pch=20, col="blue", cex=1))
legend("bottomleft",
       title="padj < 0.05 & |log2FC| >= 1",
       legend=c("Up", "Down"),
       pch=20, col=c("red", "blue"))
abline(h=0)
```

![](Road2torial_-bulkRNA_seq_files/figure-commonmark/unnamed-chunk-16-1.png)

**MD Plot - Plot Interpretation:** The x-axis represents the log10 of mean normalized counts, while the y-axis represents log2FC. Red points indicate genes significantly upregulated in LM, blue points indicate genes significantly downregulated in LM (i.e., higher in CRC), and black points indicate genes that do not meet both thresholds. Most genes are concentrated around log2FC = 0, as expected when the majority of genes are not differentially expressed. However, several significantly upregulated and downregulated genes show large fold changes.

KEY PARAMETERS:

- `baseMean`: Represents the mean normalized count across all samples for each gene.
- `abline(h=0)`: Adds a horizontal reference line representing no expression change.

## 7. Functional Enrichment Analysis

Functional enrichment analysis is a bioinformatics approach used to identify biological functions, processes, and pathways that are statistically overrepresented in a given gene list, such as differentially expressed genes (DEGs). Functional enrichment analysis helps us understand the potential biological significance of these changes that occurred in differentially expressed genes. It commonly uses databases such as Gene Ontology (GO; Gene Ontology Consortium, 2023: <https://doi.org/10.1093/genetics/iyad031>) and the Kyoto Encyclopedia of Genes and Genomes (KEGG; Kanehisa & Goto, 2000: <https://doi.org/10.1093/nar/28.1.27>) to investigate biological processes, molecular functions, cellular components, and signaling pathways associated with the selected genes. For functional enrichment analysis, the LM-upregulated and CRC-upregulated gene lists obtained in Section 5.5 are analyzed separately to identify biological processes and pathways associated with each group. These gene lists are uploaded to Metascape, with *Homo sapiens* selected as both the input and analysis species. An important step in functional enrichment analysis is selecting an appropriate background gene list. Background genes represent the set of genes against which the selected DEGs are compared to determine whether specific biological functions or pathways are statistically overrepresented. In this analysis, all genes that passed the low-count filtering step and were eligible for differential expression testing are used as the background (background_genes.txt, exported in Section 5.5), rather than only the significantly differentially expressed genes. This helps reduce bias and provides a more appropriate reference for identifying enriched biological functions and pathways.

<img src="images/enrichment_background.png" style="width:80.0%"
data-fig-alt="Schematic of how background genes and selected DEGs are used in functional enrichment" />

**Metascape** (<https://metascape.org/>; Zhou et al., 2019: <https://doi.org/10.1038/s41467-019-09234-6>) is an online bioinformatics tool used for gene annotation, functional enrichment analysis, and biological pathway analysis. It helps us to understand the biological functions of genes identified through differential expression analysis. By uploading a DEG list, researchers can identify enriched biological processes, molecular functions, and pathways using databases such as Gene Ontology (GO), KEGG, and Reactome. Metascape provides visualizations, including enrichment bar plots. The figure is an example of a functional enrichment analysis plot which shows how the enriched biological processes and pathways can be visualized and compared. The horizontal bars represent the −log10(p-value) of each enriched term, where p-values are calculated with the cumulative hypergeometric test to assess whether a term contains more input genes than expected by chance. Longer bars therefore indicate more statistically significant enrichment, and the bar colours also reflect the p-value, with darker colours corresponding to smaller p-values.

<img src="images/metascape_barplot.png" style="width:80.0%"
data-fig-alt="Example Metascape enrichment bar plot" />

**g:Profiler (<https://biit.cs.ut.ee/gprofiler/>; Kolberg et al., 2023: <https://doi.org/10.1093/nar/gkad347>)** is another online bioinformatics tool used for functional enrichment analysis, gene annotation, and gene identifier conversion. It helps researchers understand the biological functions and pathways associated with differentially expressed genes (DEGs). For both tools, upload the LM-up and CRC-up gene lists exported in Section 5.5 separately, because mixing them can hide direction-specific pathways.

## 8. Protein–Protein Interaction (PPI) Networks

Protein–Protein Interaction (PPI) refers to physical or functional relationships between proteins. These interactions are important for understanding biological processes, cellular functions, and molecular pathways. In bulk RNA-seq analysis, PPI analysis is used to investigate potential interactions and functional associations among proteins encoded by differentially expressed genes (DEGs). By constructing a protein interaction network, researchers can examine the relationships between these proteins and identify potential hub proteins based on network topology, such as node degree (the number of connections a protein has within the network).

![](images/PPI_network.jpeg)Protein–protein interaction (PPI) network of the input genes. Each node is a protein and each edge is a known or predicted interaction between two proteins. Node size shows how many connections a protein has, and edge thickness shows how confident the database is about that interaction. Colours mark functional modules, and the red node in the center is the most connected hub protein.

**How to read a PPI network**

A PPI network can look like a ball of yarn at first, but the idea is simple. It is a map of which proteins are known to work together.

Nodes are proteins. They are the proteins encoded by the genes you gave as input, usually your list of differentially expressed genes.

Edges are interactions. A line between two proteins means there is evidence that they interact. This evidence comes from databases such as STRING, which collect it from experiments, curated pathways, co-expression and text mining. The interactions are not measured in your own data. Your data only decides which proteins show up on the map.

Node size shows connectivity. Bigger nodes have more connections, and the biggest ones are called hubs. A hub talks to many other proteins, so it often sits at a control point of the system. That is why hubs are usually the first proteins worth a closer look.

Edge thickness shows confidence. A thick line means the interaction is backed by strong evidence or by several types of evidence. A thin line means the evidence is weaker, for example it comes only from prediction or text mining.

Colors show modules. Some groups of proteins are much more connected to each other than to the rest of the network. Proteins in the same module often work in the same pathway or belong to the same complex. Running enrichment analysis on a module tells you what that group is doing.

What a PPI network does *not* tell you

In a standard PPI network like this one, edges have no direction. A line does not say which protein acts on the other, or whether it activates or inhibits it. An interaction in the database does not mean it actually happens in your samples. It means it has been seen or predicted somewhere. Where a node sits on the plot does not mean much. The layout puts connected proteins close together so the picture is readable, but the distance between two nodes is not a measurement. Well-studied proteins have more known interactions simply because more people have studied them. A protein can look like a hub partly because it is famous, so be careful before calling it the key driver of your condition. A node with no edges is not automatically unimportant. It only means none of its interactions with the other proteins passed the confidence cutoff.

Besides Metascape, PPI analysis can be performed using the **STRING database** (<https://string-db.org/>; Szklarczyk et al., 2023: <https://doi.org/10.1093/nar/gkac1000>), which provides information about known and predicted protein associations. After uploading a DEG list, researchers can visualize protein association networks and examine interaction confidence scores to evaluate the supporting evidence for these associations.

![](images/PPI.jpeg)

This figure shows an example of a PPI network generated using the STRING database based on the results of our differential gene expression analysis. The network was performed using 50 genes upregulated in primary colorectal cancer (CRC) compared to liver metastasis (LM). Nodes represent proteins encoded by these genes, while edges indicate their interactions or functional associations. Highly connected proteins, such as MMP1 and MMP3, represent potential hub proteins, while thicker edges indicate higher interaction confidence.
