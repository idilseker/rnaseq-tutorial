# An Ultimate Guide to Transcriptomics: Bulk RNA-seq and scRNA-seq *(for now)*

![Circus Sideshow (Parade de cirque) by Georges Seurat](images/cover_seurat_circus_sideshow.jpg)*Georges Seurat, Circus Sideshow (Parade de cirque), 1887–88. The Metropolitan Museum of Art, New York, Bequest of Stephen C. Clark, 1960. Public domain, via [The Met Open Access](https://www.metmuseum.org/art/collection/search/437654).*

**Authors:**\
**Writing:** [Amatah Alkarım ALZOUR](https://github.com/Amata0812)¹, [Gülizar HOCAOĞLU](https://github.com/gulizarhocaoglu)¹, [Zeynep İdil ŞEKER](https://github.com/idilseker)¹\
**Review & Editing:** [Zülal SEKBAN](https://github.com/zulalsekban)¹, [Deniz KONAK](https://github.com/konakd)¹✉\
**Supervision:** [Deniz KONAK](https://github.com/konakd)¹✉, Pınar PİR¹

¹ Department of Bioengineering, Gebze Technical University\
✉ Correspondence: [denizkonak\@gtu.edu.tr](mailto:denizkonak@gtu.edu.tr)

# Foreword

Welcome, passionate learner! This tutorial was created to help you understand the basics of transcriptomics, covering bulk, single cell and spatial RNA-seq along with some other methods. The main idea behind the tutorial is to help you prepare your dataset for further downstream analyses. The workflow is based on what we generally use in-house and what we think works best in most cases. Keep in mind that “everything depends on the way the wind may blow.” By the end of this tutorial, you should be able to complete your QC and preprocessing steps and, hopefully, assign your cell types correctly. Best of luck…

This tutorial was prepared by undergraduate students from Gebze Technical University’s Bioengineering Department, under the supervision of Assoc. Prof. Dr. Pınar Pir and Deniz Konak, MSc. We would especially like to thank Amatah Alkarım, Gülizar and İdil, who came up with the idea that gave life to this tutorial. Together with them, we checked and tried several other tutorials, but since none of them were complete, or correct in most places, we decided to come up with our own. As Harvey Specter would have said if he were a bioinformatician, “Life is this… but I like this.”

I will remember and cherish their journey with us forever, and I know for sure that they will become (not that they aren’t already) amazing scientists in the very near future. I would also like to thank Zülal for helping me and correcting me whenever I was wrong, before, during and probably after the preparation of this tutorial.

We would also like to acknowledge our former students who have since graduated (you know who you are). Although not directly, they helped us (mostly me) learn and come up with new solutions and downstream analyses for our studies.

Lastly, since science is an endeavor that never stops growing and improving, some of the information in this tutorial might change one day. In that case, remember Atatürk’s words, “the truest guide in life is science,” and follow the science rather than this tutorial.

Enjoy!

Deniz Konak, MSc

![Bulk vs single-cell RNA-seq resolution](images/readME_1.png)[Comparing](https://www.10xgenomics.com/blog/bulk-vs-single-cell-RNA-seq-experimental-differences-and-advantages-of-single-cell-resolution) the resolution of gene expression readouts from bulk and single cell RNA-seq.

Single-cell RNA sequencing (scRNA-seq) lets us look at gene expression one cell at a time. That sounds simple, but the first time you open a single-cell dataset in R it can feel like a wall of code and unfamiliar terms. This tutorial is here to make that wall a little shorter. We walk through a complete scRNA-seq analysis in R using Seurat, and we explain every line of code as we go. You do not need any single-cell background to follow along.

"Don't be scared. Your destiny may keep you warm"

\- *Oasis, Stop Crying Your Heart Out*

## Pre-requisites

This tutorial assumes basic familiarity with R. You should be comfortable running code, installing packages and working with data frames. We will not cover R basics here.

If you are new to R, [R for Data Science](https://r4ds.hadley.nz) is a great place to start.

## Suggested Reading

The data used in this tutorial comes from publicly available datasets from GEO.

- For bulk data: [GSE145429](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE145429) Shen Y, Wang X, Lu J, et al. Reduction of Liver Metastasis Stiffness Improves Response to Bevacizumab in Metastatic Colorectal Cancer. *Cancer Cell*. 2020;37(6):800-817.e7. [doi:10.1016/j.ccell.2020.05.005](https://doi.org/10.1016/j.ccell.2020.05.005)
- For scRNA-seq data: [GSE178318](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178318) Che LH, Liu JW, Huo JP, et al. A single-cell atlas of liver metastases of colorectal cancer reveals reprogramming of the tumor microenvironment in response to preoperative chemotherapy. *Cell Discovery*. 2021;7:80. [doi:10.1038/s41421-021-00312-y](https://doi.org/10.1038/s41421-021-00312-y)

The raw data is not stored in this repository.

# Table of Contents

## [Module 1 – Bulk RNA-seq Analysis](https://idilseker.github.io/rnaseq-tutorial/module1_bulk.html)

1.  [Introduction to bulk transcriptomics](https://idilseker.github.io/rnaseq-tutorial/module1_bulk.html#introduction-to-bulk-transcriptomics)
2.  [Installing and loading packages](https://idilseker.github.io/rnaseq-tutorial/module1_bulk.html#setup-installing-and-loading-packages)
3.  [Expression matrix and quality control](https://idilseker.github.io/rnaseq-tutorial/module1_bulk.html#expression-matrix-and-quality-control)
4.  [Exploratory visualization](https://idilseker.github.io/rnaseq-tutorial/module1_bulk.html#exploratory-visualization)
5.  [Differential expression analysis](https://idilseker.github.io/rnaseq-tutorial/module1_bulk.html#differential-expression-analysis)
6.  [Visualization of DE results](https://idilseker.github.io/rnaseq-tutorial/module1_bulk.html#visualization-of-de-results)
7.  [Functional enrichment analysis](https://idilseker.github.io/rnaseq-tutorial/module1_bulk.html#functional-enrichment-analysis)
8.  [Protein–protein interaction networks](https://idilseker.github.io/rnaseq-tutorial/module1_bulk.html#proteinprotein-interaction-ppi-networks)

## [Module 2 – Single-Cell RNA-seq Analysis](https://idilseker.github.io/rnaseq-tutorial/module2_scrna.html)

1.  [What is single-cell RNA sequencing?](https://idilseker.github.io/rnaseq-tutorial/module2_scrna.html#what-is-single-cell-rna-sequencing)
2.  [Installing and loading packages](https://idilseker.github.io/rnaseq-tutorial/module2_scrna.html#installing-and-loading-packages)
3.  [Loading the Seurat object](https://idilseker.github.io/rnaseq-tutorial/module2_scrna.html#loading-the-seurat-object)
4.  [Quality control and filtering](https://idilseker.github.io/rnaseq-tutorial/module2_scrna.html#quality-control-and-filtering)
5.  [Doublet detection and removal](https://idilseker.github.io/rnaseq-tutorial/module2_scrna.html#doublet-detection-and-removal)
6.  [Normalization](https://idilseker.github.io/rnaseq-tutorial/module2_scrna.html#normalization)
7.  [Highly variable gene selection](https://idilseker.github.io/rnaseq-tutorial/module2_scrna.html#highly-variable-gene-hvg-selection)
8.  [Data scaling](https://idilseker.github.io/rnaseq-tutorial/module2_scrna.html#data-scaling)
9.  [PCA and UMAP](https://idilseker.github.io/rnaseq-tutorial/module2_scrna.html#dimensionality-reduction)
10. [Batch effect correction with Harmony](https://idilseker.github.io/rnaseq-tutorial/module2_scrna.html#batch-effect-correction-with-harmony)
11. [Clustering](https://idilseker.github.io/rnaseq-tutorial/module2_scrna.html#clustering-and-umap-visualization)
12. [Cell type annotation](https://idilseker.github.io/rnaseq-tutorial/module2_scrna.html#cell-type-annotation)
13. [Identifying malignant cells with InferCNV](https://idilseker.github.io/rnaseq-tutorial/module2_scrna.html#identifying-malignant-cells-with-infercnv-optional)
14. [Differential expression in scRNA-seq](https://idilseker.github.io/rnaseq-tutorial/module2_scrna.html#differential-expression-in-scrna-seq)

# Requirements

- R
- RStudio
- Eager to learn ✨

> "*It can be said that we are in need of nothing, but we only need one thing: to be industrious!*"\
> — **Mustafa Kemal Atatürk**

# While Your Code Runs

Some steps take a while. These kept US company, now it's UR turn.

- 🎧 [RNA-seq for Audiophiles](https://open.spotify.com/playlist/2Wyw9l94wxw8K0F8E9Sbs1?si=6244eaa0a727414d "RNA-seq the Tutorial")
- 📚 [RNA-seq for Bookworms](https://www.goodreads.com/review/list/186572073?shelf=rna-seq-the-tutorial&sort=date_added&order=d "Goodreads list")
- 🎬 [RNA-seq for Cinephiles](https://www.imdb.com/list/ls4112305407?ref_=ext_shr_lnk "IMDb list")
- ✨ [RNA-seq for Tutorialworms](https://open.spotify.com/playlist/3MPneoijpxgmurYiNnzt0o?si=7cb25649816f4ddb)

<img src="images/this_is_us.JPG" alt="This is US!" width="543"/>

# Acknowledgments

This tutorial was prepared at the [PİR Integrative Systems Modelling Research Group](https://pirismlab.org/), Department of Bioengineering, Gebze Technical University.

# Contact

Questions and feedback are always welcome. You can open an issue in this repository or reach us at [denizkonak\@gtu.edu.tr](mailto:denizkonak@gtu.edu.tr).

# License

The code shown in the tutorial pages is licensed under the [MIT License](./LICENSE).

The tutorial text and the figures we generated are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

Third-party materials are not covered by these licenses and remain the property of their respective owners. This includes song lyrics, quotes, video clips and images created by others. They are credited where they appear. The datasets used in this tutorial (GSE145429 and GSE178318) belong to their original authors and are not redistributed here.
