# HEOSCHMA

**Analysis code accompanying the manuscript**

### *A single-cell atlas of histone modifications in human early organogenesis*

## 1. Overview

HEOSCHMA provides analysis scripts for single-cell histone modification profiling during early human organogenesis. The study profiles H3K27ac, H3K4me3, H3K4me1, and H3K27me3 in human embryos at post-conception weeks (PCW) 4–6, with complementary analyses of human fetal choroid plexus and cardiac development.

The workflows include [ArchR](https://doi.org/10.1038/s41588-021-00790-6) processing of scCUT&Tag data, [Seurat](https://doi.org/10.1016/j.cell.2019.05.031)/Signac analysis of transcriptomic and multiome data, and [Pando](https://doi.org/10.1038/s41586-022-05279-8) inference of gene regulatory networks. Additional scripts analyze RARB-variant human fetal cardiac samples and cardiac-specific *Nudc* deletion in mouse embryos. These analyses accompany the investigation of transcription factor programs, including OTX2/TEAD1 in choroid plexus epithelium and RARB–NUDC regulation during cardiogenesis.

## 2. Repository contents

| Script | Analysis |
| --- | --- |
| [cellranger_run.sh](cellranger_run.sh) | Cell Ranger gene-expression counting for human fetal cardiac libraries in a Slurm environment. |
| [CUT&Tag.sh](CUT%26Tag.sh) | RARB CUT&Tag data processing. |
| [fig1_scCUT&Tag_run.R](fig1_scCUT%26Tag_run.R) | ArchR processing of four PCW6 histone marks. |
| [fig1_plotting.R](fig1_plotting.R) | Histone-mark atlas visualization. |
| [fig2.R](fig2.R) | Chromatin-state embeddings and composition plots from the processed regulon/peak object. |
| [fig2.sh](fig2.sh) | deepTools signal matrices and profiles over the supplied promoter regions. |
| [fig3.R](fig3.R) | PCW4 H3K27ac cell embeddings, fragment-length distributions, and processed PCW6 peak annotations. |
| [fig4_online_mouse_chp.R](fig4_online_mouse_chp.R) | Reanalysis of public mouse choroid plexus scRNA-seq from GSE168704 and preparation of the reference used by the human multiome analysis. |
| [fig4_chp.R](fig4_chp.R) | PCW11 human choroid plexus multiome data analysis. |
| [fig5.R](fig5.R) | Heart GRNs,  and within-cell-type subsampling for SHF and cardiomyocytes. |
| [fig6_rarb_scRNA.R](fig6_rarb_scRNA.R) | Human RARB-variant/control cardiac RNA analysis. |
| [fig6_rarb_cuttag.R](fig6_rarb_cuttag.R) | ArchR processing of RARB scCUT&Tag. |
| [fig7_scRNA.R](fig7_scRNA.R) | E8.5/E9.5 mouse *Nudc* cKO/control scRNA-seq. |
| [online_scRNA.R](online_scRNA.R) | Processing of the public human embryonic scRNA-seq reference GSE157329. |

Supporting files:

- [functions_server.R](functions_server.R): shared palettes and ArchR matrix utilities.
- [fig5_pando_functions.R](fig5_pando_functions.R): Pando inference, network export, and subsampling helpers.
- [config.R](config.R): Figure 3 project paths, random seed, thread count, and genome setting.

The scripts contain figure-specific analysis steps. Several start from processed ArchR/Seurat objects or exported tables; they do not constitute a single pipeline that regenerates every manuscript panel from FASTQ files.

## 3. Requirements

### R environment

The manuscript reports the following core versions:

| Software | Version reported in Methods |
| --- | --- |
| R | 4.2.1 |
| Seurat | 4.4.0 |
| ArchR | 1.0.3 |
| Pando | 0.5.1 |
| Harmony | 1.1.0 |
| DoubletFinder | 2.0.3 |

Install the dependencies needed for the selected workflow:

| Workflow | Main R packages |
| --- | --- |
| Histone and RARB scCUT&Tag | `ArchR`, `chromVAR`, `Seurat`, `tidyverse`, `rhdf5`, `cowplot` |
| PCW11 and public choroid plexus | `Seurat`, `Signac`, `ArchR`, `harmony`, `homologene`, `Nebulosa`, `ggrastr`, `pheatmap`, `cowplot`, `ggsci`, `tidyverse`, `magrittr`, `patchwork` |
| Pando GRN | `ArchR`, `Signac`, `Seurat`, `Pando`, `chromVARmotifs`, `EnsDb.Hsapiens.v86`, `BSgenome.Hsapiens.UCSC.hg38`, `doParallel`, `foreach`, `igraph`, `ggraph` |
| Human cardiac RNA | `Seurat`, `DoubletFinder`, `harmony`, `tidyverse`, `magrittr`, `patchwork`, `Nebulosa`, `ggrastr`, `ggrepel`, `ggpubr`, `ggsci`, `AnnotationDbi`, `GO.db`, `org.Hs.eg.db` |
| Mouse cardiac RNA | `Seurat`, `DoubletFinder`, `harmony`, `homologene`, `magrittr`, `dplyr`, `ggplot2`, `ggrepel`, `ggalluvial`, `ggsci` |
| Public human RNA reference | `Seurat`, `tidyverse`, `magrittr`, `readxl` |

Use the installation instructions for [ArchR](https://www.archrproject.com/), [Signac](https://stuartlab.org/signac/), [Pando](https://github.com/quadbio/Pando), [chromVARmotifs](https://github.com/GreenleafLab/chromVARmotifs), and [DoubletFinder](https://github.com/chris-mcginnis-ucsf/DoubletFinder), selecting versions compatible with the reported environment. The scripts use Seurat 4 assay access and the older DoubletFinder `paramSweep_v3()`/`doubletFinder_v3()` APIs; installing the latest releases is not an equivalent environment.

Motif analysis uses CIS-BP v2: ArchR specifies `motifSet = "cisbp", version = 2`. See [Weirauch et al., Cell (2014)](https://doi.org/10.1016/j.cell.2014.08.009) for the CIS-BP resource.

No `renv.lock` or Conda environment specification is included. The version table records the manuscript environment; it is not a claim that the current scripts have been tested with every dependency at those versions.

### Command-line tools and references

The shell workflows require Bash, Cell Ranger, FastQC, MultiQC, fastp, Bowtie2, samtools, Picard, deepTools, and MACS2 as appropriate. Slurm directives and Conda environment names should be adapted to the computing system. The manuscript reports Cell Ranger 8.0.1, FastQC 0.12.1, fastp 0.23.4, Bowtie2 2.5.0 for RARB CUT&Tag, Picard 2.2.4 for scCUT&Tag preprocessing, deepTools 3.5.5, and MACS2 2.2.7.1.

Human chromatin workflows use hg38/GRCh38. The mouse RNA workflow uses matrices aligned to GRCm39 as described in Methods. Supply the appropriate reference indices and preserve the original reference/version information with each dataset. Signac fragment files must have matching tabix indexes.

## 4. Data availability

Raw sequencing data and large intermediate objects are distributed separately from the code. Consult the manuscript's data-availability statement for sample-level assignments and access procedures.

| Resource | Accession |
| --- | --- |
| Study project | [PRJCA038260](https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA038260) |
| Human datasets listed in the manuscript | [HRA011491](https://ngdc.cncb.ac.cn/gsa-human/browse/HRA011491), [HRA011487](https://ngdc.cncb.ac.cn/gsa-human/browse/HRA011487), [HRA011030](https://ngdc.cncb.ac.cn/gsa-human/browse/HRA011030) |
| Mouse cardiogenic-region scRNA-seq | [CRA025584](https://ngdc.cncb.ac.cn/gsa/browse/CRA025584) |
| Public human embryonic scRNA-seq reference | [GSE157329](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157329) |
| Public mouse choroid plexus reference | [GSE168704](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE168704) |
| Public human fetal-heart chromatin reference | [GSE181346](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE181346) |

## 5. Citation

Please cite the accompanying manuscript and the methods used for the selected analysis. Repository citation metadata is available in [CITATION.cff](https://github.com/summus-kong/HEOSCHMA/blob/main/CITATION.cff). The journal reference and DOI can be added when available.

```bibtex
@misc{heoschma2026,
  author = {The HEOSCHMA authors},
  title  = {HEOSCHMA: Analysis code for a single-cell histone modification atlas},
  year   = {2026},
  url    = {https://github.com/summus-kong/HEOSCHMA}
}
```

Key method references:

- Granja JM, et al. ArchR is a scalable software package for integrative single-cell chromatin accessibility analysis. *Nature Genetics* (2021). [doi:10.1038/s41588-021-00790-6](https://doi.org/10.1038/s41588-021-00790-6).
- Stuart T, et al. Comprehensive Integration of Single-Cell Data. *Cell* (2019). [doi:10.1016/j.cell.2019.05.031](https://doi.org/10.1016/j.cell.2019.05.031).
- Fleck JS, et al. Inferring and perturbing cell fate regulomes in human brain organoids. *Nature*. [doi:10.1038/s41586-022-05279-8](https://doi.org/10.1038/s41586-022-05279-8).
- Korsunsky I, et al. Fast, sensitive and accurate integration of single-cell data with Harmony. *Nature Methods* (2019). [doi:10.1038/s41592-019-0619-0](https://doi.org/10.1038/s41592-019-0619-0).
- McGinnis CS, et al. DoubletFinder: Doublet Detection in Single-Cell RNA Sequencing Data Using Artificial Nearest Neighbors. *Cell Systems* (2019). [doi:10.1016/j.cels.2019.03.003](https://doi.org/10.1016/j.cels.2019.03.003).
- Kaya-Okur HS, et al. CUT&Tag for efficient epigenomic profiling of small samples and single cells. *Nature Communications* (2019). [doi:10.1038/s41467-019-09982-5](https://doi.org/10.1038/s41467-019-09982-5).

## 6. License

The code is distributed under the repository's [MIT License](https://github.com/summus-kong/HEOSCHMA/blob/main/LICENSE). Sequencing data and other study materials are subject to the terms specified by their source archives and the manuscript.
