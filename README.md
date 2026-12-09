# NHPABC

[![GitHub stars](https://img.shields.io/github/stars/3DC-STAR-Anthony/NHPABC?style=flat&logo=github)](https://github.com/3DC-STAR-Anthony/NHPABC/stargazers)
[![GitHub forks](https://img.shields.io/github/forks/3DC-STAR-Anthony/NHPABC?style=flat&logo=github)](https://github.com/3DC-STAR-Anthony/NHPABC/forks)
[![DOI](https://img.shields.io/badge/DOI-10.1016%2Fj.cell.2026.07.045-blue)](https://doi.org/10.1016/j.cell.2026.07.045)
[![Interactive Atlas](https://img.shields.io/badge/Interactive_Atlas-NHPABC-green)](https://db.cngb.org/stomics/nhpabc/)
[![CNGB Data](https://img.shields.io/badge/CNGB-CNP0004459-orange)](https://db.cngb.org/search/project/CNP0004459)
[![License](https://img.shields.io/github/license/3DC-STAR-Anthony/NHPABC)](https://github.com/3DC-STAR-Anthony/NHPABC/blob/main/LICENSE)

> **NHPABC**: a multimodal **N**on-**H**uman **P**rimate **A**ging **B**rain **C**ell atlas across the adult macaque lifespan.

High-throughput single-cell omics of non-human primate brain tissue provides a powerful platform to investigate the molecular basis of brain aging. Here, we present a comprehensive transcriptomic and chromatin accessibility atlas of **2,955,873 nuclei** from eight brain regions of **23 female cynomolgus macaques** spanning the adult lifespan, including exceptionally old individuals.

Our analyses reveal dynamic, cell-subtype- and region-specific age-related changes in core brain functions, including synaptic communication and axon myelination. We identify multicellular networks in the pons and medulla as a previously unrecognized hotspot of primate brain aging, highlighting white matter vulnerability as a central feature of aging.

Integration with human brain aging and neurodegeneration datasets reveals both shared and divergent molecular mechanisms. We further define transcription factors and age-related chromatin remodeling programs linked to longevity and neurodegeneration. This spatiotemporal atlas establishes a foundational framework for understanding the cellular and regulatory architecture of primate brain aging and its links to disease.

<p align="center">
<img width="7200" height="7200" alt="GA_Final" src="https://github.com/user-attachments/assets/214ca59a-b25d-4cc9-9d3e-3b1649507ac4" />
</p>

---

## 🔗 Quick Links

| Resource | Link |
| --- | --- |
| **Paper** | *Cell*, 2026 — [https://doi.org/10.1016/j.cell.2026.07.045](https://doi.org/10.1016/j.cell.2026.07.045) |
| **Interactive atlas** | NHPABC Web Portal — [https://db.cngb.org/stomics/nhpabc/](https://db.cngb.org/stomics/nhpabc/) |
| **Raw sequencing data** | CNGB Nucleotide Sequence Archive — [CNP0004459](https://db.cngb.org/search/project/CNP0004459) |
| **Stereo-seq raw data** | CNGB Nucleotide Sequence Archive — [CNP0002035](https://db.cngb.org/search/project/CNP0002035) |
| **Processed Stereo-seq & supplementary tables** | Zenodo — [10.5281/zenodo.20482871](https://doi.org/10.5281/zenodo.20482871) |
| **Issue tracker** | [GitHub Issues](https://github.com/3DC-STAR-Anthony/NHPABC/issues) |

---

## 📁 Repository Structure

Scripts and utilities are organized by analytical function rather than by figure number, making it easier to locate and reuse code.

```text
NHPABC/
├── 01_预处理与质控/          # Preprocessing & QC
│   ├── DoubletFinder, emptyDrops, CellBender
│   ├── MT / gene-count filtering
│   └── QC visualization scripts
├── 02_细胞注释/              # Cell annotation
│   ├── Cell-type and subtype annotation per brain region
│   └── Marker gene mapping (PFC, hippocampus, striatum, etc.)
├── 03_多组学整合/            # Multi-omic integration
│   ├── DORC / FigR / Signac anchor integration
│   ├── optMatch pairing and RNA-ATAC correlation
│   └── Joint UMAP / coverage plots
├── 04_细胞通讯/              # Cell–cell communication
│   ├── CellChat (build / inference / comparison / plotting)
│   ├── CellPhoneDB and MDS/UMAP analysis
│   └── CCI statistics and Mfuzz
├── 05_伪时间与轨迹/          # Pseudotime & trajectory
│   ├── kNN stimulus-response time
│   └── Lineage / state inference
├── 06_差异表达与富集/        # Differential expression & enrichment
│   ├── MAST, age coefficient calculation
│   ├── GO / KEGG / GSEA and Metascape
│   └── Disease signature gene analysis
├── 07_染色质与motif/         # Chromatin & motif
│   ├── ATAC QC / Arrow files, bigWig merging
│   ├── SCENIC / GRN inference and motif scanning
│   └── Peak-age correlation analysis
├── 08_遗传与GWAS/            # Genetics & GWAS
│   ├── SCAVENGE trait enrichment
│   ├── LDSC (munge_sumstats / make_annot / h2-cts)
│   └── SNP-to-peak mapping
├── 09_绘图与配色/            # Plotting & color schemes
│   ├── Templates: Bar / Vln / Feature / Dot / Box / Volcano / Heatmap
│   └── Project color dictionary and module scoring
├── 10_通用工具/              # General utilities
│   ├── Path lists, useful commands, helper functions
│   └── Disease gene lists and shared R utilities
└── 11_数据上传与网站/        # Data upload & website
    ├── CNGB upload scripts and checklists
    ├── md5 checksum generation
    └── Web-atlas data construction
```

> **Note:** Some script filenames include Chinese characters reflecting the original working language of the project. Each reorganized script in `Script_2026/NHPABC` contains a standard file header indicating its category, purpose, and original path.

---

## 📚 Citation

If you use code or data from this repository, please cite:

> Zhang, X., Lai, G., Guo, X., Ma, W., Yuan, Y., Zhang, H., Zhang, B., Fan, P., Liu, X., Guo, P., et al. (2026). Multimodal brain cell atlas across the adult macaque lifespan. *Cell* 189, 1–24.  
> DOI: [10.1016/j.cell.2026.07.045](https://doi.org/10.1016/j.cell.2026.07.045)

---

## 📬 Contact

For questions about the study or data access, please contact the corresponding authors:

- Xiangyu Guo — [guosapphire@jnu.edu.cn](mailto:guosapphire@jnu.edu.cn)
- Xiaojiang Li — [xjli33@jnu.edu.cn](mailto:xjli33@jnu.edu.cn)
- Chuanyu Liu — [liuchuanyu@genomics.cn](mailto:liuchuanyu@genomics.cn)
- Yiwei Lai — [laiyiwei@genomics.cn](mailto:laiyiwei@genomics.cn)
- Miguel A. Esteban (lead contact) — [miguelesteban@genomics.cn](mailto:miguelesteban@genomics.cn)
- Mingyuan Liu — [liumy@jlu.edu.cn](mailto:liumy@jlu.edu.cn)

For code-specific issues, please open a [GitHub Issue](https://github.com/3DC-STAR-Anthony/NHPABC/issues).

---

## 📄 License

This project is released under the [MIT License](LICENSE) *(update if different)*.
