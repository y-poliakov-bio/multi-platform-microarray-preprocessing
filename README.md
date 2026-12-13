# Multi-Platform Microarray Preprocessing Pipeline
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25168135.svg)](https://doi.org/10.5281/zenodo.25168135)

Platform-specific preprocessing of six placenta GEO series on four microarray
platforms (Affymetrix, Illumina, ABI, Agilent). The pipeline goes from the raw
GEO files to one gene-level matrix per series: rows are Entrez IDs of
protein-coding genes, columns are the samples with `should_be_processed == TRUE`
in `phenodata_placenta_1_2.tsv`.

The raw files and the results are both in the repository, so the pipeline runs
offline and every run can be checked against the committed results.

## Run

From the project root, with R 4.6:

```
Rscript run_pipeline.R
```

`run_pipeline.R` does three things:

1. `renv::restore()` installs the package versions in `renv.lock` (R 4.6.2,
   Bioconductor 3.23) into the project library. renv activates itself through
   `.Rprofile`. On a new machine the first run downloads the packages; later
   runs find them installed.
2. `extract_raw_data.R` unpacks `data/raw/<platform>/<dataset>.tar.xz` into
   `data/extracted/<platform>/<dataset>/` (git-ignored).
3. The six scripts in `platform-specific-preprocessing/` write
   `data/results/<dataset>_preprocessed_gene-level_matrix.tsv`.

Reproducibility check: after a run, `git status` shows no change in
`data/results/`.

The Affymetrix scripts need the Brainarray Entrez CDF package
`hgu133plus2hsentrezgcdf` 1.87.1. It is not on CRAN or Bioconductor, so it is
shipped as source in `platform-specific-preprocessing/affymetrix_cdfs/`. The
scripts install it from there when it is missing, and renv is set to ignore it.

## Datasets

| Dataset | Platform | Raw archive contents | Arrays normalized | Samples in result |
|---|---|---|---|---|
| GSE9984 | Affymetrix GPL570 | 12 CEL files | 12 | 8 |
| GSE122214 | Affymetrix GPL570 | 8 CEL files | 8 | 4 |
| GSE37901 | Affymetrix GPL570 | 4 CEL files | 4 | 4 |
| GSE100051 | Illumina GPL10558 | `GSE100051_non-normalized.txt`, `GPL10558.annot` | 54 | 49 |
| GSE28551 | ABI GPL2986 | 37 TXT files, `GPL2986.annot` | 37 | 16 |
| GSE93520 | Agilent GPL6480 | 44 TXT files (Feature Extraction), `GPL6480.annot` | 44 | 36 |

## Flow

Common to all platforms: every array of the series is normalized, including the
samples that are left out of the result. Probes are filtered before
normalization, and the left-out samples are dropped only at the end.

| Dataset | Recipe |
|---|---|
| GSE9984, GSE122214, GSE37901 (Affymetrix GPL570) | `affy::rma` with the Brainarray Entrez CDF 1.87.1 on all CEL files; protein-coding genes |
| GSE100051 (Illumina GPL10558) | `limma::neqc` on all 54 arrays; probes with detection p <= 0.05 in every sample of at least one trimester; Entrez from the GPL annotation, probes with several genes dropped; highest-mean probe per gene; protein-coding genes |
| GSE28551 (ABI GPL2986) | probes with S_N >= 3 in more than half of the 37 arrays; log2 + quantile normalization; Entrez from the GPL annotation, probes with several genes dropped; highest-mean probe per gene; protein-coding genes |
| GSE93520 (Agilent GPL6480) | spots with `gIsWellAboveBG == 1` and `gIsFeatNonUnifOL == 0` in the first array only (GSM2453819); log2 `gMedianSignal` + quantile normalization over all 44; replicate spots averaged; Entrez from the GPL annotation (first gene of probes with several genes); highest-mean probe per gene; protein-coding genes |

Protein-coding genes are the Entrez IDs with `GENETYPE == "protein-coding"` in
`org.Hs.eg.db` (version pinned in `renv.lock`).

## Data provenance

- CEL and TXT files: the GEO supplementary `<dataset>_RAW.tar` of each series,
  unpacked and gunzipped. GSE100051: the supplementary file
  `GSE100051_non-normalized.txt.gz`, gunzipped.
- `GPL*.annot`: the GEO platform annotation files (`GPL<id>.annot.gz`,
  annotation date Aug 09 2016), gunzipped.
- Each `.tar.xz` holds only these files, with no folders.

## Data sources

All raw data come from NCBI GEO. NCBI places no restrictions on the use or
distribution of GEO data, but submitters may hold rights in their data; see the
[NCBI disclaimer](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html). The
files are redistributed here unchanged (only unpacked and recompressed) so the
pipeline can run offline. If you use them, cite the original study of each series:

| Series | Original publication |
|---|---|
| [GSE9984](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE9984) | Mikheev AM et al. Reprod Sci 2008;15(9):866-77. [doi:10.1177/1933719108322425](https://doi.org/10.1177/1933719108322425) |
| [GSE122214](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE122214) | Zhao L et al. Reprod Biol Endocrinol 2019;17(1):50. [doi:10.1186/s12958-019-0494-7](https://doi.org/10.1186/s12958-019-0494-7) |
| [GSE37901](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE37901) | Uusküla L et al. PLoS One 2012;7(11):e49248. [doi:10.1371/journal.pone.0049248](https://doi.org/10.1371/journal.pone.0049248) |
| [GSE100051](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE100051) | Soncin F et al. Development 2018;145(2). [doi:10.1242/dev.156273](https://doi.org/10.1242/dev.156273) |
| [GSE28551](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE28551) | Sitras V et al. PLoS One 2012;7(3):e33294. [doi:10.1371/journal.pone.0033294](https://doi.org/10.1371/journal.pone.0033294) |
| [GSE93520](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE93520) | Zhang B et al. J Cancer 2017;8(14):2793-2801. [doi:10.7150/jca.19787](https://doi.org/10.7150/jca.19787) |

## Citation and licence

Cite this pipeline as [doi:10.5281/zenodo.25168135](https://doi.org/10.5281/zenodo.25168135) (all versions), with the metadata in [`CITATION.cff`](CITATION.cff) (GitHub
shows it under "Cite this repository").

The code is under the [MIT licence](LICENSE). The GEO data in `data/raw/` and the
bundled Brainarray CDF package (LGPL) keep their own terms.
