# Eco-Flow/insectgenomeassembly: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0.0dev - [unreleased<!-- TODO nf-core: replace with date on release -->]

Initial release of Eco-Flow/insectgenomeassembly, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- [#1](https://github.com/Eco-Flow/insectgenomeassembly/pull/1) - Stage 1, reads and k-mers: samplesheet of PacBio HiFi files and Hi-C read pairs (`sample,datatype,fastq_1,fastq_2`), with the runs of a sample merged; read QC with NanoPlot (HiFi) and FastQC (Hi-C); k-mer histogram with meryl, GenomeScope2, and a genome size that keeps high-copy satellite (`genome_size_from_hist.py`, from the prototype kits). Test profile on the nf-core/genomeassembler _Arabidopsis thaliana_ 2-Mb data; full test profile on the Darwin Tree of Life _Vespula germanica_ reads.

### `Fixed`

### `Dependencies`

| Dependency     | Old version | New version |
| -------------- | ----------- | ----------- |
| `coreutils`    |             | 9.5         |
| `fastqc`       |             | 0.13.0      |
| `genomescope2` |             | 2.1.0       |
| `meryl`        |             | 1.4.1       |
| `multiqc`      |             | 1.35        |
| `nanoplot`     |             | 1.48.0      |
| `python`       |             | 3.12.2      |

### `Deprecated`
