# Eco-Flow/insectgenomeassembly: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0.0dev - [unreleased<!-- TODO nf-core: replace with date on release -->]

Initial release of Eco-Flow/insectgenomeassembly, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- [#1](https://github.com/Eco-Flow/insectgenomeassembly/pull/1) - Stage 1, reads and k-mers: samplesheet of PacBio HiFi files and Hi-C read pairs (`sample,datatype,fastq_1,fastq_2`), with the runs of a sample merged; read QC with NanoPlot (HiFi) and FastQC (Hi-C); k-mer histogram with meryl, GenomeScope2, and a genome size that keeps high-copy satellite (`genome_size_from_hist.py`, from the prototype kits). Test profile on the nf-core/genomeassembler _Arabidopsis thaliana_ 2-Mb data; full test profile on the Darwin Tree of Life _Vespula germanica_ reads.

- [#3](https://github.com/Eco-Flow/insectgenomeassembly/pull/3) - Stage 2a, contigs: hifiasm phased with Hi-C (hap1, hap2, Hi-C primary) for diploid samples and from the HiFi reads alone (`--ploidy 1`: haploid or inbred, `-l0`), telomere motif passed to `--telo-m`; QC of every contig set with seqkit, BUSCO, Merqury (hap1 and hap2 as a pair), telomere-capped ends (`contig_telomeres.py`) and optionally a satellite's share against the reads (`satellite_kmer_fraction.py`); one table per sample and the set to scaffold chosen by rule (`contig_qc_table.py`, from the prototype's `qc_table.py`).

### `Fixed`

### `Dependencies`

| Dependency     | Old version | New version |
| -------------- | ----------- | ----------- |
| `coreutils`    |             | 9.5         |
| `fastqc`       |             | 0.13.0      |
| `busco`        |             | 6.1.0       |
| `genomescope2` |             | 2.1.0       |
| `gfatools`     |             | 0.5         |
| `hifiasm`      |             | 0.25.0      |
| `merqury`      |             | 1.3         |
| `meryl`        |             | 1.4.1       |
| `multiqc`      |             | 1.35        |
| `nanoplot`     |             | 1.48.0      |
| `python`       |             | 3.12.2      |
| `seqkit`       |             | 2.13.0      |

### `Deprecated`
