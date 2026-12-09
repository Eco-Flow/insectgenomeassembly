# Eco-Flow/insectgenomeassembly

[![Open in GitHub Codespaces](https://img.shields.io/badge/Open_In_GitHub_Codespaces-black?labelColor=grey&logo=github)](https://github.com/codespaces/new/Eco-Flow/insectgenomeassembly)
[![GitHub Actions CI Status](https://github.com/Eco-Flow/insectgenomeassembly/actions/workflows/nf-test.yml/badge.svg)](https://github.com/Eco-Flow/insectgenomeassembly/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://github.com/Eco-Flow/insectgenomeassembly/actions/workflows/linting.yml/badge.svg)](https://github.com/Eco-Flow/insectgenomeassembly/actions/workflows/linting.yml)[![Cite with Zenodo](http://img.shields.io/badge/DOI-10.5281/zenodo.24949949-1073c8?labelColor=000000)](https://doi.org/10.5281/zenodo.24949949)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A525.10.4-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.2.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.2.2)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)
[![Launch on Seqera Platform](https://img.shields.io/badge/Launch%20%F0%9F%9A%80-Seqera%20Platform-%234256e7)](https://cloud.seqera.io/launch?pipeline=https://github.com/Eco-Flow/insectgenomeassembly)

## Introduction

**Eco-Flow/insectgenomeassembly** is a bioinformatics pipeline that assembles chromosome-level genomes from PacBio HiFi and Hi-C reads, built for insect genomes. Contigs are scaffolded with Hi-C and the scaffolds are curated by explicit rules rather than by eye: a telomere-capped contig end is a chromosome end, every join needs Hi-C support, and every cut, join and refused join is logged with its evidence. The original scripts are on the [`prototype`](https://github.com/Eco-Flow/insectgenomeassembly/tree/prototype) branch.

![Eco-Flow/insectgenomeassembly metro map](docs/images/metro_map.png)

The pipeline runs these steps:

1. Merge the sequencing runs of each sample ([`cat`](https://www.gnu.org/software/coreutils/))
2. Read QC: HiFi reads ([`NanoPlot`](https://github.com/wdecoster/NanoPlot)), Hi-C reads ([`FastQC`](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/))
3. k-mer profile of the HiFi reads ([`meryl`](https://github.com/marbl/meryl)), genome size and heterozygosity ([`GenomeScope2`](https://github.com/tbenavi1/genomescope2.0)), and a genome size that keeps high-copy satellite
4. Optionally, the telomere repeat found at the ends of the HiFi reads (`--telomere_motif auto`)
5. Contig assembly ([`hifiasm`](https://github.com/chhylp123/hifiasm)): phased with Hi-C for a diploid sample (hap1, hap2), and from the HiFi reads alone; optionally with haplotype duplicates purged from the latter ([`purge_dups`](https://github.com/dfguan/purge_dups))
6. QC of every contig set ([`seqkit`](https://bioinf.shenwei.me/seqkit/), [`BUSCO`](https://busco.ezlab.org/), [`Merqury`](https://github.com/marbl/merqury), telomere-capped ends, optionally a satellite's share against the reads), and the set to scaffold chosen by rule
7. Hi-C mapping ([`bwa-mem2`](https://github.com/bwa-mem2/bwa-mem2), [`pairtools`](https://github.com/open2c/pairtools)), scaffolding ([`YaHS`](https://github.com/c-zhou/yahs)) and contact maps for Juicebox ([`Juicer Tools`](https://github.com/aidenlab/juicer))
8. Rule-based curation: telomere arrays, satellite arrays ([`TRF`](https://github.com/Benson-Genomics-Lab/TRF)), cuts and joins tested against the Hi-C contact curve, grouping, a fusion check of Hi-C-linked telomere-capped ends (in the other haplotype too, when there is something to check), the layout by rule with a log of every decision, and a contact map of the layout for review in Juicebox
9. Finalising: the layout applied, mitochondrial scaffolds removed ([`minimap2`](https://github.com/lh3/minimap2)), chromosomes named by size, sequence the scaffolded haplotype lacks rescued from the other, a final contact map, and the final QC; optionally, the HiFi reads that carry the telomere repeat mapped to the final assembly, to check fusions and telomere arrays inside chromosomes read by read (`--telomere_reads`, by default when the final assembly has such an array); and beside it, a joined version, with each unlocalized piece joined to its chromosome where the Hi-C contacts point, for review
10. Present QC ([`MultiQC`](http://multiqc.info/))

Planned for later versions (see the [roadmap](https://github.com/Eco-Flow/insectgenomeassembly/issues/21)): carrying an existing annotation across ([`Liftoff`](https://github.com/agshumate/Liftoff)), a read-level telomere check, finalising from a layout reviewed in Juicebox, and a route for PacBio CLR reads.

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/get_started/environment_setup/overview) on how to set-up Nextflow. Make sure to [test your setup](https://nf-co.re/docs/get_started/run-your-first-pipeline) with `-profile test` before running the workflow on actual data.

First, prepare a samplesheet that lists the reads of each sample:

`samplesheet.csv`:

```csv
sample,datatype,fastq_1,fastq_2
species_a,pacbio_hifi,species_a_hifi_run1.fastq.gz,
species_a,pacbio_hifi,species_a_hifi_run2.fastq.gz,
species_a,hic,species_a_hic_R1.fastq.gz,species_a_hic_R2.fastq.gz
```

Each row is one PacBio HiFi file, or one pair of Hi-C files (read 1 and read 2 on the same row). Sequencing providers often send several files of each type, one for each SMRT Cell or sequencing lane: list each on its own row with the same sample name, and the pipeline joins them. Every sample needs HiFi reads. The [usage documentation](docs/usage.md#samplesheet-input) explains the samplesheet with a worked example.

Now, you can run the pipeline using:

```bash
nextflow run Eco-Flow/insectgenomeassembly \
   -profile <docker/singularity/.../institute> \
   --input samplesheet.csv \
   --outdir <OUTDIR>
```

> [!IMPORTANT]
> Check the telomere repeat of your species. The default, `--telomere_motif TTAGG`, is the common insect repeat, but many insects have another, and with the wrong one the pipeline finds no telomeres, which the curation relies on. Give the repeat with `--telomere_motif`, or `--telomere_motif auto` to find it in the HiFi reads; see [the telomere repeat](docs/usage.md#the-telomere-repeat-an-important-choice) in the usage documentation.

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/running/run-pipelines#using-parameter-files).

## Credits

Eco-Flow/insectgenomeassembly was originally written by Chris Wyatt.

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](docs/CONTRIBUTING.md).

## Citations

If you use Eco-Flow/insectgenomeassembly for your analysis, please cite it using the following doi: [10.5281/zenodo.24949949](https://doi.org/10.5281/zenodo.24949949). It always points to the latest release; the DOI of release 1.0.0 is [10.5281/zenodo.24949950](https://doi.org/10.5281/zenodo.24949950).

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
