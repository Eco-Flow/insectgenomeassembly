# Eco-Flow/insectgenomeassembly: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.2.0dev - [unreleased]

### `Added`

### `Fixed`

### `Dependencies`

### `Deprecated`

## v1.1.0 - [2026-12-09]

Telomeres from the reads (the repeat found before the assembly, the telomeric reads mapped to the final assembly, a warning when the repeat looks wrong), a pipeline test of `--purge_dups`, and a joined version of the final assembly, for review beside it.

### `Added`

- [#20](https://github.com/Eco-Flow/insectgenomeassembly/pull/20) - The Zenodo DOI of the pipeline in the README and the manifest, so that the methods description in the MultiQC report cites it.

- [#23](https://github.com/Eco-Flow/insectgenomeassembly/pull/23) - `--telomere_motif auto`: the telomere repeat found at the ends of the HiFi reads of each sample before the assembly (`find_telomere_motif.py`; output in `reads/telomere_motif/<sample>/`), and used by hifiasm and every telomere step. The default stays `TTAGG`. The test profile now finds the _Vespula germanica_ repeat this way. The usage documentation explains why the repeat matters and how to choose or check it, and the metro map shows the new step.

- [#24](https://github.com/Eco-Flow/insectgenomeassembly/pull/24) - `--telomere_reads auto|always|never`: the HiFi reads with three or more tandem copies of the telomere repeat, classed as head-to-head junctions (what a real fusion looks like), interstitial candidates, satellite next to the telomere or telomere only, with the telomere length per chromosome end (`telomere_satellite_reads.py`, step 1b of the prototype kits); then mapped to the final assembly (minimap2), with each telomere array of the final assembly listed with the reads that land at it (`telomere_read_anchors.py`). `auto` runs it when the final assembly has a telomere array of 2 kb or more inside a sequence. Output in `final/<sample>/qc/telomere_reads/`; the test profile runs it. The metro map shows it as an optional step, "telomere reads (auto)".

- [#25](https://github.com/Eco-Flow/insectgenomeassembly/pull/25) - A note at the top of every Python script that it was generated with the help of Claude (Anthropic).

- [#26](https://github.com/Eco-Flow/insectgenomeassembly/pull/26) - A pipeline test of `--purge_dups` (`tests/purge_dups.nf.test`, #17), which scaffolds the purged contigs and runs only with containers; with conda it checks instead that the pipeline stops at the start. The CI tells the tests their profile in `NFT_PROFILE`. `docs/CONTRIBUTING.md` lists the pipeline tests, with the command to run this one with conda.

- [#27](https://github.com/Eco-Flow/insectgenomeassembly/pull/27) - A warning when the telomere repeat looks wrong, from the HiFi-only primary contigs: when more arrays at contig ends are the wrong way round than ends are capped (the repeat given on the C-rich strand; the warning gives its reverse complement), or when no contig end is capped.

- [#29](https://github.com/Eco-Flow/insectgenomeassembly/pull/29) - A joined version of the final assembly (`final/<sample>/joined/`, #14), for review beside the final assembly, which does not change: each unlocalized piece of 50 kb or more joined to its chromosome where the Hi-C contacts point, telomeres facing out (`joined_assembly.py`), with the evidence for each join (`<sample>.joins.tsv`), a contact map, telomere QC and a warning. `--skip_joined_assembly` turns it off. The metro map has a station for it, and now shows the inputs at the start of their lines, as nf-core metro maps do: the HiFi and Hi-C `fastq` files, the mitogenome FASTA (`--mito_fasta`) and the telomere repeat (`--telomere_motif`).

### `Fixed`

### `Dependencies`

No tool is new or at a new version. The new steps run Python 3.12.2, as in 1.0.0.

### `Deprecated`

## v1.0.0 - [2026-12-07]

Initial release of Eco-Flow/insectgenomeassembly, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- [#1](https://github.com/Eco-Flow/insectgenomeassembly/pull/1) - Stage 1, reads and k-mers: samplesheet of PacBio HiFi files and Hi-C read pairs (`sample,datatype,fastq_1,fastq_2`), with the runs of a sample merged; read QC with NanoPlot (HiFi) and FastQC (Hi-C); k-mer histogram with meryl, GenomeScope2, and a genome size that keeps high-copy satellite (`genome_size_from_hist.py`, from the prototype kits). Test profile on the nf-core/genomeassembler _Arabidopsis thaliana_ 2-Mb data; full test profile on the Darwin Tree of Life _Vespula germanica_ reads.

- [#3](https://github.com/Eco-Flow/insectgenomeassembly/pull/3) - Stage 2a, contigs: hifiasm phased with Hi-C (hap1, hap2, Hi-C primary) for diploid samples and from the HiFi reads alone (`--ploidy 1`: haploid or inbred, `-l0`), telomere motif passed to `--telo-m`; QC of every contig set with seqkit, BUSCO, Merqury (hap1 and hap2 as a pair), telomere-capped ends (`contig_telomeres.py`) and optionally a satellite's share against the reads (`satellite_kmer_fraction.py`); one table per sample and the set to scaffold chosen by rule (`contig_qc_table.py`, from the prototype's `qc_table.py`).

- [#4](https://github.com/Eco-Flow/insectgenomeassembly/pull/4) - Stage 3, Hi-C scaffolding: Hi-C reads mapped to the chosen contig set (bwa-mem2 `-5SP -T0`, pairtools parse, sort, dedup and split); YaHS without contig error correction (the scaffolds) and with it at MAPQ 40 (the candidate cuts for curation); contact maps of the scaffolds and for Juicebox Assembly Tools (YaHS `juicer pre` as a local module, Juicer Tools `pre`). The test profile now uses reads simulated from two chromosomes and the mitogenome of _Vespula germanica_ (diploid, telomere-capped, three contigs per chromosome; Eco-Flow/test-datasets, branch `insectgenomeassembly`), and the stub test covers the haploid path. `--hifiasm_bloom_bits` (hifiasm `-f`; 0 for genomes under 200 Mb) avoids hifiasm's 16-GB bloom filter on small genomes.

- [#5](https://github.com/Eco-Flow/insectgenomeassembly/pull/5) - Stage 4, rule-based curation: telomere arrays and satellite arrays (TRF, satellites chosen by rule or `--satellite_ranges`); Hi-C junction tests, telomere tails and grouping; fusion check and contact maps of Hi-C-linked telomere pairs; the layout by rule in two passes with the chain rule and arm pairs, with its log; unplaced-copy check (minimap2); contact map of the curated layout for Juicebox. The prototype's helpers are copied into `bin/` unchanged, but for one line in `pair_heatmaps.py` that skips its figure when no pair of contigs is long enough to draw (it stopped with an error).

- [#6](https://github.com/Eco-Flow/insectgenomeassembly/pull/6) - Stage 5, finalising: the curated layout applied (YaHS `juicer post`); mitochondrial scaffolds removed (`--mito_fasta`, minimap2); chromosomes named by size from the layout (`rename_by_size.py`); sequence the scaffolded haplotype lacks taken from the other haplotype by rule (`hap2_rescue.py`, read k-mer counts from meryl); contact map and QC of the final assembly (seqkit, telomeres, BUSCO, Merqury, `assembly_compare.py`, `telomere_ideogram.py`).

- [#7](https://github.com/Eco-Flow/insectgenomeassembly/pull/7) - Stage 2b, purge_dups (optional, `--purge_dups`): haplotype duplicates out of the HiFi-only primary contigs (minimap2 read depth, `pbcstat`, `calcuts` or cut-offs from the k-mer homozygous peak with `--purge_dups_cutoffs kmer`, `split_fa`, self-alignment, `purge_dups -2`, `get_seqs -e`: contig ends only), never removing a telomere-capped chromosome end (`purge_keep_telomeres.py`, from the prototype kits); the result is a further contig set, `primary_purged`, in the contig QC.

- [#9](https://github.com/Eco-Flow/insectgenomeassembly/pull/9) - Stage 4, the other haplotype's side of the fusion check (`--haplotype_fusion_check auto|always|never`): telomere arrays inside contigs of either haplotype, with where the other haplotype's flanks align, and the Hi-C-linked capped ends looked up in the other haplotype (minimap2, `haplotype_telomeres.py`, from the prototype kits). `auto` runs it when Hi-C links a pair of capped ends or a telomere array of 2 kb or more sits inside a contig.

- [#10](https://github.com/Eco-Flow/insectgenomeassembly/pull/10) - Release preparation: a metro map of the pipeline; resources for real insect genomes (hifiasm 12 CPUs, 96 GB, 48 h, as the prototype kits needed; more memory for the Python helpers that hold Hi-C contacts); the full test profile removes the mitogenome; the README and methods description for a release.

### `Fixed`

- [#18](https://github.com/Eco-Flow/insectgenomeassembly/pull/18) - With a conda or mamba profile, `--purge_dups` stops the pipeline at the start with a clear message (the nf-core purge_dups modules refuse conda, as purge_dups' conda build crashes), and the test profile no longer turns purge_dups on, so the tests pass with conda too. `PURGED_CONTIGS` compresses with Python, so its output and version report are the same in every environment.

- [#13](https://github.com/Eco-Flow/insectgenomeassembly/pull/13) - The temporary files of `pairtools sort` and Juicer Tools `pre` go to the task's work directory, not `/tmp`. On the full test (_V. germanica_, DToL reads) `pairtools sort` filled a cluster node's `/tmp`.

### `Dependencies`

| Dependency     | Old version | New version |
| -------------- | ----------- | ----------- |
| `busco`        |             | 6.1.0       |
| `bwa-mem2`     |             | 2.3         |
| `coreutils`    |             | 9.5         |
| `fastqc`       |             | 0.13.0      |
| `genomescope2` |             | 2.1.0       |
| `gfatools`     |             | 0.5         |
| `hifiasm`      |             | 0.25.0      |
| `juicertools`  |             | 2.20.00     |
| `merqury`      |             | 1.3         |
| `meryl`        |             | 1.4.1       |
| `minimap2`     |             | 2.30        |
| `multiqc`      |             | 1.35        |
| `nanoplot`     |             | 1.48.0      |
| `pairtools`    |             | 1.1.3       |
| `purge_dups`   |             | 1.2.6       |
| `python`       |             | 3.12.2      |
| `samtools`     |             | 1.25        |
| `seqkit`       |             | 2.13.0      |
| `trf`          |             | 4.09.1      |
| `yahs`         |             | 1.2.2       |

### `Deprecated`
