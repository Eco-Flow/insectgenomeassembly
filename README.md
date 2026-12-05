# Prototype: the Myriad reassembly kits

This branch holds the shell scripts and Python helpers that the [Eco-Flow/insectgenomeassembly](https://github.com/Eco-Flow/insectgenomeassembly) Nextflow pipeline is being ported from. They were written in October–November 2026 to reassemble five social wasp genomes from PacBio and Hi-C reads on UCL's Myriad cluster (SGE, Apptainer). The pipeline itself is developed on `dev`; this branch is a fixed reference and is not developed further.

Each kit is self-contained: copy it to the cluster, edit `scripts/config.sh`, and submit the steps in order with `qsub`. The kits share one set of helpers (identical across kits where present); the shell scripts and `config.sh` differ by species.

| Folder | Species | Reads | Contig assembly |
|---|---|---|---|
| `kits/Bjuncea` | *Belonogaster juncea* | PacBio HiFi, Omni-C | hifiasm, Hi-C phased (hap1/hap2) |
| `kits/Lflavolineata` | *Liostenogaster flavolineata* | PacBio HiFi (pooled wasps), Omni-C | hifiasm; Flye on HiFi for comparison |
| `kits/Pdominula` | *Polistes dominula* | PacBio CLR subreads, Omni-C | Flye `--pacbio-raw`, then purge_dups |
| `kits/Vcrabro` | *Vespa crabro* (Darwin Tree of Life data) | PacBio HiFi, Arima Hi-C | hifiasm |
| `kits/Vgermanica` | *Vespula germanica* (Darwin Tree of Life data) | PacBio HiFi, Arima Hi-C | hifiasm |

Also here: `other_species_telomeres/` (scripts that screen published assemblies for telomere arrays at chromosome ends and scaffolding gaps) and `report_tools/` (scripts for summary tables and figures).

Input data, reference files and results are not included.

## Steps

| Step | Script | Tools | Helpers |
|---|---|---|---|
| 0 | `00_setup.sh` | pulls containers, fetches reads (checked against ENA md5), BUSCO lineage | |
| 1 | `01_kmers.sh` | meryl (k = 21), GenomeScope2 | `genome_size_from_hist.py` (size keeping every k-mer, including satellite), `satellite_kmer_fraction.py` |
| 1b | `01b_telomere_reads.sh` | minimap2 | `telomere_satellite_reads.py` |
| 2 | `02_hifiasm.sh` / `02_flye.sh` | hifiasm 0.25 (`--telo-m`, Hi-C phasing) / Flye 2.9.6 | `longest_subreads.py` (CLR) |
| 2b | `02b_purge_dups.sh` | purge_dups, minimap2 | `purge_keep_telomeres.py`, `contig_telomeres.py` |
| 3 | `03_qc_contigs.sh` | BUSCO, Merqury, seqkit | `contig_telomeres.py`, `qc_table.py`, `satellite_kmer_fraction.py` |
| 3b | `03b_haplotype_count.sh` | minimap2, samtools | `allele_fractions.py` |
| 4 | `04_omnic_map.sh` | bwa-mem2 (`-5SP -T0`), pairtools, samtools | |
| 5 | `05_yahs.sh` (5b: `05b_yahs_settings.sh`) | YaHS 1.2.2, Juicer Tools | |
| 6 | `06_curation_tracks.sh` | TRF, minimap2 | `contig_telomeres.py`, `trf_satellite_bed.py`, `jbat_tracks.py`, `old_chrom_track.py` |
| 6b | `06b_hic_grouping.sh` | | `junction_test.py`, `hic_grouping.py`, `telomere_tails.py` |
| 6c | `06c_fusion_check.sh` | minimap2 | `haplotype_telomeres.py`, `telomere_pairs.py` |
| 6d | `06d_pair_heatmaps.sh` | | `pair_heatmaps.py`, `pair_profile.py` |
| 6e | `06e_auto_curate.sh` | | `auto_curate.py`, `chain_links.py`, `arm_pairs.py`, `unplaced_copies.py`, `group_caps.py` |
| 6f | `06f_curated_map.sh` | Juicer Tools | `jbat_tracks.py`, `plot_jbat_map.py` |
| 6g | `06g_report_bundle.sh` | | |
| 7 | `07_finalise.sh` | minimap2, Merqury, BUSCO, samtools | `rename_by_size.py`, `hap2_rescue.py`, `assembly_compare.py`, `telomere_ideogram.py` |
| 8 | `08_liftoff.sh` | Liftoff | |
| 8b | `08b_missing_genes.sh` | meryl, minimap2 | `missing_blocks.py` |

Exact container images are in each kit's `scripts/containers.txt`.

## Choosing the contig set (step 3)

Rank the candidate contig sets by lowest duplicated BUSCO, then size nearest the k-mer genome size, then Merqury QV. Run purge_dups only if the Merqury copy-number spectrum shows k-mers present twice in one haplotype at single-copy read depth.

## Layout rules (steps 6b–6e)

The layout is built by rule from the Hi-C contacts; nobody places pieces by eye. Every cut, join and refused join is written to `06e_curated/curated.log.tsv` with its evidence and the rule that decided it.

**Junction test** (`junction_test.py`). For a proposed cut or join, contacts across the junction are counted by distance and compared with what the genome's own intra-contig contact curve predicts for two adjacent pieces. Controls drawn from the same data set the thresholds: random cuts inside contigs (adjacent), and random end pairs of different contigs of at least 1 Mb whose contact does not hold at 1–3 Mb (background). Verdicts:

- **linked:** contact within 1 Mb at adjacent levels (at least a quarter of the positive controls' median);
- **far only:** below the linked level within 1 Mb but above it at 1–3 Mb, as when unassembled sequence such as a satellite lies at the junction;
- **far excess:** contact at 1–3 Mb more than 4 times the positive controls' median: the pieces belong further apart than the join would put them;
- **not linked:** at background.

**Cuts.**

1. A YaHS contig break is cut only where contact across it is at background within 1 Mb and below the linked level at 1–3 Mb.
2. A break is tested only when both sides hold at least 50% non-satellite sequence within 1 Mb, and not within 10 kb of a satellite array (satellite has no unique Hi-C pairs).
3. A verified cut within 10 kb of an internal telomere array (≥ 2 kb) moves to the edge the array faces, so the array stays with the piece whose end it caps.
4. A telomere array of at least 2 kb facing a contig end, within 100 kb of it, marks the chromosome end; the contig is cut at the array's outer edge (`telomere_tails.py`).

**Grouping** (`hic_grouping.py`). Contigs are merged into groups by contact score, a multiple of the between-chromosome background corrected for each contig's coverage; merging stops below 3. Contigs with low unique coverage (factor < 0.3) are assigned after grouping, and only where the contacts are clear. A contig of at least 50% satellite joins the grouping if it holds at least 500 kb of non-satellite sequence, with its coverage measured per non-satellite base.

**Layout** (`auto_curate.py`, `chain_links.py`, `arm_pairs.py`).

1. **A telomere-capped contig end is a chromosome end, and is never joined.** A cap needs an array of at least 2 kb.
2. **A group with two chains each capped at one end is one chromosome:** telomere … A … B … telomere, joined at the uncapped ends. A chain capped at both ends is a chromosome by itself. A group with three or more one-capped chains is left unjoined and flagged.
3. **Joins need Hi-C support:** a YaHS join or a mutual-best end link is made only where the junction test says linked, then far only (after all linked joins). A YaHS join too short to test is kept. Joins at a cut contig are tested on the cut piece.
4. **Chain rule:** the layout is built twice. Between the passes, the free ends of each group's chains are scored against each other, and two ends are joined when each is the other's best partner (score ≥ 3, ≥ 20 contacts) and the whole chains pass the junction test. Chains under 50 kb are not candidates. Joined chains are merged and scored as one in the next round.
5. **Arm pairs:** two chromosome lines in different groups are the two arms of one chromosome when their whole-line contact is at least 2 times the trans expectation, at least 0.25 of their own density at ≥ 2 Mb, from at least 10,000 contacts, each carries exactly one telomere and each is the other's only such partner. If one line is capped at both ends, it goes in as an unlocalized piece of the other.
6. **Satellite-only contigs stay unplaced** unless Hi-C clearly places them. A piece whose group is clear but whose position or orientation is not goes in as unlocalized.

The layout is then reviewed in Juicebox (step 6f map), changed only where the map clearly contradicts it, and applied in step 7.

## Finalising (step 7)

The layout is applied, mitochondrial contigs are removed (minimap2 against a mitogenome), and chromosomes are named `chr01`… by size, with `chrNN_unloc_N` and `unplaced_NNN` for the rest (`rename_by_size.py`).

For a Hi-C-phased hifiasm assembly, sequence missing from hap1 is taken from hap2 by rule (`hap2_rescue.py`): a hap2 stretch of at least 10 kb between two unique anchors (or an anchor and the contig end), at least half of it unaligned to the assembly, with a median 21-mer read count at the homozygous peak (0.75–1.5×), less than half satellite, and not a copy of a stretch already rescued. It fills a gap between collinear anchors on one chromosome, or is added as unlocalized or unplaced.
