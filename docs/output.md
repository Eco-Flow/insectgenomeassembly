# Eco-Flow/insectgenomeassembly: Output

## Introduction

This document describes the output produced by the pipeline. Most of the plots are taken from the MultiQC report, which summarises results at the end of the pipeline.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

- [Reads](#reads) - Read QC of the HiFi (NanoPlot) and Hi-C (FastQC) reads
- [k-mers](#k-mers) - k-mer spectrum, GenomeScope2 model and genome size estimates from the HiFi reads
- [Contigs](#contigs) - Contig sets from hifiasm, their QC, and the set chosen for scaffolding
- [Scaffolds](#scaffolds) - Hi-C mapping statistics, YaHS scaffolds and contact maps for Juicebox
- [Curation](#curation) - The rule-based layout of the scaffolds, its evidence and log, and a contact map of it for review
- [Final assembly](#final-assembly) - The final assembly with its AGP, names, contact map and QC
- [MultiQC](#multiqc) - Aggregate report describing results and QC from the whole pipeline
- [Pipeline information](#pipeline-information) - Report metrics generated during the workflow execution

The runs of a sample and datatype are concatenated before QC; the merged reads are not saved.

### Reads

<details markdown="1">
<summary>Output files</summary>

- `reads/nanoplot/<sample>/`
  - `<sample>_NanoPlot-report.html`: NanoPlot report of the HiFi reads: read lengths, read qualities and yield.
  - `<sample>_NanoStats.txt`: summary statistics, also shown in the MultiQC report.
  - `<sample>_*.html`, `<sample>_*.png`: the individual plots.
- `reads/telomere_motif/<sample>/` (with `--telomere_motif auto`)
  - `<sample>.telomere_motif.txt`: the telomere repeat found at the ends of the HiFi reads, G-rich strand; empty if none was found.
  - `<sample>.telomere_motif.candidates.tsv`: every tandem repeat (5 to 12 bp unit) found running to a read end, best first: the repeat (G-rich strand of the telomere orientation), its score (read ends on its commoner strand minus those on the other), the read ends, the share of them on one strand, the share of all read ends searched, the median length of the arrays, and the reads that lie inside an array (an array at both ends; left out of the score).
  - `<sample>.telomere_motif.log`: the number of reads searched and the result.
- `reads/fastqc/`
  - `<sample>_hic_{1,2}_fastqc.html`: FastQC report of each read of the Hi-C pair.
  - `<sample>_hic_{1,2}_fastqc.zip`: zip archive with the FastQC report, tab-delimited data and plot images.

</details>

[NanoPlot](https://github.com/wdecoster/NanoPlot) summarises the length and quality of the long reads; for HiFi reads the N50 and the yield set the expected coverage. With `--telomere_motif auto`, the telomere repeat is the top candidate, if it is supported by enough read ends nearly all on one strand: a telomere array is always read on its C-rich strand from the end of a read inwards, while a satellite array that a read ends in is found on either strand. See [the usage documentation](usage.md#the-telomere-repeat-an-important-choice) for how to check it. [FastQC](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/) gives general quality metrics about the Hi-C reads: base quality, sequence content, adapter contamination and overrepresented sequences. For further reading and documentation see the [FastQC help pages](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/).

### k-mers

<details markdown="1">
<summary>Output files</summary>

- `kmers/<sample>/`
  - `<sample>.hist`: k-mer histogram of the HiFi reads from [meryl](https://github.com/marbl/meryl): coverage, then the number of distinct k-mers at that coverage.
  - `<sample>.genome_size.txt`: genome size keeping every k-mer: the error trough, the coverage peaks found, the homozygous peak used, the estimate, and how much of it is high-copy sequence (k-mers at more than 10 times the homozygous peak).
- `kmers/<sample>/genomescope2/`
  - `<sample>_summary.txt`: [GenomeScope2](https://github.com/tbenavi1/genomescope2.0) estimates of genome size, heterozygosity and repeat content.
  - `<sample>_model.txt`: the fitted model.
  - `<sample>_linear_plot.png`, `<sample>_log_plot.png`, `<sample>_transformed_linear_plot.png`, `<sample>_transformed_log_plot.png`: the k-mer spectrum and model fit.

</details>

The two genome size estimates differ on purpose. GenomeScope2 fits a model to the spectrum and leaves out much of the very high-copy sequence, such as satellite arrays. `<sample>.genome_size.txt` divides all k-mers above the error trough by the homozygous peak, so it keeps that sequence; it is the size an assembly that holds the satellite should approach. In a diploid, check that the peak it used is the homozygous one (about twice the heterozygous peak) against the GenomeScope2 plot.

### Contigs

<details markdown="1">
<summary>Output files</summary>

- `contigs/<sample>/`
  - `<sample>.<set>.fasta.gz`: the contig sets. `hap1`, `hap2` and `hic_primary` come from hifiasm phased with the Hi-C reads (diploid samples with Hi-C reads only); `primary` from the HiFi reads alone; `primary_purged` is `primary` after purge_dups (with `--purge_dups`).
  - `<sample>.contig_qc.tsv`: one row per contig set: sequences, total size, N50, satellite share, telomere-capped ends, telomere-to-telomere contigs, internal telomere arrays, BUSCO, Merqury QV and completeness. The k-mer genome size, the reads' satellite share and the chosen set follow at the end.
  - `<sample>.chosen_contig_set.txt`: the set chosen for scaffolding, and why.
- `contigs/<sample>/hifiasm/`
  - `<sample>.hic.log`, `<sample>.primary.log`: hifiasm's logs. Check that the homozygous coverage hifiasm infers matches the homozygous peak in `kmers/<sample>/<sample>.genome_size.txt`; a large satellite can mislead it.
- `contigs/<sample>/purge_dups/` (with `--purge_dups`)
  - `<sample>.PB.stat`, `<sample>.cutoffs`, `<sample>.calcuts.log`: the read-depth histogram along the primary contigs and the cut-offs purge_dups used. Check the cut-offs against the histogram: one-copy regions should sit at the homozygous peak and the boundary below it.
  - `<sample>.dups.bed.gz`, `<sample>.purge_dups.log`: what purge_dups marked; `<sample>.dups.kept.bed`: what was cut after the telomere rule; `<sample>.dups.overruled.tsv`: the marks the telomere rule overruled, and why.
  - `<sample>.primary_purged.hap.fasta.gz`: the sequence taken out.
- `contigs/<sample>/qc/`
  - `seqkit/<sample>.<set>.seqkit.tsv`: size and contiguity.
  - `telomeres/<sample>.<set>.telomeres.txt`, `.bed`: telomere arrays (at least three tandem copies of the motif) and the ends they cap; an end is capped when an array in telomere orientation lies within 10 kb of it.
  - `busco/short_summary.*.txt`: BUSCO completeness and duplication.
  - `merqury/<set>/`: Merqury QV, k-mer completeness and copy-number spectra (`*.spectra-cn.*.png`); `haps` holds hap1 and hap2 together.
  - `satellite/<sample>.<set>.satellite.txt`: the satellite's share of each set and of the reads (with `--satellite_fasta`).

</details>

The copy-number spectra are the best check of the phasing: in the `haps` spectra most k-mers should appear once in each haplotype, and a large population present twice in one haplotype at single-copy read depth means duplicates were kept.

### Scaffolds

<details markdown="1">
<summary>Output files</summary>

- `scaffolds/<sample>/hic/`
  - `<sample>.dedup.pairs.stat`: pairtools statistics of the Hi-C pairs after deduplication, also in the MultiQC report. `cis_10kb+`, the share of long-range contacts within a contig, should be a healthy share of all pairs; very low values point to the library or the mapping rather than the assembly.
- `scaffolds/<sample>/yahs/`
  - `<sample>.yahs_scaffolds_final.fa`, `.agp`: YaHS scaffolds of the chosen contig set, without contig error correction (`--no-contig-ec`).
  - `<sample>.yahs_scaffolds.seqkit.tsv`: size and contiguity of the scaffolds.
  - `<sample>.yahs.log`: YaHS's log.
- `scaffolds/<sample>/yahs_contig_ec/`
  - `<sample>.yahs_contig_ec_scaffolds_final.agp`, `.log`: YaHS with contig error correction on and pairs of MAPQ 40 or more. Its contig breaks are the candidate cuts that the curation tests against the contact curve; the scaffolds themselves are not used.
- `scaffolds/<sample>/maps/`
  - `<sample>.yahs_scaffolds.hic`: contact map of the YaHS scaffolds, for Juicebox.
  - `<sample>.out_JBAT.hic`, `.assembly`: the map and layout for Juicebox Assembly Tools (open the `.hic`, then import the `.assembly` as the map assembly).
  - `<sample>.out_JBAT.liftover.agp`, `.chrom.sizes`: the files that relate the Juicebox map back to the contigs.

</details>

The Hi-C reads are mapped as in Dovetail's recipe: bwa-mem2 with `-5SP -T0`, then pairtools (pairs of MAPQ 40 or more, the 5'-most unique alignment of each read, deduplicated). It needs no restriction sites, so it suits Omni-C, Arima and other libraries alike. YaHS is not allowed to break the HiFi contigs: its breaks follow dips in Hi-C coverage that satellite arrays cause on their own, so breaks are left to the curation, which tests each against the contact curve.

### Curation

<details markdown="1">
<summary>Output files</summary>

- `curation/<sample>/layout/`
  - `curated.agp`, `curated.assembly`: the layout, in contig coordinates and in Juicebox format.
  - `curated.layout.tsv`: one row per chromosome line, unlocalized piece or unplaced line.
  - `curated.log.tsv`: every cut, join and refused join, with its evidence and the rule that decided it; the curation log for the Methods.
  - `pass1.*`, `chain_links.*`, `arm_pairs.*`: the first pass, the chain-rule tests and joins, and the arm-pair test.
  - `unplaced_copies.tsv`: whether each unplaced piece's non-satellite sequence is already in the chromosomes.
  - `curation_groups.bed`, `JBAT.*.bed`: the Hi-C groups used, and Juicebox tracks in the layout's coordinates.
- `curation/<sample>/hic_evidence/`
  - `junctions_yahs.*`: YaHS's contig breaks and joins tested against the contact curve; `cuts.tsv` lists the cuts made, with `telomere_tails.cuts.tsv`.
  - `grouping.*`: Hi-C groups (`grouping.groups.bed`), merges, end links and contig assignments.
  - `junctions.*`: every mutual-best end link and YaHS join, tested.
  - `hic_evidence.log`: the controls and summaries of the three tests.
- `curation/<sample>/telomere_pairs/`
  - `telomere_pairs.tsv`: each Hi-C-linked pair of telomere-capped ends in its four orientations.
  - `pair_heatmaps.png`, `pair_heatmaps.corners.tsv`: contact maps of those pairs, with reference panels.
  - `haplotype_telomeres.internal_arrays.tsv`, `.capped_pairs.tsv`, `.log` (`--haplotype_fusion_check`): telomere arrays inside contigs of either haplotype, with where the other haplotype's flanks align (a `FUSION in hap2` reading: an array whose two flanks align to two capped ends), and each Hi-C-linked pair of capped ends looked up in the other haplotype. The helper calls the scaffolded haplotype hap1 and the other hap2.
- `curation/<sample>/tracks/`
  - `<sample>.contigs.telomeres.bed`, `.txt`: telomere arrays on the contigs.
  - `<sample>.contigs.trf_periods.tsv`, `.satellite_choice.txt`, `.satellite.bed`: tandem-repeat periods, the satellites chosen from them, and their arrays.
- `curation/<sample>/maps/`
  - `<sample>.curated_JBAT.hic`, `.assembly`: the map of the curated layout for Juicebox Assembly Tools.
  - `curated_JBAT.*.bed`, `curated.scaffolds.bed`: tracks for that map.

</details>

The layout is built by rule from the Hi-C contacts; nobody places pieces by eye. The rules are those of the prototype kits (see the [`prototype`](https://github.com/Eco-Flow/insectgenomeassembly/tree/prototype) branch README):

- a telomere-capped contig end (an array of 2 kb or more) is a chromosome end and is never joined;
- a YaHS break is cut only where contact across it is at the between-chromosome background within 1 Mb and also low at 1-3 Mb;
- joins need Hi-C support: `linked`, or `far only` (an unassembled stretch such as satellite at the junction);
- two one-telomere chains of a Hi-C group are the two arms of one chromosome;
- the free ends of a group's chains are joined where each is the other's best partner and the junction test passes (the chain rule);
- satellite-only pieces stay unplaced unless Hi-C places them, and a piece whose group is clear but whose position is not goes in as unlocalized.

To review the layout, open `curation/<sample>/maps/<sample>.curated_JBAT.hic` in Juicebox with the `curated_JBAT.*.bed` tracks: each chromosome should be one square, no chromosome should have a strong block of contact with another, and the unlocalized pieces should light up against their own chromosome.

### Final assembly

<details markdown="1">
<summary>Output files</summary>

- `final/<sample>/`
  - `<sample>.fa.gz`: the final assembly. Chromosomes are `chr01`, `chr02`, ... largest first; `chrNN_unloc_N` are pieces that Hi-C puts in a chromosome but cannot place or orient in it; `unplaced_NNN` are the rest.
  - `<sample>.agp`: how the assembly is built from the contigs (and, after a rescue, from stretches of the other haplotype, named `h2tg...` or `h1tg...`).
  - `<sample>.names.tsv`: each final name with the layout line it came from and its length.
  - `<sample>.hic`: contact map of the final assembly, for Juicebox. Stretches taken from the other haplotype show as gaps, as their Hi-C reads were mapped to the scaffolded haplotype.
- `final/<sample>/naming/`
  - `mito_scaffolds.txt`: scaffolds removed as mitochondrial (with `--mito_fasta`).
  - `<sample>.named.names.tsv`: names before the rescue.
- `final/<sample>/rescue/`: when hap1 or hap2 was scaffolded.
  - `rescue.candidates.tsv`, `rescue.log.tsv`: every stretch of the other haplotype that the scaffolded one lacks, with its anchors, read k-mer count, satellite share, the decision and where it went.
- `final/<sample>/qc/`
  - `<sample>.final.summary.tsv`, `.chromosomes.tsv`: size, scaffold and contig N50, gaps, chromosomes and their sizes, the share of the assembly in chromosomes, telomere-capped ends and T2T chromosomes, internal telomere arrays, where the satellite sits, and on which sequences the complete BUSCO genes lie; then one row per chromosome.
  - `<sample>.final.telomeres.txt`, `.bed`, `<sample>.final.seqkit.tsv`, `busco/`, `merqury/`: the contig QC, on the final assembly.
  - `<sample>.final.ideogram.png` (and `.pdf`): one bar per chromosome, with telomere caps, internal arrays, satellite and gaps; sequence from the other haplotype in green.

</details>

**Rescue from the other haplotype.** hifiasm's phasing can leave a block out of one haplotype although both chromosome copies carry it. A stretch of the other haplotype of 10 kb or more between two unique anchors (or an anchor and the contig end), at least half of it unaligned to the assembly, is taken in when the median read count of its 21-mers lies at the homozygous peak (0.75-1.5 times it: on both chromosome copies), less than half of it is satellite (with `--satellite_fasta`), and it is not a copy of a stretch already taken. It fills a gap between collinear anchors in one chromosome, or becomes a new unlocalized or unplaced piece.

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.

</details>

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available in the report data directory.

Results generated by MultiQC collate pipeline QC from supported tools e.g. FastQC. The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `software_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
