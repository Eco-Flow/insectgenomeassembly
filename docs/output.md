# Eco-Flow/insectgenomeassembly: Output

## Introduction

This document describes the output produced by the pipeline. Most of the plots are taken from the MultiQC report, which summarises results at the end of the pipeline.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

- [Reads](#reads) - Read QC of the HiFi (NanoPlot) and Hi-C (FastQC) reads
- [k-mers](#k-mers) - k-mer spectrum, GenomeScope2 model and genome size estimates from the HiFi reads
- [Contigs](#contigs) - Contig sets from hifiasm, their QC, and the set chosen for scaffolding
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
- `reads/fastqc/`
  - `<sample>_hic_{1,2}_fastqc.html`: FastQC report of each read of the Hi-C pair.
  - `<sample>_hic_{1,2}_fastqc.zip`: zip archive with the FastQC report, tab-delimited data and plot images.

</details>

[NanoPlot](https://github.com/wdecoster/NanoPlot) summarises the length and quality of the long reads; for HiFi reads the N50 and the yield set the expected coverage. [FastQC](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/) gives general quality metrics about the Hi-C reads: base quality, sequence content, adapter contamination and overrepresented sequences. For further reading and documentation see the [FastQC help pages](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/).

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
  - `<sample>.<set>.fasta.gz`: the contig sets. `hap1`, `hap2` and `hic_primary` come from hifiasm phased with the Hi-C reads (diploid samples with Hi-C reads only); `primary` from the HiFi reads alone.
  - `<sample>.contig_qc.tsv`: one row per contig set: sequences, total size, N50, satellite share, telomere-capped ends, telomere-to-telomere contigs, internal telomere arrays, BUSCO, Merqury QV and completeness. The k-mer genome size, the reads' satellite share and the chosen set follow at the end.
  - `<sample>.chosen_contig_set.txt`: the set chosen for scaffolding, and why.
- `contigs/<sample>/hifiasm/`
  - `<sample>.hic.log`, `<sample>.primary.log`: hifiasm's logs. Check that the homozygous coverage hifiasm infers matches the homozygous peak in `kmers/<sample>/<sample>.genome_size.txt`; a large satellite can mislead it.
- `contigs/<sample>/qc/`
  - `seqkit/<sample>.<set>.seqkit.tsv`: size and contiguity.
  - `telomeres/<sample>.<set>.telomeres.txt`, `.bed`: telomere arrays (at least three tandem copies of the motif) and the ends they cap; an end is capped when an array in telomere orientation lies within 10 kb of it.
  - `busco/short_summary.*.txt`: BUSCO completeness and duplication.
  - `merqury/<set>/`: Merqury QV, k-mer completeness and copy-number spectra (`*.spectra-cn.*.png`); `haps` holds hap1 and hap2 together.
  - `satellite/<sample>.<set>.satellite.txt`: the satellite's share of each set and of the reads (with `--satellite_fasta`).

</details>

The copy-number spectra are the best check of the phasing: in the `haps` spectra most k-mers should appear once in each haplotype, and a large population present twice in one haplotype at single-copy read depth means duplicates were kept.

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
