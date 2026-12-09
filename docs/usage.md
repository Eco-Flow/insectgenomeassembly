# Eco-Flow/insectgenomeassembly: Usage

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

The pipeline assembles one genome per sample from PacBio HiFi reads, with Hi-C reads from the same individual for scaffolding. For the k-mer steps, and for haplotype phasing later on, the HiFi and Hi-C reads of a sample should come from one individual. Set `--ploidy 1` for a haploid individual, such as a male hymenopteran.

## Samplesheet input

The samplesheet is a small table that tells the pipeline where your read files are and which genome they belong to. It is a plain-text, comma-separated (`.csv`) file, which you can write in a text editor or save from a spreadsheet program. Give its location with `--input`:

```bash
--input samplesheet.csv
```

### Why there can be several files of each read type

Sequencing data rarely arrive as one file per read type:

- **PacBio HiFi reads.** Each SMRT Cell run on the sequencer produces its own file of reads, and a genome is often sequenced on more than one SMRT Cell to get enough reads. So you may receive several HiFi files for one insect.
- **Hi-C reads.** Hi-C reads are paired: each DNA fragment is read from both ends, and the two reads are written to two files that belong together, read 1 (`_R1` or `_1` in the file name) and read 2 (`_R2` or `_2`). One Hi-C library is also often sequenced on several lanes or runs, and each lane gives its own pair of files.

The samplesheet has **one row for each HiFi file** and **one row for each pair of Hi-C files**. You do not need to join the files yourself: before anything else, the pipeline joins all the HiFi files of a sample into one, and all its Hi-C pairs into one pair. The result is the same as if all the reads had come in one file of each type.

### An example

Suppose the sequencing provider sent these files for one wasp:

```text
hifi/
  m64094_210226_093118.hifi_reads.fastq.gz    SMRT Cell 1
  m64094_210303_142010.hifi_reads.fastq.gz    SMRT Cell 2
hic/
  vger_hic_L001_R1.fastq.gz                   lane 1, read 1
  vger_hic_L001_R2.fastq.gz                   lane 1, read 2
  vger_hic_L002_R1.fastq.gz                   lane 2, read 1
  vger_hic_L002_R2.fastq.gz                   lane 2, read 2
```

The samplesheet for them is:

```csv title="samplesheet.csv"
sample,datatype,fastq_1,fastq_2
vgermanica,pacbio_hifi,/data/vger/hifi/m64094_210226_093118.hifi_reads.fastq.gz,
vgermanica,pacbio_hifi,/data/vger/hifi/m64094_210303_142010.hifi_reads.fastq.gz,
vgermanica,hic,/data/vger/hic/vger_hic_L001_R1.fastq.gz,/data/vger/hic/vger_hic_L001_R2.fastq.gz
vgermanica,hic,/data/vger/hic/vger_hic_L002_R1.fastq.gz,/data/vger/hic/vger_hic_L002_R2.fastq.gz
```

- The first line is the header and is always the same.
- There are two HiFi rows, one for each file. A HiFi file has no partner, so the `fastq_2` column is left empty: the row ends with a comma.
- There are two Hi-C rows, one for each lane. Read 1 and read 2 of a lane go on the **same row**, read 1 in `fastq_1` and read 2 in `fastq_2`.
- All four rows have the same `sample` name, so they are the reads of one genome.

The pipeline then assembles `vgermanica` from one HiFi file (both SMRT Cells) and one Hi-C pair (both lanes).

An [example samplesheet](../assets/samplesheet.csv) is provided with the pipeline.

### The columns

| Column     | What to put in it                                                                                                                                                 |
| ---------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `sample`   | A name you choose for the genome, without spaces, for example the species name. It names the output files. Rows with the same name are the reads of one genome.   |
| `datatype` | `pacbio_hifi` for a PacBio HiFi read file, or `hic` for a pair of Hi-C read files (Arima, Omni-C or similar).                                                     |
| `fastq_1`  | The HiFi read file, or read 1 of the Hi-C pair: a full path, or a web address (`https://...`). The file must be gzipped FASTQ, ending in `.fastq.gz` or `.fq.gz`. |
| `fastq_2`  | Hi-C only: read 2 of the pair, in the same form. Leave it empty for HiFi reads.                                                                                   |

### What the pipeline checks

The pipeline checks the samplesheet before it starts, and stops with a message naming the problem if:

- a sample has no `pacbio_hifi` row (every genome needs HiFi reads);
- a `hic` row has no `fastq_2`, or a `pacbio_hifi` row has one;
- the same file is listed twice, which would count its reads twice;
- a sample name has a space in it, or a file name does not end in `.fastq.gz` or `.fq.gz`.

A sample without `hic` rows is not an error, but it is only assembled into contigs and checked: scaffolding needs Hi-C reads, so the pipeline warns about it at the start and skips the sample from scaffolding on.

All the reads of one sample should come from one individual: the k-mer steps, and the separation of the two haplotypes, assume they do.

### Several genomes in one run

Rows with different `sample` names are assembled separately, so one samplesheet can hold several genomes. For example, adding rows with the sample name `vcrabro` would assemble a second genome from those reads, in its own output folders.

### Common questions

- **My HiFi reads came as a BAM file** (for example `hifi_reads.bam`). Convert it to gzipped FASTQ first, for example with `samtools fastq hifi_reads.bam | gzip > hifi_reads.fastq.gz`, and list the FASTQ file.
- **My files end in `.fastq`, not `.fastq.gz`.** Compress them with `gzip reads.fastq`, which writes `reads.fastq.gz`.
- **I downloaded the reads from ENA or SRA.** Each run accession (a number starting `ERR`, `SRR` or `DRR`) is one row. A Hi-C run downloads as two files ending `_1.fastq.gz` and `_2.fastq.gz`, which are read 1 and read 2 of one row.
- **How do I know which Hi-C files make a pair?** The two files of a pair have the same name apart from `R1`/`R2` (or `_1`/`_2`), and contain the same number of reads.

## Assembly settings

### Ploidy and Hi-C phasing

With `--ploidy 2` (the default), a sample with Hi-C reads is assembled twice by hifiasm: phased with the Hi-C reads, giving two haploid assemblies (`hap1`, `hap2`) and a Hi-C primary (`hic_primary`), and from the HiFi reads alone (`primary`, reusing the error-corrected reads of the first run). Phasing keeps the two copies of a heterozygous region apart, so neither haplotype carries both copies of, for example, a satellite array.

A haploid individual, such as a male hymenopteran, or an inbred line has no haplotypes to separate: give `--ploidy 1`, and the sample is assembled from the HiFi reads alone with hifiasm `-l0`. Hi-C phasing of a sample with no heterozygosity fails in hifiasm 0.25.0, so `--ploidy 1` is needed for such samples.

### Memory for small genomes

hifiasm starts by allocating a bloom filter of 16 GB. For a genome under 200 Mb, give `--hifiasm_bloom_bits 0` to disable it, as hifiasm recommends; the assembly then needs far less memory.

### The telomere repeat: an important choice

Telomeres, the ends of chromosomes, are long arrays of a short repeat. The pipeline uses the telomere repeat of your species throughout, and it is the most important setting to get right:

- hifiasm keeps contig ends that carry the repeat, rather than trimming them;
- the contig QC counts the telomere-capped contig ends of each contig set;
- the curation treats a capped contig end as a chromosome end, and tests Hi-C links between capped ends as possible chromosome fusions;
- the final QC reports which chromosomes are capped at both ends (telomere-to-telomere).

With the wrong repeat the pipeline still makes an assembly, but it finds no telomeres: the curation loses its strongest evidence for where chromosomes end, and the reports show no capped chromosomes.

Give the repeat with `--telomere_motif`, as one copy of the unit on the G-rich strand (for example `TTAGG`). Where the unit starts does not matter (`TTAGG`, `TAGGT` and `AGGTT` find the same arrays), but the strand does: the pipeline tells the start of a chromosome from its end by the strand the repeat is on, so with the other strand (`CCTAA` for `TTAGG`) every array at a sequence end is counted as the wrong way round (`wrong_orientation_end_arrays` in the contig QC) and no end is taken as capped. The default, `TTAGG`, is the ancestral insect repeat, kept in most orders, but many insects have another one. Some examples from public chromosome-level assemblies:

| Species                                     | Telomere repeat |
| ------------------------------------------- | --------------- |
| European hornet (_Vespa crabro_)            | `TTGCGTCAGGG`   |
| German wasp (_Vespula germanica_)           | `TTGCGTCTGGG`   |
| Buff-tailed bumblebee (_Bombus terrestris_) | `TTAGGTTGGGG`   |
| Honeybee (_Apis mellifera_)                 | `TTAGG`         |

Most flies (Diptera) have no short telomere repeat at all; for them the telomere steps find nothing, whatever the setting.

If you know the repeat of your species or of a close relative, give it. A published assembly shows it: the last few hundred bases of most of its chromosomes are copies of it (the G-rich strand), and the first few hundred are copies of its reverse complement (the C-rich strand). If you do not know it, or want to check it, give `--telomere_motif auto`.

After the contig assembly, the pipeline checks the repeat on the HiFi-only primary contigs (`contigs/<sample>/qc/telomeres/`) and prints a warning in two cases:

- **more arrays at contig ends are the wrong way round than contig ends are capped**: the repeat was probably given on the C-rich strand. The warning gives its reverse complement, the repeat to give instead;
- **no contig end is capped**: the repeat is probably not your species' one. Most flies have no short telomere repeat, so for them this is expected.

The run carries on either way: the assembly is still made, but the curation cannot use telomeres to find chromosome ends. To run again with the right repeat, add `-resume`: the read and k-mer steps are reused, while hifiasm and everything after it run again, as they use the repeat.

#### Finding the repeat with `--telomere_motif auto`

A HiFi read from the end of a chromosome stops where the DNA molecule stops, so the telomere array runs to one end of the read. With `--telomere_motif auto`, the pipeline searches both ends of the first 200,000 HiFi reads of each sample for tandem arrays of a 5 to 12 bp unit. A telomere array is always on the same strand when read from the end of the read inwards, while a satellite array that a read happens to end in is found on either strand, so each repeat is scored by its read ends on one strand minus those on the other, and the repeat with the best score is taken. This takes a minute or two, before the assembly starts.

The result is in `reads/telomere_motif/<sample>/` (see the [output documentation](output.md#reads)), and the repeat used is printed in the pipeline's log. Check the candidates table:

- the chosen repeat should be at many read ends, with nearly all of them on one strand (`share_same_strand` near 1). In our tests there was about one telomeric read end for every two to four chromosome ends at each fold of coverage searched: tens to hundreds for a typical insect genome;
- it should score well above the next candidate.

As telomeric reads are that scarce, for a large genome (over about 1 Gb) the first 200,000 reads may hold only a handful. To search more, set `--max-reads` for the `FIND_TELOMERE_MOTIF` process with `ext.args` in a custom config, for example `--max-reads 1000000`.

The pipeline takes one repeat for the whole run. If the samples of a run give different repeats, it stops: run them separately, or give the repeat. If no repeat is found for a sample, the pipeline warns and uses the repeat of the other samples, or `TTAGG`.

### BUSCO lineage

`--busco_lineage` (default `insecta_odb12`) is downloaded at run time. For a run without internet access, download the lineage beforehand and give its folder with `--busco_lineages_path`.

### Choosing the contig set

The contig QC writes one table per sample (`contigs/<sample>/<sample>.contig_qc.tsv`) and chooses the set to scaffold: the lowest duplicated BUSCO, then the total size nearest the k-mer genome size, then the highest Merqury QV. Usually that is `hap1`. To scaffold another set, give `--contig_set hap2`, `hic_primary` or `primary` (or `primary_purged`, with `--purge_dups`).

With `--satellite_fasta` (one satellite monomer), the table also gives the satellite's share of each set and of the HiFi reads. A set well above the reads value keeps extra copies of the satellite.

### Purging haplotype duplicates

hifiasm's HiFi-only primary contigs (`primary`) can keep both copies of a region where the two haplotypes differ. With `--purge_dups`, [purge_dups](https://github.com/dfguan/purge_dups) takes the lower-depth copy out, and the result joins the comparison as a further contig set, `primary_purged`; the rule (or `--contig_set primary_purged`) can then choose it. Only contig ends are cut, never the middle of a contig, and a telomere-capped end of a contig of 100 kb or more is never removed unless the whole contig goes and the contig it duplicates has a capped end of its own.

purge_dups sets its read-depth cut-offs from the contigs, assuming one diploid individual. If the HiFi reads were pooled from several individuals, give `--purge_dups_cutoffs kmer` to set them from the homozygous peak of the k-mer spectrum instead. Check the cut-offs against the depth histogram in `contigs/<sample>/purge_dups/`.

purge_dups runs only with containers (`-profile docker`, `singularity`, `apptainer` or `podman`): its conda build crashes, so the nf-core purge_dups modules refuse conda, and with a conda or mamba profile the pipeline stops at the start.

### Satellites in the curation

Satellite arrays have no uniquely mapping Hi-C reads, so the curation must not read the missing contact across one as a break, and leaves satellite-only pieces unplaced. The satellites are found by rule from the contigs' own tandem repeats (Tandem Repeats Finder): the period with the most sequence in arrays of 2 kb or more, with its multiples, is kept if it holds at least 1% of the contigs, and the search repeats for further families. The telomere repeat is never a satellite. To set the satellites by hand, give their period ranges, e.g. `--satellite_ranges 164-174,328-348,492-522`.

### Fusions on one homologue

The curation asks whether telomere-capped contig ends that Hi-C links are chromosome fusions. For a Hi-C-phased sample it can also look in the other haplotype (hap2, or hap1 when hap2 is scaffolded): a telomere array inside one of its contigs whose two flanks align to two capped ends of the scaffolded contigs is a fusion assembled through on one homologue, with the other homologue unfused. `--haplotype_fusion_check` sets when it runs: `auto` (the default) when Hi-C links a pair of capped ends or a contig of either haplotype carries a telomere array of 2 kb or more inside it, `always`, or `never`. The results are in `curation/<sample>/telomere_pairs/haplotype_telomeres.*`.

### Telomeres in the reads

The telomere steps above look at the assembly. `--telomere_reads` looks at the HiFi reads themselves, the most direct evidence for or against what the assembly shows. Every read with three or more tandem copies of the telomere repeat (the one set by `--telomere_motif`, or found with `--telomere_motif auto`; `--telomere_reads` only sets when this check runs) is put in a class:

- **telomere only**: the usual case, a read from a chromosome end;
- **head-to-head junction**: an array on one strand followed by an array on the other in the same read (G-rich, then C-rich). This is what a real fusion of two chromosome ends looks like. When the sequence on the two sides is a mirror copy, the read is classed instead as a likely sequencing artefact (a PacBio palindrome);
- **interstitial candidate**: an array with 2 kb or more of other sequence on both sides, a telomere repeat inside a chromosome;
- **satellite next to the telomere**: with `--satellite_fasta`, the satellite lies beyond the array, before it (subtelomeric) or on both sides.

The telomeric reads are then mapped to the final assembly, and every telomere array of the final assembly is listed with the reads that land at it. The pipeline also estimates the mean telomere length per chromosome end, from the telomeric bases in the reads, the read coverage (read bases over the k-mer genome size) and the number of chromosome ends (two per chromosome of the final assembly). It counts runs of exact copies only, so take it as a rough figure.

`--telomere_reads` sets when it runs: `auto` (the default) when the final assembly has a telomere array of 2 kb or more inside a sequence, which the reads can confirm or not; `always`, which also gives the telomere lengths of an assembly with no such array; or `never`. Each HiFi read is read once, on one CPU: a few minutes for a typical insect genome. The results are in `final/<sample>/qc/telomere_reads/`; the [output documentation](output.md#final-assembly) explains how to read them.

### Mitogenome

Give the mitogenome of the species, or of a close relative, with `--mito_fasta`: hifiasm assembles it as several concatenated copies, and scaffolds with over half their length aligned to it are removed from the final assembly.

### Reviewing the layout

The pipeline builds the layout by rule and applies it without stopping for review. Review it afterwards in Juicebox with the map of the curated layout (`curation/<sample>/maps/`), and with the final contact map (`final/<sample>/<sample>.hic`).

### Unlocalized pieces and the joined version

The curation joins two pieces only when the Hi-C contacts pass its tests. A piece that Hi-C puts on a chromosome, but cannot place or orient in it, stays apart as an unlocalized piece (`chrNN_unloc_N`). That is the safe choice. But a piece can fail the tests for lack of evidence rather than because of contrary evidence: for example, a small piece that carries the chromosome's other telomere, or a large one with a stretch of unmappable sequence at its join.

So beside the final assembly, the pipeline makes a joined version (`final/<sample>/joined/`). In it, each unlocalized piece of 50 kb or more is joined to its chromosome where the Hi-C contacts point:

- **Telomeres stay at chromosome ends.** Nothing is joined at an end that has a telomere. A piece with a telomere goes in with the telomere facing out, at the free chromosome end its Hi-C contacts favour.
- **A piece without a telomere** goes at the chromosome end, and in the orientation, with the most Hi-C contacts between the two ends. These are counted in the last 1 Mb of each, or half the sequence if it is shorter. Pieces without a telomere go in before pieces with one, as they can sit between the chromosome and a telomere.
- **A piece of a chromosome with telomeres at both ends is not joined.** It belongs inside the chromosome, which the joined version does not try.

These joins did not pass the curation's tests, so the order or orientation of a joined piece may be wrong, and the pipeline prints a warning when it makes a joined version. `<sample>.joins.tsv` gives the evidence for each join, and the joined contact map shows it; the [output documentation](output.md#final-assembly) explains how to check them. The final assembly itself does not change. To skip the joined version, give `--skip_joined_assembly`.

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run Eco-Flow/insectgenomeassembly --input ./samplesheet.csv --outdir ./results  -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run Eco-Flow/insectgenomeassembly -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull Eco-Flow/insectgenomeassembly
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [Eco-Flow/insectgenomeassembly releases page](https://github.com/Eco-Flow/insectgenomeassembly/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow `24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

The defaults suit insect genomes of up to about 1.5 Gb. hifiasm asks for 12 CPUs, 96 GB and 48 hours, as it needed for the genomes the prototype assembled; for a larger genome, or deep HiFi coverage, raise it in a custom config given with `-c`, for example:

```groovy title="resources.config"
process {
    withName: 'HIFIASM_HIC|HIFIASM_PRIMARY' {
        cpus   = 32
        memory = 200.GB
        time   = 72.h
    }
}
```

On a cluster with an nf-core institutional profile, such as UCL's Myriad (`-profile ucl_myriad`), the profile sets the scheduler and the largest resources a job can request.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
