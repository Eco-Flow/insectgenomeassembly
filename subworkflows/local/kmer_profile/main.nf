//
// k-mer database, spectrum and genome size from the HiFi reads
//
include { MERYL_COUNT           } from '../../../modules/nf-core/meryl/count/main'
include { MERYL_HISTOGRAM       } from '../../../modules/nf-core/meryl/histogram/main'
include { GENOMESCOPE2          } from '../../../modules/nf-core/genomescope2/main'
include { GENOME_SIZE_FROM_HIST } from '../../../modules/local/genome_size_from_hist/main'

workflow KMER_PROFILE {

    take:
    ch_hifi   // channel: [ val(meta), path(fastq) ]
    kmer_size // integer: k-mer length

    main:
    //
    // MODULE: k-mer database of the reads (also the read k-mers for Merqury later on)
    //
    MERYL_COUNT(ch_hifi, kmer_size)

    //
    // MODULE: k-mer spectrum
    //
    MERYL_HISTOGRAM(MERYL_COUNT.out.meryl_db, kmer_size)

    //
    // MODULE: Genome size, heterozygosity and model fit (drops much of the very high-copy sequence)
    //
    GENOMESCOPE2(MERYL_HISTOGRAM.out.hist)

    //
    // MODULE: Genome size keeping every k-mer, including high-copy satellite arrays
    //
    GENOME_SIZE_FROM_HIST(MERYL_HISTOGRAM.out.hist)

    emit:
    meryl_db            = MERYL_COUNT.out.meryl_db          // channel: [ val(meta), path(meryl_db) ]
    histogram           = MERYL_HISTOGRAM.out.hist          // channel: [ val(meta), path(hist) ]
    genomescope_summary = GENOMESCOPE2.out.summary          // channel: [ val(meta), path(summary) ]
    genome_size         = GENOME_SIZE_FROM_HIST.out.report  // channel: [ val(meta), path(report) ]
}
