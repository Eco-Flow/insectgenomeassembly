//
// Merge the sequencing runs of each sample and datatype, and QC the reads
//
include { CAT_FASTQ } from '../../../modules/nf-core/cat/fastq/main'
include { FASTQC    } from '../../../modules/nf-core/fastqc/main'
include { NANOPLOT  } from '../../../modules/nf-core/nanoplot/main'

workflow PREPARE_READS {

    take:
    ch_samplesheet // channel: [ val(meta), [ fastq ] ]; meta.datatype is 'pacbio_hifi' or 'hic'
    skip_fastqc    // boolean: skip FastQC on the Hi-C reads
    skip_nanoplot  // boolean: skip NanoPlot on the HiFi reads

    main:
    def ch_multiqc_files = channel.empty()

    //
    // MODULE: Concatenate the runs of a sample and datatype; a single run passes through as it is
    //
    def ch_runs = ch_samplesheet.branch { meta, reads ->
        single: reads.size() == (meta.single_end ? 1 : 2)
        multiple: true
    }
    CAT_FASTQ(ch_runs.multiple)

    def ch_reads = ch_runs.single
        .map { meta, reads -> [ meta, meta.single_end ? reads[0] : reads ] }
        .mix(CAT_FASTQ.out.reads)
        .branch { meta, _reads ->
            hifi: meta.datatype == 'pacbio_hifi'
            hic: meta.datatype == 'hic'
        }

    //
    // MODULE: Read length and quality of the HiFi reads
    //
    if (!skip_nanoplot) {
        NANOPLOT(ch_reads.hifi)
        ch_multiqc_files = ch_multiqc_files.mix(NANOPLOT.out.txt.map { _meta, txt -> txt })
    }

    //
    // MODULE: FastQC of the Hi-C reads
    //
    if (!skip_fastqc) {
        FASTQC(ch_reads.hic)
        ch_multiqc_files = ch_multiqc_files.mix(FASTQC.out.zip.map { _meta, zip -> zip })
    }

    emit:
    hifi          = ch_reads.hifi    // channel: [ val(meta), path(fastq) ]
    hic           = ch_reads.hic     // channel: [ val(meta), [ path(fastq_1), path(fastq_2) ] ]
    multiqc_files = ch_multiqc_files // channel: [ path(file) ]
}
