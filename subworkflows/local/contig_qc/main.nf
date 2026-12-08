//
// QC of every contig set, and the choice of the set to scaffold
//
include { SEQKIT_STATS            } from '../../../modules/nf-core/seqkit/stats/main'
include { BUSCO_BUSCO             } from '../../../modules/nf-core/busco/busco/main'
include { MERQURY_MERQURY         } from '../../../modules/nf-core/merqury/merqury/main'
include { CONTIG_TELOMERES        } from '../../../modules/local/contig_telomeres/main'
include { SATELLITE_KMER_FRACTION } from '../../../modules/local/satellite_kmer_fraction/main'
include { CONTIG_QC_TABLE         } from '../../../modules/local/contig_qc_table/main'

workflow CONTIG_QC {

    take:
    ch_contigs          // channel: [ val(meta), path(fasta) ]; meta.contig_set names the set
    ch_hifi             // channel: [ val(meta), path(fastq) ]
    ch_meryl_db         // channel: [ val(meta), path(meryl_db) ]
    ch_genome_size      // channel: [ val(meta), path(genome_size_report) ]
    telomere_motif      // value channel: telomere repeat unit, G-rich strand
    satellite_fasta     // path or null: satellite monomer
    busco_lineage       // string: BUSCO lineage
    busco_lineages_path // path or null: BUSCO lineages for offline runs
    skip_busco          // boolean
    skip_merqury        // boolean
    contig_set_choice   // string: 'auto' or the name of a contig set

    main:
    def ch_multiqc_files = channel.empty()
    def ch_qc_files = channel.empty()

    //
    // MODULE: size and contiguity
    //
    SEQKIT_STATS(ch_contigs)
    ch_qc_files = ch_qc_files.mix(SEQKIT_STATS.out.stats)

    //
    // MODULE: telomere-capped contig ends, T2T contigs, internal telomere arrays
    //
    CONTIG_TELOMERES(ch_contigs, telomere_motif)
    ch_qc_files = ch_qc_files.mix(CONTIG_TELOMERES.out.summary)

    // a warning when the repeat looks wrong, from the HiFi-only primary contigs (made for every sample)
    CONTIG_TELOMERES.out.summary
        .filter { meta, _summary -> meta.contig_set == 'primary' }
        .combine(telomere_motif)
        .subscribe { meta, summary, motif ->
            def warning = telomereWarning(meta.id, summary.text, motif)
            if (warning) {
                log.warn(warning)
            }
        }

    //
    // MODULE: satellite k-mer fraction of each set and of a sample of the reads (the target)
    //
    def ch_reads_satellite = channel.empty()
    if (satellite_fasta) {
        SATELLITE_KMER_FRACTION(
            ch_contigs.mix(ch_hifi.map { meta, reads -> [ [ id: meta.id, contig_set: 'reads' ], reads ] }),
            file(satellite_fasta, checkIfExists: true),
        )
        def ch_satellite = SATELLITE_KMER_FRACTION.out.report.branch { meta, _report ->
            reads: meta.contig_set == 'reads'
            contigs: true
        }
        ch_qc_files = ch_qc_files.mix(ch_satellite.contigs)
        ch_reads_satellite = ch_satellite.reads.map { meta, report -> [ meta.id, report ] }
    }

    //
    // MODULE: gene completeness and duplication
    //
    if (!skip_busco) {
        BUSCO_BUSCO(
            ch_contigs,
            'genome',
            busco_lineage,
            busco_lineages_path ? file(busco_lineages_path, checkIfExists: true) : [],
            [],
            true,
        )
        ch_qc_files = ch_qc_files.mix(BUSCO_BUSCO.out.short_summaries_txt)
        ch_multiqc_files = ch_multiqc_files.mix(BUSCO_BUSCO.out.short_summaries_txt.map { _meta, txt -> txt })
    }

    //
    // MODULE: k-mer QV, completeness and copy-number spectra; hap1 and hap2 together, as a pair
    //
    if (!skip_merqury) {
        def ch_merqury_sets = ch_contigs
            .map { meta, fasta -> [ meta.id, meta.contig_set, fasta ] }
            .branch { _id, contig_set, _fasta ->
                haps: contig_set in [ 'hap1', 'hap2' ]
                single: true
            }
        def ch_haps = ch_merqury_sets.haps
            .map { id, contig_set, fasta -> [ id, [ contig_set, fasta ] ] }
            .groupTuple(size: 2)
            .map { id, sets -> [ id, 'haps', sets.sort { set -> set[0] }.collect { set -> set[1] } ] }
        def ch_merqury_input = ch_merqury_sets.single
            .mix(ch_haps)
            .combine(ch_meryl_db.map { meta, db -> [ meta.id, db ] }, by: 0)
            .map { id, contig_set, fasta, db -> [ [ id: id, contig_set: contig_set ], db, fasta ] }
        MERQURY_MERQURY(ch_merqury_input)
        ch_qc_files = ch_qc_files
            .mix(MERQURY_MERQURY.out.assembly_qv)
            .mix(MERQURY_MERQURY.out.stats)
    }

    //
    // MODULE: one table per sample, and the contig set to scaffold
    //
    def ch_sets = ch_contigs
        .map { meta, _fasta -> [ meta.id, meta.contig_set ] }
        .groupTuple()
    def ch_table_input = ch_sets
        .join(ch_qc_files.map { meta, qc_file -> [ meta.id, qc_file ] }.groupTuple())
        .join(ch_genome_size.map { meta, report -> [ meta.id, report ] }, remainder: true)
        .join(ch_reads_satellite, remainder: true)
        .filter { row -> row[1] != null }
        .map { id, sets, qc_files, genome_size, reads_satellite ->
            [ [ id: id ], sets.sort(), qc_files.flatten(), genome_size ?: [], reads_satellite ?: [] ]
        }
    CONTIG_QC_TABLE(ch_table_input, contig_set_choice)

    def ch_chosen = ch_contigs
        .map { meta, fasta -> [ [ meta.id, meta.contig_set ], meta, fasta ] }
        .join(CONTIG_QC_TABLE.out.chosen.map { meta, chosen -> [ [ meta.id, chosen ], true ] })
        .map { _key, meta, fasta, _chosen -> [ meta, fasta ] }

    emit:
    chosen_contigs = ch_chosen                     // channel: [ val(meta), path(fasta) ]
    table          = CONTIG_QC_TABLE.out.table     // channel: [ val(meta), path(tsv) ]
    telomeres_bed  = CONTIG_TELOMERES.out.bed      // channel: [ val(meta), path(bed) ]
    multiqc_files  = ch_multiqc_files              // channel: [ path(file) ]
}

//
// A warning when the telomere repeat looks wrong, from contig_telomeres.py's summary line of a contig set: null if
// it looks right (or the summary is empty, as in a stub run).
//  - More arrays at contig ends the wrong way round than capped ends (at least 2): the repeat was given on the
//    C-rich strand, so every end array reads as the wrong way round and no end counts as capped.
//  - No capped end at all: another repeat, or none (most flies have no short telomere repeat).
//
def telomereWarning(sample, summary, motif) {
    def fields = summary.trim().tokenize('\t')
    if (fields.size() < 3) {
        return null
    }
    def counts = fields.drop(1).collate(2).collectEntries { pair -> [ (pair[0]): pair[1] as int ] }
    def ends = counts['ends'] ?: 0
    def capped = counts['ends_capped'] ?: 0
    def wrong = counts['wrong_orientation_end_arrays'] ?: 0
    def revcomp = motif.toUpperCase().reverse().tr('ACGT', 'TGCA')
    if (wrong >= 2 && wrong > capped) {
        return "${sample}: ${wrong} telomere arrays at the ends of the HiFi-only primary contigs are the wrong way round for the telomere repeat ${motif}, and ${capped} of ${ends} contig ends are capped. " +
            "The repeat was probably given on the other strand: give --telomere_motif ${revcomp}, its reverse complement (the G-rich strand, found at the right-hand end of chromosomes). " +
            "As it is, the curation cannot use telomeres to find chromosome ends. See contigs/${sample}/qc/telomeres/ and the usage documentation."
    }
    if (ends > 0 && capped == 0) {
        return "${sample}: no end of the HiFi-only primary contigs is capped by the telomere repeat ${motif}, so the curation cannot use telomeres to find chromosome ends. " +
            "If your species has another telomere repeat, give it with --telomere_motif, or find it with --telomere_motif auto. Most flies have no short telomere repeat: for them this is expected. See the usage documentation."
    }
    return null
}
