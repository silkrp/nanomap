/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { PREPARE_READS          } from '../modules/local/prepare_reads/main'
include { FASTPLONG              } from '../modules/nf-core/fastplong/main'
include { NAMESORT_READS as NAMESORT_UNTRIMMED } from '../modules/local/namesort_reads/main'
include { NAMESORT_READS as NAMESORT_TRIMMED   } from '../modules/local/namesort_reads/main'
include { MODKIT_REPAIR          } from '../modules/nf-core/modkit/repair/main'
include { RESCUE_UNREPAIRED      } from '../modules/local/rescue_unrepaired/main'
include { GTF2BED                } from '../modules/local/gtf2bed/main'
include { COMBINE_REFERENCE      } from '../modules/local/combine_reference/main'
include { HOST_FILTER            } from '../modules/local/host_filter/main'
include { CHECK_INDEX            } from '../modules/local/check_index/main'
include { MINIMAP2_INDEX         } from '../modules/nf-core/minimap2/index/main'
include { MINIMAP2_ALIGN         } from '../modules/nf-core/minimap2/align/main'
include { SAMTOOLS_VIEW as BAM_TO_CRAM } from '../modules/nf-core/samtools/view/main'
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { BAM_QC                 } from '../subworkflows/local/bam_qc/main'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_nanomap_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow NANOMAP {

    take:
    ch_samplesheet // channel: [ meta, [ reads ] ] - FASTQ.gz and/or unaligned BAM, one or more per sample
    fasta          // string: reference FASTA
    host_fasta     // string: optional host (e.g. mouse) FASTA for xenograft samples
    gtf            // string: optional gene annotation (spliced alignment)
    junc_bed       // string: optional BED12 of annotated junctions (spliced alignment)
    minimap2_index // string: optional prebuilt minimap2 index (.mmi)
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()

    //
    // MODULE: Merge each sample's input files into one FASTQ, keeping only the wanted header tags
    //
    PREPARE_READS(ch_samplesheet, params.keep_tags)
    def ch_reads = PREPARE_READS.out.reads

    //
    // MODULE: Read trimming / filtering + read QC (DNA only)
    //
    // Not in the RNA modes: Dorado already trims the adapters, fastplong's quality filter is
    // tuned for DNA reads (it can drop many good direct RNA reads), and spliced alignment
    // soft-clips leftover ends. Skipping it also leaves the MM/ML tags valid, so no repair.
    if (params.mode == 'dna' && !params.skip_fastplong) {
        FASTPLONG(ch_reads, [], false, false)
        ch_multiqc_files = ch_multiqc_files.mix(FASTPLONG.out.json.map { _meta, json -> json })

        //
        // Repair the modification tags of trimmed reads. fastplong trims SEQ but leaves MM/ML/MN as
        // they were, so they no longer match the read (modkit then fails or calls the wrong bases).
        // modkit repair projects the tags of the untrimmed read onto the trimmed one.
        //
        // (not for cDNA: reverse transcription loses the modifications, so there are no MM/ML tags)
        def tags_kept = params.keep_tags.tokenize(',')*.trim()
        if (!params.skip_modtag_repair && params.mode != 'cdna' && (tags_kept.contains('*') || tags_kept.contains('MM'))) {
            NAMESORT_UNTRIMMED(PREPARE_READS.out.reads)
            NAMESORT_TRIMMED(FASTPLONG.out.reads)
            def ch_repair_in = NAMESORT_UNTRIMMED.out.bam
                .join(NAMESORT_TRIMMED.out.bam, failOnMismatch: true, failOnDuplicate: true)
            MODKIT_REPAIR(ch_repair_in)
            // reads modkit could not repair are kept, without their stale MM/ML/MN tags
            RESCUE_UNREPAIRED(
                NAMESORT_TRIMMED.out.bam.join(MODKIT_REPAIR.out.bam, failOnMismatch: true, failOnDuplicate: true)
            )
            ch_reads = RESCUE_UNREPAIRED.out.bam
            // MultiQC table of repaired / tags-removed reads per sample
            def repair_header = [
                "# id: 'modtag_repair'",
                "# section_name: 'Modification tag repair'",
                "# description: 'Reads whose MM/ML/MN tags were repaired by modkit repair after fastplong trimming. Reads that could not be repaired are kept with these tags removed (expected for data without modified-base calls).'",
                "# plot_type: 'table'",
                "Sample\tReads\tRepaired\tTags removed",
            ].join('\n')
            ch_multiqc_files = ch_multiqc_files.mix(
                RESCUE_UNREPAIRED.out.stats
                    .map { _meta, tsv -> tsv.readLines()[1] }
                    .collectFile(name: 'modtag_repair_mqc.tsv', seed: repair_header, newLine: true, sort: true)
            )
        } else {
            ch_reads = FASTPLONG.out.reads
        }
    }

    //
    // Reference and minimap2 index
    //
    def ch_fasta = channel.value([[id: genomeName(fasta)], file(fasta, checkIfExists: true)])
    def ch_index
    if (minimap2_index) {
        // A prebuilt index must match --host_fasta: host_* contigs with it, none without it.
        // Checked once from the index itself, before any sample is aligned (alignment waits for it).
        CHECK_INDEX(
            channel.value([[id: file(minimap2_index).simpleName], file(minimap2_index, checkIfExists: true)]),
            host_fasta ? true : false
        )
        ch_index = CHECK_INDEX.out.index.collect()
    } else {
        // Xenografts (--host_fasta): align to graft + host together, so that host reads map to
        // the host genome instead of to conserved graft regions; HOST_FILTER removes them below
        def ch_index_fasta = ch_fasta
        if (host_fasta) {
            COMBINE_REFERENCE(ch_fasta, [genomeName(host_fasta), file(host_fasta, checkIfExists: true)])
            ch_index_fasta = COMBINE_REFERENCE.out.fasta.collect()
        }
        // Built with the same preset as the alignment: a prebuilt index fixes k/w for minimap2
        MINIMAP2_INDEX(ch_index_fasta)
        ch_index = MINIMAP2_INDEX.out.index.collect()
    }

    //
    // Annotated junctions for spliced alignment (RNA modes only)
    //
    def ch_junc_bed = channel.value([])
    if (params.mode != 'dna') {
        if (junc_bed) {
            ch_junc_bed = channel.value(file(junc_bed, checkIfExists: true))
        } else if (gtf) {
            GTF2BED(file(gtf, checkIfExists: true))
            ch_junc_bed = GTF2BED.out.bed.collect()
        }
    }

    //
    // MODULE: Align with minimap2 (-y keeps the modification tags; options in conf/modules.config).
    // Input is FASTQ.gz, or the repaired unaligned BAM (converted with samtools fastq -T '*').
    //
    MINIMAP2_ALIGN(ch_reads, ch_index, ch_junc_bed, true, 'bai', false, false)
    def ch_bam = MINIMAP2_ALIGN.out.bam.join(MINIMAP2_ALIGN.out.index, failOnMismatch: true, failOnDuplicate: true)

    //
    // MODULE: Remove host reads (--host_fasta): reads whose best alignment is to the host genome,
    // graft reads' supplementary alignments to the host, and the host contigs from the header
    //
    if (host_fasta) {
        HOST_FILTER(ch_bam)
        ch_bam = HOST_FILTER.out.bam
        def host_header = [
            "# id: 'host_filter'",
            "# section_name: 'Host read removal'",
            "# description: 'Xenograft samples aligned to the graft + host (--host_fasta) reference: reads whose primary alignment was on the host genome were removed. Host (%) is the share of mapped primary reads.'",
            "# plot_type: 'table'",
            "Sample\tMapped primary reads\tHost reads removed\tHost (%)\tGraft supplementary alignments on host removed",
        ].join('\n')
        ch_multiqc_files = ch_multiqc_files.mix(
            HOST_FILTER.out.stats
                .map { _meta, tsv -> tsv.readLines()[1] }
                .collectFile(name: 'host_filter_mqc.tsv', seed: host_header, newLine: true, sort: true)
        )
    }

    //
    // MODULE: Convert to CRAM (--output_format cram). QC below still reads the BAM in the work dir;
    // only the CRAM is published. Reading the CRAM later needs the same reference FASTA.
    //
    def ch_alignment = ch_bam
    if (params.output_format == 'cram') {
        BAM_TO_CRAM(
            ch_bam,
            ch_fasta.map { meta, fa -> [meta, fa, []] },
            [[:], []],
            [[:], []],
            'crai'
        )
        ch_alignment = BAM_TO_CRAM.out.cram.join(BAM_TO_CRAM.out.crai, failOnMismatch: true, failOnDuplicate: true)
    }

    //
    // SUBWORKFLOW: Alignment QC (cramino, mosdepth, modification tag check)
    //
    // modification QC only makes sense when MM/ML tags are kept (and never for cDNA)
    def keep_tags = params.keep_tags.tokenize(',')*.trim()
    def has_mod_tags = params.mode != 'cdna' && (keep_tags.contains('*') || keep_tags.contains('MM'))
    BAM_QC(
        ch_bam,
        params.skip_cramino,
        params.skip_mosdepth || params.mode != 'dna',  // genome coverage is not meaningful for RNA
        params.skip_modtag_check || !has_mod_tags,
        params.mode == 'dna',  // sex check: RNA read counts reflect expression, not copy number
        params.skip_modkit_summary || !has_mod_tags,
    )
    ch_multiqc_files = ch_multiqc_files.mix(BAM_QC.out.multiqc_files)

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'nanomap_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'nanomap'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )

    emit:
    alignment      = ch_alignment                                                      // channel: [ meta, bam/cram, bai/crai ] (published)
    multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                                                       // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// Short name for a genome FASTA, used in reference file names. iGenomes calls every FASTA
// genome.fa (<build>/Sequence/WholeGenomeFasta/genome.fa), so use the build folder for those.
def genomeName(fasta_path) {
    def f = file(fasta_path)
    def build = f.parent?.parent?.parent
    return (f.simpleName == 'genome' && f.parent?.name == 'WholeGenomeFasta' && build) ? build.name : f.simpleName
}
