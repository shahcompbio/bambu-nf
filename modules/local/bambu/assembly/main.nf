// transcript assembly with bambu
// NOTE: be warying of errant spaces in the script section! optparse will be unhappy
process BAMBU_ASSEMBLY {
    tag "${meta.id}_NDR_${meta.NDR}"
    label 'process_high_memory'
    publishDir path: { "${params.outdir}/${meta.id}/transcriptome_NDR_${meta.NDR}" }, mode: 'copy', overwrite: true

    conda "${moduleDir}/environment.yml"
    container "quay.io/shahlab_singularity/bambu:3.10.0beta"

    input:
    tuple val(meta), path(rds, arity: '1..*'), path(ref_gtf, stageAs: 'reference.gtf')
    val yieldsize
    path ref_genome
    path ref_genome_fai
    path annotations, stageAs: 'prebuilt_annotations.rds'

    output:
    tuple val(meta), path("se.RData"), emit: se
    tuple val(meta), path("extended_annotations.gtf"), optional: true, emit: gtf
    tuple val(meta), path("counts_gene.txt"), optional: true, emit: gene_counts
    tuple val(meta), path("counts_transcript.txt"), optional: true, emit: transcript_counts
    tuple val(meta), path("CPM_transcript.txt"), optional: true, emit: transcript_cpms
    tuple val(meta), path("fullLengthCounts_transcript.txt"), optional: true, emit: full_len_counts
    tuple val(meta), path("uniqueCounts_transcript.txt"), optional: true, emit: unique_counts
    tuple val(meta), path("splicedCompatibleCounts_transcript.txt"), optional: true, emit: spliced_compat_counts
    tuple val(meta), path("distTable.tsv.gz"), optional: true, emit: dist_table
    tuple val(meta), path("rc_out/*.rds"), optional: true, emit: read_classes
    tuple val(meta), path("bambu_assembly.log"), emit: log
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def NDR_args = meta.NDR == "DEFAULT" ? "" : "--NDR=${meta.NDR}"
    def prefix = task.ext.prefix ?: "${meta.id}"
    def args = task.ext.args ?: ''
    def rds_list = rds.join(',')
    def yieldSize = task.ext.yieldsize ?: yieldsize
    def ref_gtf_arg = ref_gtf ? "--ref_gtf=${ref_gtf}" : ""
    def annotations_arg = annotations ? "--annotations=${annotations}" : ""
    """
    transcript_assembly.R \\
        --rds=${rds_list} \\
        --yieldsize=${yieldSize} \\
        --ref_genome=${ref_genome} \\
        ${ref_gtf_arg} \\
        ${annotations_arg} \\
        --ncore=${task.cpus} \\
        ${NDR_args} \\
        ${args} 2>&1 | tee bambu_assembly.log
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
        bambu: \$(Rscript -e "library(bambu); cat(as.character(packageVersion('bambu')))")
    END_VERSIONS
    """

    stub:
    """
    touch se.RData
    touch extended_annotations.gtf
    touch counts_gene.txt
    touch counts_transcript.txt
    touch CPM_transcript.txt
    touch fullLengthCounts_transcript.txt
    touch uniqueCounts_transcript.txt
    touch bambu_assembly.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: stub
        bambu: stub
    END_VERSIONS
    """
}
