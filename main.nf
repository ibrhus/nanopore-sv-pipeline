nextflow.enable.dsl=2

/*
 * Structural variant calling pipeline for Oxford Nanopore reads (chr21)
 *
 *   1. RAW_QC        samtools stats on the unaligned BAM
 *   2. ALIGN_READS   minimap2 alignment, sort and index
 *   3. ALIGN_QC      flagstat and coverage
 *   4. CALL_SVS      Sniffles2 (germline mode)
 *   5. FILTER_SVS    bcftools filter: PASS, QUAL and read support
 *   6. BENCHMARK_SVS Truvari comparison with a truth set
 *
 * Settings live in nextflow.config; override any of them on the command line,
 * for example: nextflow run main.nf --outdir results_test
 */

// STEP 1: Unaligned BAM Quality Control
process RAW_QC {
    tag "$sample_id"
    publishDir "${params.outdir}/${sample_id}/01_raw_qc", mode: 'copy'

    input:
    tuple val(sample_id), path(ubam)

    output:
    path "${sample_id}.ubam.stats.txt"

    script:
    """
    samtools stats -@ ${task.cpus} ${ubam} > ${sample_id}.ubam.stats.txt
    """
}

// STEP 2: Convert uBAM to FASTQ, align with minimap2 (--MD --cs -Y), sort and index
process ALIGN_READS {
    tag "$sample_id"
    publishDir "${params.outdir}/${sample_id}/02_aligned", mode: 'copy'

    input:
    tuple val(sample_id), path(ubam)
    path ref

    output:
    tuple val(sample_id), path("${sample_id}.GRCh38.bam"), path("${sample_id}.GRCh38.bam.bai")

    script:
    """
    samtools fastq -@ ${task.cpus} ${ubam} | \\
        minimap2 -ax map-ont --MD --cs -Y -t ${task.cpus} \\
        -R "@RG\\tID:${sample_id}\\tSM:${sample_id}" ${ref} - | \\
        samtools sort -@ ${task.cpus} -o ${sample_id}.GRCh38.bam

    samtools index -@ ${task.cpus} ${sample_id}.GRCh38.bam
    """
}

// STEP 3: Post-alignment QC and chromosome 21 coverage
process ALIGN_QC {
    tag "$sample_id"
    publishDir "${params.outdir}/${sample_id}/03_align_qc", mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    path "${sample_id}.flagstat.txt"
    path "${sample_id}.coverage.txt"

    script:
    """
    samtools flagstat -@ ${task.cpus} ${bam} > ${sample_id}.flagstat.txt
    samtools coverage ${bam} > ${sample_id}.coverage.txt
    """
}

// STEP 4: Structural variant calling with Sniffles2 (germline mode)
// For low-frequency (mosaic) variants, add --mosaic to the sniffles command.
process CALL_SVS {
    tag "$sample_id"
    publishDir "${params.outdir}/${sample_id}/04_raw_vcf", mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)
    path ref

    output:
    tuple val(sample_id), path("${sample_id}.noQC.vcf.gz"), path("${sample_id}.noQC.vcf.gz.tbi")

    script:
    """
    sniffles \\
        --input ${bam} \\
        --vcf ${sample_id}.noQC.vcf.gz \\
        --reference ${ref} \\
        --threads ${task.cpus}

    tabix -f -p vcf ${sample_id}.noQC.vcf.gz
    """
}

// STEP 5: Quality filtering with BCFtools
process FILTER_SVS {
    tag "$sample_id"
    publishDir "${params.outdir}/${sample_id}/05_filtered_vcf", mode: 'copy'

    input:
    tuple val(sample_id), path(vcf), path(tbi)

    output:
    tuple val(sample_id), path("${sample_id}.filtered.vcf.gz"), path("${sample_id}.filtered.vcf.gz.tbi")

    script:
    """
    bcftools view \\
        -f PASS \\
        -i 'QUAL>=${params.min_qual} && INFO/SUPPORT>=${params.min_support}' \\
        -Oz -o ${sample_id}.filtered.vcf.gz \\
        ${vcf}

    tabix -f -p vcf ${sample_id}.filtered.vcf.gz
    """
}

// STEP 6: Benchmark against the truth set with Truvari
// --sizemax raises Truvari's default 50 kb limit so large SVs are included.
process BENCHMARK_SVS {
    tag "$sample_id"
    publishDir "${params.outdir}/${sample_id}/06_benchmark", mode: 'copy'

    input:
    tuple val(sample_id), path(vcf), path(tbi)
    path truthset
    path truthset_tbi
    path ref

    output:
    path "${sample_id}_truvari/*"

    script:
    """
    truvari bench \\
        -b ${truthset} \\
        -c ${vcf} \\
        -f ${ref} \\
        --sizemax ${params.sizemax} \\
        -o ${sample_id}_truvari/
    """
}

// WORKFLOW DEFINITION
workflow {
    // The name of each sample's folder becomes the sample name
    ubam_ch = Channel
        .fromPath(params.samples)
        .map { file -> tuple(file.parent.name, file) }

    ref_ch    = file(params.ref)
    truth_ch  = file(params.truthset)
    truth_tbi = file("${params.truthset}.tbi")

    RAW_QC(ubam_ch)
    aligned_ch  = ALIGN_READS(ubam_ch, ref_ch)
    ALIGN_QC(aligned_ch)
    raw_vcf_ch  = CALL_SVS(aligned_ch, ref_ch)
    filt_vcf_ch = FILTER_SVS(raw_vcf_ch)
    BENCHMARK_SVS(filt_vcf_ch, truth_ch, truth_tbi, ref_ch)
}
