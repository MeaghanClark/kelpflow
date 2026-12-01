process CALC_LR {
    tag "segment_${segment_id}"
    label 'process_medium'
    
    container "${projectDir}/containers/ngsparalog.sif"
    
    beforeScript = '''
    module load singularity-ce/singularity-ce.4.1.4
    export SINGULARITY_TMPDIR=${params.singularity_tmpdir}
    export TMPDIR=${params.tmpdir}
    mkdir -p "$SINGULARITY_TMPDIR"
    '''

    input:
    tuple val(segment_id), path(region_file), path(posfile)
    path bamlist
    path bam_files
    path bai_files
    tuple path(ref_fasta), path(ref_fai)

    output:
    tuple val(segment_id), path("Mpyr_LR_${segment_id}.tsv"), emit: lr

    script:
    """
    NINDS=\$(wc -l < ${bamlist})
    MIN_IND=\$(( (NINDS + 1) / 2 ))

    REGIONS=\$(cat ${region_file} | tr '\\n' ' ')

    samtools mpileup -b ${bamlist} -f ${ref_fasta} -r \${REGIONS} -l ${posfile} \\
        -A -a -q 0 -Q 0 --ff UNMAP,DUP,QCFAIL -d 110000 \\
        | ngsParalog calcLR -allow_overwrite 1 -infile - -outfile Mpyr_LR_${segment_id}.tsv \\
        -minQ 20 -minind \$MIN_IND -mincov 1
    """
}