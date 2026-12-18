process GENERATE_GENO_LIKELIHOODS {
    label 'process_high'
    module 'angsd/0.940'

    input:
    val(scaffold)
    path(bamlist)
    path(bam_files)
    path(bai_files)
    path(sites)
    path(depth_cutoff)

    output:
    tuple val(scaffold), path("genotypes_${scaffold}.beagle.gz"), emit: beagle
    tuple val(scaffold), path("ld_input_${scaffold}.beagle.gz"), path("ld_sites_${scaffold}.pos.gz"), emit: ld_input

    script:
    """
    set -euo pipefail

    # Filter sites for this scaffold only
    zcat ${sites} | awk -v scaffold="${scaffold}" '\$1 == scaffold' > sites_${scaffold}.txt
    N_SITES_FILT=\$(wc -l < sites_${scaffold}.txt)
    
    if [ \$N_SITES_FILT -eq 0 ]; then
        echo "ERROR: No sites found for scaffold ${scaffold}" >&2
        exit 1
    fi

    angsd sites index sites_${scaffold}.txt

    max_depth=\$(cat ${depth_cutoff} | awk '{print \$NF}')

    angsd \\
      -b ${bamlist} \\
      -sites sites_${scaffold}.txt \\
      -GL 1 \\
      -doMajorMinor 1 \\
      -doMaf 1 \\
      -doCounts 1 \\
      -SNP_pval ${params.angsd_snp_pval} \\
      -minMapQ 20 -minQ 20 \\
      -setMaxDepth \$max_depth \\
      -doGlf 2 \\
      -nThreads ${task.cpus} \\
      -out genotypes_${scaffold}

    # pos file from the beagle markers (scaffold_pos; split on the LAST underscore)
    zcat genotypes_${scaffold}.beagle.gz | tail -n +2 | cut -f1 | \\
      awk 'BEGIN{OFS="\\t"} {n=split(\$1,a,"_"); p=a[n]; c=substr(\$1,1,length(\$1)-length(p)-1); print c,p}' | \\
      gzip > ld_sites_${scaffold}.pos.gz

    # ngsLD geno: no header, no marker/allele columns
    zcat genotypes_${scaffold}.beagle.gz | tail -n +2 | cut -f4- | gzip > ld_input_${scaffold}.beagle.gz

    N_POS=\$(zcat ld_sites_${scaffold}.pos.gz | wc -l)
    N_GENO=\$(zcat ld_input_${scaffold}.beagle.gz | wc -l)
    [ "\$N_POS" -gt 0 ] && [ "\$N_POS" -eq "\$N_GENO" ] || { echo "ERROR: pos/geno mismatch (\$N_POS vs \$N_GENO)" >&2; exit 1; }
    """
}