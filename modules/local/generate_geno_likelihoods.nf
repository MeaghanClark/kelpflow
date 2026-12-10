process GENERATE_GENO_LIKELIHOODS {
    label 'process_high'
    module 'angsd/0.940'

    input:
    val(contig)
    path(bamlist)
    path(bam_files)
    path(bai_files)
    path(sites)
    path(depth_cutoff)

    output:
    tuple val(contig), path("genotypes.beagle.gz"), emit: beagle
    tuple val(contig), path("ld_input.beagle.gz"), path("ld_sites.pos.gz"), emit: ld_input

    script:
    """
    set -euo pipefail

    # Filter sites for this contig only
    zcat ${sites} | awk -v contig="${contig}" '\$1 == contig' > sites_${contig}.txt
    N_SITES_FILT=\$(wc -l < sites_${contig}.txt)
    
    if [ \$N_SITES_FILT -eq 0 ]; then
        echo "ERROR: No sites found for contig ${contig}" >&2
        exit 1
    fi

    angsd sites index sites_${contig}.txt

    max_depth=\$(cat ${depth_cutoff} | awk '{print \$NF}')

    angsd \\
      -b ${bamlist} \\
      -sites sites_${contig}.txt \\
      -GL 1 \\
      -doMajorMinor 1 \\
      -doMaf 1 \\
      -doCounts 1 \\
      -SNP_pval ${params.angsd_snp_pval} \\
      -minMapQ 20 -minQ 20 \\
      -setMaxDepth \$max_depth \\
      -doGlf 2 \\
      -nThreads ${task.cpus} \\
      -out genotypes

    # pos file from the beagle markers (contig_pos; split on the LAST underscore)
    zcat genotypes.beagle.gz | tail -n +2 | cut -f1 | \\
      awk 'BEGIN{OFS="\\t"} {n=split(\$1,a,"_"); p=a[n]; c=substr(\$1,1,length(\$1)-length(p)-1); print c,p}' | \\
      gzip > ld_sites.pos.gz

    # ngsLD geno: no header, no marker/allele columns
    zcat genotypes.beagle.gz | tail -n +2 | cut -f4- | gzip > ld_input.beagle.gz

    N_POS=\$(zcat ld_sites.pos.gz | wc -l)
    N_GENO=\$(zcat ld_input.beagle.gz | wc -l)
    [ "\$N_POS" -gt 0 ] && [ "\$N_POS" -eq "\$N_GENO" ] || { echo "ERROR: pos/geno mismatch (\$N_POS vs \$N_GENO)" >&2; exit 1; }
    """
}