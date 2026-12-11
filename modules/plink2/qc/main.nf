process PLINK2_QC {
    tag "$meta.id"
    label 'process_medium'

    conda 'bioconda::plink2=2.0.0b1.post4'
    container 'quay.io/biocontainers/plink2:2.0.0b1.post4--hea6131b_0'

    input:
    tuple val(meta), path(vcf)
    path sample_metadata

    output:
    tuple val(meta), path('*.qc.vcf.gz')      , emit: vcf
    tuple val(meta), path('*.qc_summary.tsv') , emit: summary
    path 'versions.yml'                       , emit: versions

    script:
    def prefix = meta.id
    """
    # Unrelated samples: founders only (no parents listed in the 1000 Genomes pedigree).
    awk 'BEGIN{print "#IID"} NR>1 && \$3==0 && \$4==0 {print \$2}' $sample_metadata > founders.txt

    summary=${prefix}.qc_summary.tsv
    printf 'region\\tstep\\tsamples\\tvariants\\n' > \$summary
    log_step() {
        printf '%s\\t%s\\t%s\\t%s\\n' ${prefix} "\$1" \\
            "\$(grep -vc '^#' \$2.psam)" "\$(grep -vc '^#' \$2.pvar)" >> \$summary
    }

    plink2 --vcf $vcf --keep founders.txt --make-pgen --out s0 --threads $task.cpus
    log_step 'founders_all_variants' s0

    plink2 --pfile s0 --snps-only just-acgt --max-alleles 2 --make-pgen --out s1 --threads $task.cpus
    log_step 'biallelic_snps' s1

    plink2 --pfile s1 --mind ${params.max_sample_missing} --make-pgen --out s2 --threads $task.cpus
    log_step 'sample_missingness' s2

    plink2 --pfile s2 --geno ${params.max_variant_missing} --make-pgen --out s3 --threads $task.cpus
    log_step 'variant_missingness' s3

    plink2 --pfile s3 --maf ${params.min_maf} --make-pgen --out s4 --threads $task.cpus
    log_step 'maf' s4

    # HWE is tested within each super-population (pooled ancestries violate HWE through
    # population structure); a variant is removed if it fails in any super-population.
    : > hwe_fail.txt
    for pop in \$(awk 'NR>1 && \$3==0 && \$4==0 {print \$7}' $sample_metadata | sort -u); do
        awk -v p=\$pop 'BEGIN{print "#IID"} NR>1 && \$3==0 && \$4==0 && \$7==p {print \$2}' $sample_metadata > keep_\$pop.txt
        plink2 --pfile s4 --keep keep_\$pop.txt --hardy --out hwe_\$pop --threads $task.cpus
        awk -v t=${params.min_hwe_p} 'NR==1 {for (i=1;i<=NF;i++) {if (\$i=="P") pc=i; if (\$i=="ID") ic=i}; next} \$pc!="NA" && \$pc<t {print \$ic}' hwe_\$pop.hardy >> hwe_fail.txt
    done
    sort -u hwe_fail.txt -o hwe_fail.txt

    plink2 --pfile s4 --exclude hwe_fail.txt --make-pgen --out s5 --threads $task.cpus
    log_step 'hwe' s5

    plink2 --pfile s5 --export vcf bgz --out ${prefix}.qc --threads $task.cpus

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        plink2: \$(plink2 --version | sed -e 's/PLINK v//; s/ .*//')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.qc.vcf.gz ${meta.id}.qc_summary.tsv
    echo '"${task.process}": {plink2: stub}' > versions.yml
    """
}
