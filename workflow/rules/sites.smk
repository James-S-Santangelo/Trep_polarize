# Sites given to est-sfs, per chromosome: the panel SNPs plus every callable
# invariant site. Callable sites come from clover_ref_panel
# (callable/callable_sites.bed.gz, rules/callable.smk there): positions where
# the panel's own filters (MAPQ, GQ-equivalent depth, site missingness, depth
# bound) would pass, with no variant record of any kind, plus the final SNPs
# inside that mask. Its QC is in clover_ref_panel's qc/callable/.

SITES = config["sites"]


rule panel_snps:
    """
    Biallelic SNPs of the panel with AC/AN recomputed from the genotypes
    (AN, not 2 x samples, so missing genotypes are handled).
    """
    input:
        vcf=config["panel_snp_vcf"],
    output:
        temp(f"{SITES_DIR}/{{chrom}}/panel_snps.tsv.gz"),
    log:
        f"{LOGS}/panel_snps/{{chrom}}.log",
    conda:
        "../envs/htslib.yaml"
    shell:
        """
        (
            bcftools view -m2 -M2 -v snps -r {wildcards.chrom} {input.vcf} -Ou \
                | bcftools +fill-tags -Ou -- -t AC,AN \
                | bcftools query -f '%POS\\t%REF\\t%ALT\\t%INFO/AC\\t%INFO/AN\\n' \
                | gzip -c >{output}
            [ "$(head -1 < <(zcat {output}) | wc -l)" -eq 1 ]
        ) 2>{log}
        """


rule build_sites:
    input:
        ref=config["reference"],
        snps=rules.panel_snps.output,
        bed=config["callable_sites_bed"],
        tbi=f"{config['callable_sites_bed']}.tbi",
    output:
        npz=f"{SITES_DIR}/{{chrom}}/sites.npz",
        stats=f"{SITES_DIR}/{{chrom}}/sites_stats.tsv",
    log:
        f"{LOGS}/build_sites/{{chrom}}.log",
    benchmark:
        f"{BENCH}/build_sites/{{chrom}}.tsv"
    conda:
        "../envs/htslib.yaml"
    resources:
        mem_mb=lambda w, attempt: attempt * SITES["mem_mb"],
        runtime=lambda w, attempt: attempt * SITES["runtime_min"],
    params:
        script=f"{workflow.basedir}/scripts/python/build_sites.py",
        length=lambda w: REF_LENGTHS[w.chrom],
        seed=lambda w: chunk_seed(EST["seed"], w.chrom, 0),
        mono_fraction=EST["mono_fraction"],
        outside=SITES["snps_outside_mask"],
    shell:
        """
        python3 {params.script} --ref {input.ref} --chrom {wildcards.chrom} \
            --length {params.length} --snps {input.snps} --callable-bed {input.bed} \
            --snps-outside-mask {params.outside} \
            --mono-fraction {params.mono_fraction} --seed {params.seed} \
            --out {output.npz} --stats {output.stats} &>{log}
        """
