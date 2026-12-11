# Sites given to est-sfs, per chromosome: every panel SNP plus callable
# monomorphic positions, so est-sfs estimates outgroup branch rates from the
# genome-wide mix of variable and invariant sites, not from SNPs alone.
# Callable = enough panel samples at depth >= min_depth (mosdepth quantize
# bins, matching the panel's DP < 5 genotype masking); anything inside a raw
# (pre-filter) variant record is excluded, so filtered-out sites are not
# counted as monomorphic.

CALL = config["callable"]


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


rule raw_variant_spans:
    """BED of the REF span of every raw, unfiltered variant record."""
    input:
        vcf=config["raw_vcf"],
    output:
        temp(f"{SITES_DIR}/{{chrom}}/raw_variant_spans.bed.gz"),
    log:
        f"{LOGS}/raw_variant_spans/{{chrom}}.log",
    conda:
        "../envs/htslib.yaml"
    shell:
        """
        (bcftools query -t {wildcards.chrom} -f '%POS0\\t%END\\n' {input.vcf} \
            | gzip -c >{output}) 2>{log}
        """


rule callable_mask:
    input:
        beds=[MOSDEPTH_BEDS[s] for s in PANEL_SAMPLES],
    output:
        npz=f"{SITES_DIR}/{{chrom}}/callable.npz",
        stats=f"{SITES_DIR}/{{chrom}}/callable_stats.tsv",
    log:
        f"{LOGS}/callable_mask/{{chrom}}.log",
    benchmark:
        f"{BENCH}/callable_mask/{{chrom}}.tsv"
    conda:
        "../envs/htslib.yaml"
    resources:
        mem_mb=lambda w, attempt: attempt * CALL["mem_mb"],
        runtime=lambda w, attempt: attempt * CALL["runtime_min"],
    params:
        script=f"{workflow.basedir}/scripts/python/callable_mask.py",
        length=lambda w: REF_LENGTHS[w.chrom],
        min_depth=CALL["min_depth"],
        min_frac=CALL["min_sample_frac"],
        max_depth=(
            f"--max-total-depth {CALL['max_total_depth']}"
            if CALL.get("max_total_depth")
            else ""
        ),
    shell:
        """
        python3 {params.script} --beds {input.beds} --chrom {wildcards.chrom} \
            --length {params.length} --min-depth {params.min_depth} \
            --min-sample-frac {params.min_frac} {params.max_depth} \
            --out {output.npz} --stats {output.stats} &>{log}
        """


rule build_sites:
    input:
        ref=config["reference"],
        snps=rules.panel_snps.output,
        spans=rules.raw_variant_spans.output,
        callable=rules.callable_mask.output.npz,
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
        mem_mb=lambda w, attempt: attempt * CALL["mem_mb"],
        runtime=lambda w, attempt: attempt * CALL["runtime_min"],
    params:
        script=f"{workflow.basedir}/scripts/python/build_sites.py",
        length=lambda w: REF_LENGTHS[w.chrom],
        seed=lambda w: chunk_seed(EST["seed"], w.chrom, 0),
        pad=CALL["variant_pad"],
        mono_fraction=EST["mono_fraction"],
    shell:
        """
        python3 {params.script} --ref {input.ref} --chrom {wildcards.chrom} \
            --length {params.length} --snps {input.snps} --spans {input.spans} \
            --callable {input.callable} --pad {params.pad} \
            --mono-fraction {params.mono_fraction} --seed {params.seed} \
            --out {output.npz} --stats {output.stats} &>{log}
        """
