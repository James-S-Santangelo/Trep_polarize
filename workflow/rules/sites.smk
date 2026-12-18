# Callable sites, per chromosome, defined with the same filters as the
# reference panel's filtered VCFs, so that est-sfs (and diversity statistics
# downstream) count monomorphic sites on the same footing as the panel SNPs:
#
#   panel filter (clover_ref_panel)            callable-site equivalent here
#   freebayes --min-mapping-quality 30         depth counts only reads with
#                                              MAPQ >= callable.min_mapq
#   genotype masked when GQ < 20               sample "called" when that depth
#                                              is >= callable.min_depth (chosen
#                                              from panel_gq_sites calibration)
#   site missingness <= 20%                    >= (1 - max_missing) of samples
#                                              called
#   site depth <= 2 x chromosome median        summed depth <= max_depth_x_median
#                                              x its median at panel SNPs
#   any variant record that failed a filter    excluded (normalized BCF spans
#                                              and duplicate positions)
#
# Outputs used elsewhere: sites/{chrom}/sites.npz (est-sfs input) and
# callable/callable_sites.bed.gz (every site est-sfs could use: callable
# monomorphic sites plus kept panel SNPs; the denominator for diversity
# statistics). QC: summary/callable_qc.pdf.


localrules:
    panel_samples_file,


rule panel_samples_file:
    """Panel samples (the final VCF's header), one per line."""
    output:
        f"{CALLABLE_DIR}/panel_samples.txt",
    log:
        f"{LOGS}/panel_samples_file/panel_samples_file.log",
    conda:
        "../envs/htslib.yaml"
    params:
        samples=lambda w: " ".join(panel_samples_checked()),
    shell:
        """
        printf '%s\\n' {params.samples} >{output} 2>{log}
        """


rule sample_depth:
    """
    Per-sample depth of reads with MAPQ >= callable.min_mapq (freebayes'
    --min-mapping-quality in the panel), duplicates/secondary/QC-fail
    excluded (mosdepth default flags), in mosdepth --quantize bins.
    --fast-mode: mate overlaps are not corrected, as freebayes counts both
    mates.
    """
    input:
        unpack(panel_bam),
    output:
        bed=f"{DEPTH_DIR}/{{sample}}.quantized.bed.gz",
        csi=f"{DEPTH_DIR}/{{sample}}.quantized.bed.gz.csi",
        summary=f"{DEPTH_DIR}/{{sample}}.mosdepth.summary.txt",
        dist=f"{DEPTH_DIR}/{{sample}}.mosdepth.global.dist.txt",
    log:
        f"{LOGS}/sample_depth/{{sample}}.log",
    benchmark:
        f"{BENCH}/sample_depth/{{sample}}.tsv"
    conda:
        "../envs/depth.yaml"
    threads: CALL["mosdepth_threads"]
    resources:
        mem_mb=lambda w, attempt: attempt * CALL["mosdepth_mem_mb"],
        runtime=lambda w, attempt: attempt * CALL["mosdepth_runtime_min"],
    params:
        prefix=f"{DEPTH_DIR}/{{sample}}",
        mapq=CALL["min_mapq"],
        quantize=QUANTIZE,
    shell:
        """
        mosdepth --no-per-base --fast-mode --mapq {params.mapq} \
            --quantize {params.quantize} --threads {threads} \
            {params.prefix} {input.bam} &>{log}
        """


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
    """
    BED of the REF span of every variant record the panel called on this
    chromosome before any filter (the decomposed, normalized BCF), plus the
    positions the panel dropped for carrying duplicate records (absent from
    that BCF). Every base in them is excluded from the monomorphic sites.
    """
    input:
        vcf=config["panel_normalized_vcf"],
        dups=optional_panel_file("panel_duplicate_positions"),
    output:
        temp(f"{SITES_DIR}/{{chrom}}/raw_variant_spans.bed.gz"),
    log:
        f"{LOGS}/raw_variant_spans/{{chrom}}.log",
    conda:
        "../envs/htslib.yaml"
    params:
        tmp=lambda w: f"{SITES_DIR}/{w.chrom}/raw_variant_spans.tmp.bed",
    shell:
        """
        (
            bcftools query -t {wildcards.chrom} -f '%POS0\\t%END\\n' {input.vcf} \
                >{params.tmp}
            for f in {input.dups}; do
                zcat "$f" | awk -v c={wildcards.chrom} '$1 == c {{print $2 - 1 "\\t" $2}}' \
                    >>{params.tmp}
            done
            gzip -c {params.tmp} >{output} && rm {params.tmp}
        ) 2>{log}
        """


rule panel_gq_sites:
    """
    GQ against depth at every callable.calibration_thin-th SNP of the
    normalized BCF (all SNPs before filtering), for the panel samples:
      sites: per SNP, how many samples have GQ >= min_gq, i.e. the panel's
             own missingness at that site (compared with the depth-based
             prediction in callable_mask)
      calib: P(GQ >= min_gq) by depth, for genotypes whose reads all carry
             REF (as at an invariant site) and those with ALT reads; used to
             choose callable.min_depth
    """
    input:
        vcf=config["panel_normalized_vcf"],
        samples=rules.panel_samples_file.output,
    output:
        sites=f"{CALLABLE_DIR}/gq_check/{{chrom}}_gq_sites.tsv.gz",
        calib=f"{CALLABLE_DIR}/gq_check/{{chrom}}_gq_by_depth.tsv",
    log:
        f"{LOGS}/panel_gq_sites/{{chrom}}.log",
    benchmark:
        f"{BENCH}/panel_gq_sites/{{chrom}}.tsv"
    conda:
        "../envs/htslib.yaml"
    resources:
        runtime=lambda w, attempt: attempt * CALL["runtime_min"],
    params:
        awk=f"{workflow.basedir}/scripts/awk/gq_depth.awk",
        thin=CALL["calibration_thin"],
        min_gq=CALL["min_gq"],
        tmp=lambda w: f"{CALLABLE_DIR}/gq_check/{w.chrom}",
    shell:
        """
        (
            set -o pipefail
            bcftools query -t {wildcards.chrom} -i 'TYPE="snp"' -f '%CHROM\\t%POS\\n' {input.vcf} \
                | awk -v n={params.thin} 'NR % n == 0' >{params.tmp}.thin.tsv
            bcftools view -T {params.tmp}.thin.tsv \
                -S {input.samples} --force-samples -Ou {input.vcf} \
                | bcftools query -i 'TYPE="snp"' -f '%POS[\\t%GQ:%DP:%AD]\\n' \
                | awk -v chrom={wildcards.chrom} -v min_gq={params.min_gq} -v max_dp=60 \
                    -v sites={params.tmp}.sites.tsv -v calib={output.calib} -f {params.awk}
            gzip -c {params.tmp}.sites.tsv >{output.sites}
            rm {params.tmp}.thin.tsv {params.tmp}.sites.tsv
        ) 2>{log}
        """


rule callable_mask:
    """
    Depth-based callable mask (see callable_mask.py), with its comparison to
    the panel's own missingness at the panel_gq_sites SNPs and windows along
    the chromosome for the QC report.
    """
    input:
        beds=panel_depth_beds,
        snps=rules.panel_snps.output,
        gq_sites=rules.panel_gq_sites.output.sites,
        panel_depth=optional_panel_file("panel_site_depth"),
    output:
        npz=f"{SITES_DIR}/{{chrom}}/callable.npz",
        stats=f"{SITES_DIR}/{{chrom}}/callable_stats.tsv",
        windows=f"{CALLABLE_DIR}/qc/{{chrom}}_windows.tsv",
        snp_check=f"{CALLABLE_DIR}/qc/{{chrom}}_missingness_check.tsv.gz",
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
        max_missing=CALL["max_missing"],
        x_median=(
            f"--max-depth-x-median {CALL['max_depth_x_median']}"
            if CALL.get("max_depth_x_median")
            else ""
        ),
        panel_depth=lambda w, input: (
            f"--panel-depth {input.panel_depth}" if input.panel_depth else ""
        ),
        window=CALL["window_bp"],
    shell:
        """
        python3 {params.script} --beds {input.beds} --chrom {wildcards.chrom} \
            --length {params.length} --min-depth {params.min_depth} \
            --max-missing {params.max_missing} {params.x_median} \
            --snps {input.snps} --gq-sites {input.gq_sites} {params.panel_depth} \
            --window {params.window} --out {output.npz} --stats {output.stats} \
            --windows {output.windows} --snp-check {output.snp_check} &>{log}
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
        bed=temp(f"{SITES_DIR}/{{chrom}}/callable_sites.bed"),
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
        outside=CALL["snps_outside_mask"],
    shell:
        """
        python3 {params.script} --ref {input.ref} --chrom {wildcards.chrom} \
            --length {params.length} --snps {input.snps} --spans {input.spans} \
            --callable {input.callable} --pad {params.pad} \
            --snps-outside-mask {params.outside} \
            --mono-fraction {params.mono_fraction} --seed {params.seed} \
            --out {output.npz} --stats {output.stats} --bed {output.bed} &>{log}
        """


rule callable_sites_bed:
    """
    Genome-wide BED of the callable sites (monomorphic + kept panel SNPs),
    in chromosomes_file order, bgzipped and indexed.
    """
    input:
        expand(rules.build_sites.output.bed, chrom=CHROMOSOMES),
    output:
        bed=f"{CALLABLE_DIR}/callable_sites.bed.gz",
        tbi=f"{CALLABLE_DIR}/callable_sites.bed.gz.tbi",
    log:
        f"{LOGS}/callable_sites_bed/callable_sites_bed.log",
    conda:
        "../envs/htslib.yaml"
    shell:
        """
        (cat {input} | bgzip -c >{output.bed} && tabix -p bed {output.bed}) 2>{log}
        """
