# Outgroup base at every T. repens position, per chromosome:
#  - from the Cactus MAF for every assembly (one array per genome, looked up
#    by name later, so column order can never swap outgroups);
#  - from read pileups for read-based outgroups (e.g. T. pallescens), only on
#    chromosomes of the subgenome they stand in for.

RC = config["read_calls"]


rule maf_outgroup_bases:
    input:
        maf=rules.hal2maf.output.maf,
        ref=config["reference"],
    output:
        npz=f"{OUTGROUP_DIR}/cactus/{{chrom}}.npz",
        stats=f"{OUTGROUP_DIR}/cactus/{{chrom}}_stats.tsv",
        windows=f"{OUTGROUP_DIR}/cactus/{{chrom}}_windows.tsv",
    log:
        f"{LOGS}/maf_outgroup_bases/{{chrom}}.log",
    benchmark:
        f"{BENCH}/maf_outgroup_bases/{{chrom}}.tsv"
    conda:
        "../envs/htslib.yaml"
    resources:
        mem_mb=lambda w, attempt: attempt * H2M["parse_mem_mb"],
        runtime=lambda w, attempt: attempt * H2M["runtime_min"],
    params:
        script=f"{workflow.basedir}/scripts/python/maf_to_bases.py",
        length=lambda w: REF_LENGTHS[w.chrom],
        ref_genome=lambda w: FOCAL_OF[SUBGENOME[w.chrom]],
        genomes=" ".join(CACTUS_OUTGROUPS),
        max_mis=H2M["max_ref_mismatch_frac"],
        window=H2M["qc_window_bp"],
    shell:
        """
        python3 {params.script} --maf {input.maf} --ref {input.ref} \
            --chrom {wildcards.chrom} --length {params.length} \
            --ref-genome {params.ref_genome} --genomes {params.genomes} \
            --max-ref-mismatch-frac {params.max_mis} \
            --out {output.npz} --stats {output.stats} \
            --windows {output.windows} --window-size {params.window} &>{log}
        """


rule read_outgroup_bases:
    """
    Per-sample base calls from bcftools mpileup allele depths (indels
    skipped), combined across the outgroup's BAMs (they must agree).
    """
    input:
        bams=lambda w: READ_OUTGROUPS[w.read_og]["bams"],
        bais=lambda w: [bam_index(b) for b in READ_OUTGROUPS[w.read_og]["bams"]],
        ref=config["reference"],
    output:
        npz=f"{OUTGROUP_DIR}/{{read_og}}/{{chrom}}.npz",
        stats=f"{OUTGROUP_DIR}/{{read_og}}/{{chrom}}_stats.tsv",
    log:
        f"{LOGS}/read_outgroup_bases/{{read_og}}_{{chrom}}.log",
    benchmark:
        f"{BENCH}/read_outgroup_bases/{{read_og}}_{{chrom}}.tsv"
    conda:
        "../envs/htslib.yaml"
    resources:
        mem_mb=lambda w, attempt: attempt * RC["mem_mb"],
        runtime=lambda w, attempt: attempt * RC["runtime_min"],
    params:
        script=f"{workflow.basedir}/scripts/python/read_bases.py",
        length=lambda w: REF_LENGTHS[w.chrom],
        n=lambda w: len(READ_OUTGROUPS[w.read_og]["bams"]),
        mapq=RC["min_mapq"],
        baseq=RC["min_baseq"],
        min_dp=RC["min_depth"],
        mult=RC["max_depth_mult"],
        cap=f"--max-depth {RC['max_depth']}" if RC.get("max_depth") else "",
        frac=RC["min_major_frac"],
        # mpileup's own per-file depth cap: generous, the script applies the real one
        mp_cap=RC.get("mpileup_max_depth", 10000),
    shell:
        """
        (bcftools mpileup -f {input.ref} -r {wildcards.chrom} -a FORMAT/AD -I \
            -q {params.mapq} -Q {params.baseq} -d {params.mp_cap} -Ou {input.bams} \
            | bcftools query -f '%POS\\t%REF\\t%ALT[\\t%AD]\\n' \
            | python3 {params.script} --chrom {wildcards.chrom} \
                --length {params.length} --n-samples {params.n} \
                --min-depth {params.min_dp} --max-depth-mult {params.mult} {params.cap} \
                --min-major-frac {params.frac} \
                --out {output.npz} --stats {output.stats}) &>{log}
        """
