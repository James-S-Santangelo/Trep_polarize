# est-sfs per outgroup set x chromosome chunk. Chunks keep the true ratio of
# monomorphic sites to SNPs while staying small enough to run in parallel
# (est-sfs runtime grows with the number of sites). Each chunk estimates its
# own rates; they are collected in the summary to check they agree.
#
# est-sfs overwrites its seed file with a new seed, so the seed is written
# fresh inside the run rule rather than being a tracked input.


rule est_sfs_input:
    input:
        unpack(outgroup_inputs),
        sites=rules.build_sites.output.npz,
        order_check=rules.check_outgroup_order.output,
    output:
        data=temp(f"{EST_DIR}/{{oset}}/{{chrom}}/chunk{{chunk}}_data.txt"),
        index=temp(f"{EST_DIR}/{{oset}}/{{chrom}}/chunk{{chunk}}_snp_index.tsv"),
        stats=f"{EST_DIR}/{{oset}}/{{chrom}}/chunk{{chunk}}_input_stats.tsv",
    log:
        f"{LOGS}/est_sfs_input/{{oset}}/{{chrom}}_chunk{{chunk}}.log",
    conda:
        "../envs/est_sfs.yaml"
    resources:
        mem_mb=lambda w, attempt: attempt * EST["mem_mb"],
        runtime=lambda w, attempt: attempt * 60,
    params:
        script=f"{workflow.basedir}/scripts/python/est_sfs_input.py",
        outgroups=lambda w: " ".join(oset_outgroups(w.oset, SUBGENOME[w.chrom])),
        read_ogs=lambda w, input: " ".join(
            f"--read-outgroup {og}={input[og]}"
            for og in oset_outgroups(w.oset, SUBGENOME[w.chrom])
            if og in READ_OUTGROUPS
        ),
        start=lambda w: (int(w.chunk) - 1) * EST["chunk_size"] + 1,
        end=lambda w: min(int(w.chunk) * EST["chunk_size"], REF_LENGTHS[w.chrom]),
        n=EST["n_copies"],
        seed=lambda w: chunk_seed(EST["seed"], w.chrom, w.chunk),
    shell:
        """
        python3 {params.script} --sites {input.sites} --cactus {input.cactus} \
            {params.read_ogs} --outgroups {params.outgroups} \
            --start {params.start} --end {params.end} --n {params.n} \
            --seed {params.seed} --label {wildcards.oset}:{wildcards.chrom}:{wildcards.chunk} \
            --data {output.data} --index {output.index} --stats {output.stats} &>{log}
        """


rule run_est_sfs:
    input:
        data=rules.est_sfs_input.output.data,
    output:
        sfs=f"{EST_DIR}/{{oset}}/{{chrom}}/chunk{{chunk}}.sfs",
        pvals=temp(f"{EST_DIR}/{{oset}}/{{chrom}}/chunk{{chunk}}_pvals.txt"),
    log:
        f"{LOGS}/run_est_sfs/{{oset}}/{{chrom}}_chunk{{chunk}}.log",
    benchmark:
        f"{BENCH}/run_est_sfs/{{oset}}/{{chrom}}_chunk{{chunk}}.tsv"
    conda:
        "../envs/est_sfs.yaml"
    resources:
        mem_mb=lambda w, attempt: attempt * EST["mem_mb"],
        runtime=lambda w, attempt: attempt * EST["runtime_min"],
    params:
        dir=lambda w: f"{EST_DIR}/{w.oset}/{w.chrom}/chunk{w.chunk}_run",
        n_out=lambda w: len(oset_outgroups(w.oset, SUBGENOME[w.chrom])),
        model=EST["model"],
        nrandom=EST["nrandom"],
        seed=lambda w: chunk_seed(EST["seed"], w.chrom, w.chunk),
    shell:
        """
        (
            rm -rf {params.dir} && mkdir -p {params.dir}
            if [ ! -s {input.data} ]; then
                echo "Empty chunk: no sites"
                : >{output.sfs}
                : >{output.pvals}
            else
                printf 'n_outgroup %s\\nmodel %s\\nnrandom %s\\n' \
                    {params.n_out} {params.model} {params.nrandom} >{params.dir}/config.txt
                echo {params.seed} >{params.dir}/seed.txt
                est-sfs {params.dir}/config.txt {input.data} {params.dir}/seed.txt \
                    {output.sfs} {output.pvals}
            fi
            rm -rf {params.dir}
        ) &>{log}
        """


rule call_ancestral:
    input:
        index=rules.est_sfs_input.output.index,
        stats=rules.est_sfs_input.output.stats,
        pvals=rules.run_est_sfs.output.pvals,
    output:
        tsv=temp(f"{ANC_DIR}/{{oset}}/chunks/{{chrom}}_chunk{{chunk}}.tsv"),
        rates=f"{EST_DIR}/{{oset}}/{{chrom}}/chunk{{chunk}}_rates.tsv",
    log:
        f"{LOGS}/call_ancestral/{{oset}}/{{chrom}}_chunk{{chunk}}.log",
    conda:
        "../envs/est_sfs.yaml"
    resources:
        mem_mb=lambda w, attempt: attempt * EST["mem_mb"],
        runtime=lambda w, attempt: attempt * 60,
    params:
        script=f"{workflow.basedir}/scripts/python/call_ancestral.py",
        n_out=lambda w: len(oset_outgroups(w.oset, SUBGENOME[w.chrom])),
        cutoff=config["p_cutoff"],
    shell:
        """
        python3 {params.script} --index {input.index} --pvals {input.pvals} \
            --input-stats {input.stats} --n-outgroups {params.n_out} \
            --cutoff {params.cutoff} --chrom {wildcards.chrom} \
            --label {wildcards.oset}:{wildcards.chrom}:{wildcards.chunk} \
            --out {output.tsv} --rates {output.rates} &>{log}
        """


rule concat_ancestral_calls:
    input:
        lambda w: expand(
            rules.call_ancestral.output.tsv,
            oset=w.oset,
            chrom=w.chrom,
            chunk=chrom_chunks(w.chrom),
        ),
    output:
        tsv=f"{ANC_DIR}/{{oset}}/{{chrom}}_ancestral.tsv.gz",
        tbi=f"{ANC_DIR}/{{oset}}/{{chrom}}_ancestral.tsv.gz.tbi",
    log:
        f"{LOGS}/concat_ancestral_calls/{{oset}}_{{chrom}}.log",
    conda:
        "../envs/est_sfs.yaml"
    params:
        first=lambda w, input: input[0],
    shell:
        """
        (
            {{ head -1 {params.first}; for f in {input}; do tail -n +2 "$f"; done; }} \
                | bgzip -c >{output.tsv}
            tabix -s1 -b2 -e2 {output.tsv}
        ) &>{log}
        """


rule ancestral_vcf:
    """
    Sites-only copy of the panel VCF with INFO/AA (ancestral base, "." if
    unresolved), INFO/AA_PREF (P(REF is ancestral)) and INFO/AA_METHOD.
    Annotate any genotype VCF of the same sites with
    bcftools annotate -a <this> -c INFO/AA,INFO/AA_PREF,INFO/AA_METHOD.
    """
    input:
        vcf=config["panel_snp_vcf"],
        tsv=rules.concat_ancestral_calls.output.tsv,
    output:
        vcf=f"{ANC_DIR}/{{oset}}/{{chrom}}_ancestral.vcf.gz",
        tbi=f"{ANC_DIR}/{{oset}}/{{chrom}}_ancestral.vcf.gz.tbi",
    log:
        f"{LOGS}/ancestral_vcf/{{oset}}_{{chrom}}.log",
    conda:
        "../envs/htslib.yaml"
    params:
        hdr=lambda w: f"{ANC_DIR}/{w.oset}/{w.chrom}_aa_header.txt",
        annot=lambda w: f"{ANC_DIR}/{w.oset}/{w.chrom}_aa_annot.tsv.gz",
        desc=lambda w: (
            f"est-sfs, outgroups {','.join(oset_outgroups(w.oset, SUBGENOME[w.chrom]))}, "
            f"n={EST['n_copies']}, cutoff {config['p_cutoff']}"
        ),
    shell:
        """
        (
            printf '%s\\n' \
                '##INFO=<ID=AA,Number=1,Type=String,Description="Ancestral allele ({params.desc}); . = unresolved">' \
                '##INFO=<ID=AA_PREF,Number=1,Type=Float,Description="Probability that REF is the ancestral allele (est-sfs)">' \
                '##INFO=<ID=AA_METHOD,Number=1,Type=String,Description="p_major, node1, p_fixed or tie (see Trep_polarize README)">' \
                >{params.hdr}
            zcat {input.tsv} \
                | awk -F'\\t' -v OFS='\\t' 'NR > 1 {{ if ($10 == "NA") $10 = "."; print $1, $2, $3, $4, $12, $10, $11 }}' \
                | bgzip -c >{params.annot}
            tabix -s1 -b2 -e2 {params.annot}
            bcftools +fill-tags -Ou {input.vcf} -- -t AC,AN \
                | bcftools view -G -Ou \
                | bcftools annotate -a {params.annot} -h {params.hdr} \
                    -c CHROM,POS,REF,ALT,INFO/AA,INFO/AA_PREF,INFO/AA_METHOD \
                    -Oz -o {output.vcf}
            tabix -p vcf {output.vcf}
            rm -f {params.annot} {params.annot}.tbi {params.hdr}
        ) &>{log}
        """
