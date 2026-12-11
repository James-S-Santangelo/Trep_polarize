# Diagnostics across outgroup sets: resolution rates, derived-allele
# frequency spectra of the polarized SNPs (an excess at high derived
# frequency is the signature of misorientation, e.g. from incomplete lineage
# sorting with a progenitor outgroup), est-sfs's unfolded SFS, agreement
# between sets, per-chunk rate estimates, and the input checks (callable
# fraction, outgroup coverage, reference check of the alignment).


rule summarize:
    input:
        calls=expand(
            f"{ANC_DIR}/{{oset}}/{{chrom}}_ancestral.tsv.gz",
            oset=OSETS,
            chrom=CHROMOSOMES,
        ),
        sfs=[
            f"{EST_DIR}/{o}/{c}/chunk{k}.sfs"
            for o in OSETS
            for c in CHROMOSOMES
            for k in CHUNKS[c]
        ],
        rates=[
            f"{EST_DIR}/{o}/{c}/chunk{k}_rates.tsv"
            for o in OSETS
            for c in CHROMOSOMES
            for k in CHUNKS[c]
        ],
        input_stats=[
            f"{EST_DIR}/{o}/{c}/chunk{k}_input_stats.tsv"
            for o in OSETS
            for c in CHROMOSOMES
            for k in CHUNKS[c]
        ],
        sites=expand(rules.build_sites.output.stats, chrom=CHROMOSOMES),
        callable=expand(rules.callable_mask.output.stats, chrom=CHROMOSOMES),
        maf=expand(rules.maf_outgroup_bases.output.stats, chrom=CHROMOSOMES),
        reads=[
            f"{OUTGROUP_DIR}/{og}/{c}_stats.tsv"
            for og, d in READ_OUTGROUPS.items()
            for c in CHROMS_OF[d["subgenome"]]
        ],
        order=rules.check_outgroup_order.output,
    output:
        pdf=f"{SUMMARY_DIR}/polarization_summary.pdf",
        tsv=f"{SUMMARY_DIR}/polarization_summary.tsv",
        agreement=f"{SUMMARY_DIR}/oset_agreement.tsv",
        rates=f"{SUMMARY_DIR}/est_sfs_rates.tsv",
        inputs=f"{SUMMARY_DIR}/input_checks.tsv",
    log:
        f"{LOGS}/summarize/summarize.log",
    conda:
        "../envs/summary.yaml"
    resources:
        mem_mb=lambda w, attempt: attempt * 32000,
        runtime=lambda w, attempt: attempt * 120,
    params:
        osets=OSETS,
        subgenome=SUBGENOME,
        cutoff=config["p_cutoff"],
        n_copies=EST["n_copies"],
    script:
        "../scripts/r/summarize.R"
