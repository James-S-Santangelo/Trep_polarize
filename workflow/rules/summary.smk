# Reports. plot_species_tree is part of the tree-only first step (target it
# directly); plot_cactus_qc needs the Cactus alignment and the MAF parsing.
#
# Diagnostics across outgroup sets (summarize): resolution rates, derived-allele
# frequency spectra of the polarized SNPs (an excess at high derived
# frequency is the signature of misorientation, e.g. from incomplete lineage
# sorting with a progenitor outgroup), est-sfs's unfolded SFS, agreement
# between sets, per-chunk rate estimates, and the input checks (callable
# fraction, outgroup coverage, reference check of the alignment).


rule plot_species_tree:
    input:
        tree_nt=expand(rules.branch_support.output.tree, dtype="nt"),
        table_nt=expand(rules.branch_support.output.table, dtype="nt"),
        astral_nt=expand(rules.branch_support.output.astral, dtype="nt"),
        tree_aa=expand(rules.branch_support.output.tree, dtype="aa"),
        table_aa=expand(rules.branch_support.output.table, dtype="aa"),
        astral_aa=expand(rules.branch_support.output.astral, dtype="aa"),
        iqtree_aa=rules.iqtree_aa.output.iqtree,
        iqtree_nt=rules.iqtree_nt.output.iqtree,
        iqtree_4fold=rules.fourfold_lengths.output.iqtree,
        distances=distances_for("4fold"),
        check=rules.check_outgroup_order.output,
        sco_stats=rules.sco_fastas.output.stats,
        codon_loci=rules.codon_alignments.output.loci,
        fourfold_stats=rules.codon_alignments.output.fourfold_stats,
    output:
        pdf=f"{TREE_DIR}/species_tree.pdf",
    log:
        f"{LOGS}/plot_species_tree/plot_species_tree.log",
    conda:
        "../envs/summary.yaml"
    params:
        labels=GENOME_LABEL,
        roles=GENOME_ROLES,
        focal=sorted(FOCAL),
        cactus=CACTUS_GENOMES,
        read_outgroups={
            og: f"{d['subgenome']} progenitor, {len(d['bams'])} BAM(s)"
            for og, d in READ_OUTGROUPS.items()
        },
        root_desc=(
            f"on {', '.join(TREE['root'])}" if TREE.get("root") else "at the midpoint"
        ),
        # rooting tips: their long branches are shortened in the phylogram
        # and left off the distance colour scale
        root_tips=TREE.get("root") or [],
    script:
        "../scripts/r/plot_species_tree.R"


rule plot_cactus_qc:
    input:
        guide_tree=rules.write_seqfile.output.tree,
        distances=distances_for("4fold"),
        stats=expand(rules.maf_outgroup_bases.output.stats, chrom=CHROMOSOMES),
        windows=expand(rules.maf_outgroup_bases.output.windows, chrom=CHROMOSOMES),
    output:
        pdf=f"{SUMMARY_DIR}/cactus_qc.pdf",
        tsv=f"{SUMMARY_DIR}/cactus_qc.tsv",
    log:
        f"{LOGS}/plot_cactus_qc/plot_cactus_qc.log",
    conda:
        "../envs/summary.yaml"
    resources:
        mem_mb=lambda w, attempt: attempt * 8000,
    params:
        labels=GENOME_LABEL,
        roles=GENOME_ROLES,
        focal_of=FOCAL_OF,
        subgenome=SUBGENOME,
        chrom_name=CHROM_NAME,
    script:
        "../scripts/r/plot_cactus_qc.R"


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


rule plot_callable_qc:
    """
    Callable-site QC: GQ against depth (to choose callable.min_depth), the
    depth-based missingness against the panel's own at panel SNPs, callable
    fractions per chromosome and along the genome.
    """
    input:
        calib=expand(rules.panel_gq_sites.output.calib, chrom=CHROMOSOMES),
        stats=expand(rules.callable_mask.output.stats, chrom=CHROMOSOMES),
        windows=expand(rules.callable_mask.output.windows, chrom=CHROMOSOMES),
        snp_check=expand(rules.callable_mask.output.snp_check, chrom=CHROMOSOMES),
        sites=expand(rules.build_sites.output.stats, chrom=CHROMOSOMES),
    output:
        pdf=f"{SUMMARY_DIR}/callable_qc.pdf",
        tsv=f"{SUMMARY_DIR}/callable_qc.tsv",
        calib=f"{SUMMARY_DIR}/callable_gq_by_depth.tsv",
    log:
        f"{LOGS}/plot_callable_qc/plot_callable_qc.log",
    conda:
        "../envs/summary.yaml"
    resources:
        mem_mb=lambda w, attempt: attempt * 8000,
    params:
        min_depth=CALL["min_depth"],
        min_gq=CALL["min_gq"],
        max_missing=CALL["max_missing"],
        min_mapq=CALL["min_mapq"],
        x_median=CALL.get("max_depth_x_median"),
        subgenome=SUBGENOME,
        chrom_name=CHROM_NAME,
    script:
        "../scripts/r/plot_callable_qc.R"


rule gq_calibration:
    """
    Page 1 of callable_qc.pdf on its own (GQ against depth), to choose
    callable.min_depth before the per-sample depth jobs run.
    """
    input:
        calib=expand(rules.panel_gq_sites.output.calib, chrom=CHROMOSOMES),
    output:
        pdf=f"{SUMMARY_DIR}/callable_gq_calibration.pdf",
        calib=f"{SUMMARY_DIR}/callable_gq_calibration.tsv",
    log:
        f"{LOGS}/plot_callable_qc/gq_calibration.log",
    conda:
        "../envs/summary.yaml"
    params:
        min_depth=CALL["min_depth"],
        min_gq=CALL["min_gq"],
        max_missing=CALL["max_missing"],
        min_mapq=CALL["min_mapq"],
        x_median=CALL.get("max_depth_x_median"),
        subgenome=SUBGENOME,
        chrom_name=CHROM_NAME,
    script:
        "../scripts/r/plot_callable_qc.R"
