# Guide tree for Cactus and the reference for checking outgroup order:
# BUSCOs complete and single-copy in every genome (compleasm), each aligned
# (MAFFT L-INS-i) and trimmed (trimAl -automated1), then one IQ-TREE run on
# all of them as a supermatrix. The T. repens subgenomes are separate tips,
# so their BUSCOs are single-copy despite the tetraploid genome. Branch
# lengths are amino-acid substitutions/site (shorter than neutral divergence;
# Cactus uses them only as a guide). All SCO alignments are done in one job
# (no checkpoint: there are ~1-2k small alignments).

TREE = config["tree"]
LINEAGE = f"{TREE['lineage']}_{TREE['odb']}"
# BUSCO lineage library: downloaded by the pipeline (tree.busco_library null;
# needs busco-data.ezlab.org) or a pre-downloaded local copy used offline.
BUSCO_LIB = TREE.get("busco_library")
if BUSCO_LIB:
    check_busco_library(BUSCO_LIB, TREE["lineage"], TREE["odb"])
    BUSCO_LINEAGE_DIR = f"{BUSCO_LIB}/{LINEAGE}"
else:

    rule compleasm_download:
        output:
            directory(f"{TREE_DIR}/busco_lineages/{LINEAGE}"),
        log:
            f"{LOGS}/compleasm_download/{LINEAGE}.log",
        conda:
            "../envs/tree.yaml"
        params:
            lib=lambda w, output: os.path.dirname(output[0]),
            lineage=TREE["lineage"],
            odb=TREE["odb"],
        shell:
            """
            compleasm download -L {params.lib} --odb {params.odb} {params.lineage} &>{log}
            """

    BUSCO_LINEAGE_DIR = rules.compleasm_download.output[0]


rule compleasm_run:
    """
    With a local library, every web request compleasm makes (it checks the
    remote file list on each run) is sent to a dead local proxy so it fails
    at once and compleasm uses the cached copy, instead of hanging on a
    firewall that silently drops packets.
    """
    input:
        fasta=genome_fasta,
        lib=BUSCO_LINEAGE_DIR,
    output:
        markers=f"{TREE_DIR}/compleasm/{{genome}}/{LINEAGE}/gene_marker.fasta",
        summary=f"{TREE_DIR}/compleasm/{{genome}}/summary.txt",
    log:
        f"{LOGS}/compleasm_run/{{genome}}.log",
    benchmark:
        f"{BENCH}/compleasm_run/{{genome}}.tsv"
    conda:
        "../envs/tree.yaml"
    threads: TREE["compleasm_threads"]
    resources:
        mem_mb=lambda w, attempt: attempt * TREE["compleasm_mem_mb"],
        runtime=lambda w, attempt: attempt * TREE["compleasm_runtime_min"],
    params:
        outdir=lambda w, output: os.path.dirname(output.summary),
        lib=lambda w, input: os.path.dirname(input.lib),
        lineage=TREE["lineage"],
        odb=TREE["odb"],
        offline=(
            "export https_proxy=http://127.0.0.1:9 HTTPS_PROXY=http://127.0.0.1:9 "
            "http_proxy=http://127.0.0.1:9 HTTP_PROXY=http://127.0.0.1:9 no_proxy= NO_PROXY=;"
            if BUSCO_LIB
            else ""
        ),
    shell:
        """
        {params.offline}
        compleasm run -a {input.fasta} -o {params.outdir} -t {threads} \
            -l {params.lineage} --odb {params.odb} -L {params.lib} &>{log}
        """


rule sco_fastas:
    input:
        markers=expand(rules.compleasm_run.output.markers, genome=TREE_GENOMES),
    output:
        fastas=directory(f"{TREE_DIR}/sco_fastas"),
        stats=f"{TREE_DIR}/sco_stats.tsv",
    log:
        f"{LOGS}/sco_fastas/sco_fastas.log",
    conda:
        "../envs/tree.yaml"
    params:
        script=f"{workflow.basedir}/scripts/python/sco_fastas.py",
        markers=lambda w, input: " ".join(
            f"--marker {g}={m}" for g, m in zip(TREE_GENOMES, input.markers)
        ),
    shell:
        """
        python3 {params.script} {params.markers} --outdir {output.fastas} \
            --stats {output.stats} &>{log}
        """


rule align_scos:
    """
    MAFFT L-INS-i then trimAl -automated1 on every SCO, in parallel within one
    job. Alignments trimmed to nothing are dropped.
    """
    input:
        rules.sco_fastas.output.fastas,
    output:
        directory(f"{TREE_DIR}/sco_alignments"),
    log:
        f"{LOGS}/align_scos/align_scos.log",
    benchmark:
        f"{BENCH}/align_scos/align_scos.tsv"
    conda:
        "../envs/tree.yaml"
    threads: TREE["align_threads"]
    resources:
        mem_mb=lambda w, attempt: attempt * TREE["mem_mb"],
        runtime=lambda w, attempt: attempt * TREE["runtime_min"],
    params:
        tmp=f"{TREE_DIR}/sco_mafft_tmp",
    shell:
        """
        (
            rm -rf {params.tmp} {output} && mkdir -p {params.tmp} {output}
            export TMPD={params.tmp} OUTD={output}
            find {input} -name '*.fa' -print0 | xargs -0 -P {threads} -I FILE bash -c '
              set -euo pipefail
              b=$(basename FILE .fa)
              linsi --quiet --thread 1 FILE > "$TMPD/$b.fa"
              trimal -in "$TMPD/$b.fa" -out "$OUTD/$b.fa" -automated1
              [ -s "$OUTD/$b.fa" ] || rm -f "$OUTD/$b.fa"'
            rm -rf {params.tmp}
            n=$(find {output} -name '*.fa' | wc -l)
            echo "Alignments kept: $n"
            [ "$n" -gt 0 ]
        ) &>{log}
        """


rule iqtree:
    """
    IQ-TREE -s <dir> concatenates every file in the directory (one model, no
    partitions), so it gets a scratch directory of symlinks to the *.fa
    alignments only; the alignment directory also holds Snakemake's hidden
    .snakemake_timestamp, which IQ-TREE cannot read.
    """
    input:
        rules.align_scos.output,
    output:
        tree=f"{TREE_DIR}/iqtree/scos.treefile",
        iqtree=f"{TREE_DIR}/iqtree/scos.iqtree",
    log:
        f"{LOGS}/iqtree/iqtree.log",
    benchmark:
        f"{BENCH}/iqtree/iqtree.tsv"
    conda:
        "../envs/tree.yaml"
    threads: TREE["iqtree_threads"]
    resources:
        mem_mb=lambda w, attempt: attempt * TREE["mem_mb"],
        runtime=lambda w, attempt: attempt * TREE["runtime_min"],
    params:
        prefix=lambda w, output: output.tree.removesuffix(".treefile"),
        alndir=lambda w, output: f"{os.path.dirname(output.tree)}/alignments",
        model=TREE["iqtree_model"],
        seed=TREE["seed"],
        boot=f"-B {TREE['ufboot']}" if TREE.get("ufboot") else "",
        extra=TREE.get("iqtree_extra", ""),
    shell:
        """
        (
            rm -rf {params.alndir} && mkdir -p {params.alndir}
            for f in {input}/*.fa; do ln -s "$(readlink -f "$f")" {params.alndir}/; done
            n=$(find {params.alndir} -name '*.fa' | wc -l)
            echo "Alignments given to IQ-TREE: $n"
            [ "$n" -gt 0 ]
            iqtree3 -s {params.alndir} --seqtype AA -m {params.model} -T {threads} \
                --seed {params.seed} {params.boot} {params.extra} \
                --prefix {params.prefix} --redo
            rm -rf {params.alndir}
        ) &>{log}
        """


rule root_tree:
    input:
        rules.iqtree.output.tree,
    output:
        tree=f"{TREE_DIR}/species_tree_rooted.nwk",
        distances=f"{TREE_DIR}/patristic_distances.tsv",
    log:
        f"{LOGS}/root_tree/root_tree.log",
    conda:
        "../envs/tree.yaml"
    params:
        script=f"{workflow.basedir}/scripts/python/root_tree.py",
        root=" ".join(TREE["root"] or []),
    shell:
        """
        python3 {params.script} --tree {input} --root {params.root} \
            --out {output.tree} --distances {output.distances} &>{log}
        """


# ── Gene-tree discordance: locus trees, concordance factors, wASTRAL ─────────
# On a ~1,350-gene supermatrix UFBoot is ~100 almost everywhere, so it says
# nothing about how many genes disagree with a branch (incomplete lineage
# sorting, introgression, gene-tree error). These rules measure that.


rule locus_trees:
    """
    One IQ-TREE tree per SCO alignment (ModelFinder per locus by default, aBayes
    support), run in parallel within the job. Writes the trees in alignment
    order, their names, and a copy with only the aBayes value as node label
    (IQ-TREE writes "aLRT/aBayes" labels with the aLRT field empty, which
    wASTRAL cannot read).
    """
    input:
        rules.align_scos.output,
    output:
        trees=f"{TREE_DIR}/locus_trees/loci.treefile",
        abayes=f"{TREE_DIR}/locus_trees/loci_abayes.treefile",
        names=f"{TREE_DIR}/locus_trees/loci_names.txt",
    log:
        f"{LOGS}/locus_trees/locus_trees.log",
    benchmark:
        f"{BENCH}/locus_trees/locus_trees.tsv"
    conda:
        "../envs/tree.yaml"
    threads: TREE["locus_threads"]
    resources:
        mem_mb=lambda w, attempt: attempt * TREE["mem_mb"],
        runtime=lambda w, attempt: attempt * TREE["runtime_min"],
    params:
        work=lambda w, output: f"{os.path.dirname(output.trees)}/work",
        model=TREE["locus_model"],
        seed=TREE["seed"],
    shell:
        """
        (
            rm -rf {params.work} && mkdir -p {params.work}/aln {params.work}/runs
            for f in {input}/*.fa; do ln -s "$(readlink -f "$f")" {params.work}/aln/; done
            export RUNS={params.work}/runs MODEL="{params.model}" SEED={params.seed}
            find {params.work}/aln -name '*.fa' -print0 | xargs -0 -P {threads} -I FILE bash -c '
                set -euo pipefail
                b=$(basename FILE .fa)
                iqtree3 -s FILE --seqtype AA -m "$MODEL" --abayes -T 1 \
                    --seed "$SEED" --prefix "$RUNS/$b" --quiet --redo'
            : >{output.trees}
            : >{output.names}
            for f in {params.work}/aln/*.fa; do
                b=$(basename "$f" .fa)
                cat "{params.work}/runs/$b.treefile" >>{output.trees}
                echo "$b" >>{output.names}
            done
            sed -E 's#\\)/([0-9.eE+-]+)#)\\1#g' {output.trees} >{output.abayes}
            n=$(wc -l <{output.trees})
            echo "Locus trees: $n"
            [ "$n" -eq "$(find {params.work}/aln -name '*.fa' | wc -l)" ]
            rm -rf {params.work}
        ) &>{log}
        """


rule concordance_factors:
    """
    Gene (gCF, from the locus trees) and site (likelihood-based sCF, from the
    concatenated alignment with the species-tree topology and model; branch
    lengths and model parameters are re-estimated, because IQ-TREE cannot fix
    branch lengths under FreeRate (+R) models) concordance factors for every
    branch of the IQ-TREE species tree.
    """
    input:
        tree=rules.iqtree.output.tree,
        report=rules.iqtree.output.iqtree,
        loci=rules.locus_trees.output.trees,
        aln=rules.align_scos.output,
    output:
        gcf_stat=f"{TREE_DIR}/concordance/gcf.cf.stat",
        gcf_branch=f"{TREE_DIR}/concordance/gcf.cf.branch",
        scf_stat=f"{TREE_DIR}/concordance/scf.cf.stat",
        scf_branch=f"{TREE_DIR}/concordance/scf.cf.branch",
    log:
        f"{LOGS}/concordance_factors/concordance_factors.log",
    benchmark:
        f"{BENCH}/concordance_factors/concordance_factors.tsv"
    conda:
        "../envs/tree.yaml"
    threads: TREE["iqtree_threads"]
    resources:
        mem_mb=lambda w, attempt: attempt * TREE["mem_mb"],
        runtime=lambda w, attempt: attempt * TREE["runtime_min"],
    params:
        gcf=lambda w, output: output.gcf_stat.removesuffix(".cf.stat"),
        scf=lambda w, output: output.scf_stat.removesuffix(".cf.stat"),
        aln=lambda w, output: f"{os.path.dirname(output.gcf_stat)}/alignments",
        quartets=TREE["scfl_quartets"],
        seed=TREE["seed"],
    shell:
        """
        (
            rm -rf {params.aln} && mkdir -p {params.aln}
            for f in {input.aln}/*.fa; do ln -s "$(readlink -f "$f")" {params.aln}/; done
            M=$(grep -m1 -E '^(Best-fit model according to [A-Za-z]+|Model of substitution):' \
                {input.report} | sed 's/^[^:]*: *//')
            echo "Species-tree model: $M"
            [ -n "$M" ]
            iqtree3 -t {input.tree} --gcf {input.loci} --prefix {params.gcf} --redo
            iqtree3 -te {input.tree} -s {params.aln} --seqtype AA -m "$M" \
                --scfl {params.quartets} -T {threads} --seed {params.seed} \
                --prefix {params.scf} --redo
            rm -rf {params.aln}
        ) &>{log}
        """


rule astral:
    """
    wASTRAL (hybrid weighting by aBayes support and branch length): its own
    species-tree search, and the rooted concatenated topology scored with the
    locus trees (quartet frequencies, local PP, coalescent-unit lengths).
    """
    input:
        loci=rules.locus_trees.output.abayes,
        tree=rules.root_tree.output.tree,
    output:
        search=f"{TREE_DIR}/astral/wastral_species_tree.tre",
        scored=f"{TREE_DIR}/astral/wastral_scored_concat_tree.tre",
    log:
        f"{LOGS}/astral/astral.log",
    benchmark:
        f"{BENCH}/astral/astral.tsv"
    conda:
        "../envs/tree.yaml"
    threads: TREE["astral_threads"]
    resources:
        mem_mb=lambda w, attempt: attempt * TREE["mem_mb"],
        runtime=lambda w, attempt: attempt * TREE["runtime_min"],
    params:
        seed=TREE["seed"],
    shell:
        """
        (
            wastral -B -u 2 -t {threads} --seed {params.seed} \
                -i {input.loci} -o {output.search}
            wastral -B -C -c {input.tree} -u 2 -t {threads} --seed {params.seed} \
                -i {input.loci} -o {output.scored}
        ) &>{log}
        """


rule branch_support:
    """
    UFBoot, gCF, sCF and wASTRAL support joined onto the rooted species tree
    by bipartition; per-branch table; wASTRAL tree rooted the same way.
    """
    input:
        tree=rules.root_tree.output.tree,
        ufboot=rules.iqtree.output.tree,
        gcf_stat=rules.concordance_factors.output.gcf_stat,
        gcf_branch=rules.concordance_factors.output.gcf_branch,
        scf_stat=rules.concordance_factors.output.scf_stat,
        scf_branch=rules.concordance_factors.output.scf_branch,
        scored=rules.astral.output.scored,
        search=rules.astral.output.search,
    output:
        tree=f"{TREE_DIR}/species_tree_rooted_support.nwk",
        table=f"{TREE_DIR}/branch_support.tsv",
        astral=f"{TREE_DIR}/astral/wastral_species_tree_rooted.nwk",
    log:
        f"{LOGS}/branch_support/branch_support.log",
    conda:
        "../envs/tree.yaml"
    params:
        script=f"{workflow.basedir}/scripts/python/branch_support.py",
    shell:
        """
        python3 {params.script} --tree {input.tree} --ufboot {input.ufboot} \
            --gcf-branch {input.gcf_branch} --gcf-stat {input.gcf_stat} \
            --scf-branch {input.scf_branch} --scf-stat {input.scf_stat} \
            --astral-scored {input.scored} --astral-search {input.search} \
            --out-tree {output.tree} --table {output.table} \
            --astral-tree {output.astral} &>{log}
        """


rule check_outgroup_order:
    input:
        rules.root_tree.output.tree,
    output:
        f"{TREE_DIR}/outgroup_order_check.tsv",
    log:
        f"{LOGS}/check_outgroup_order/check.log",
    conda:
        "../envs/tree.yaml"
    params:
        script=f"{workflow.basedir}/scripts/python/check_outgroup_order.py",
        sets=" ".join(
            f"--set {o}:{sg}:{FOCAL_OF[sg]}:{','.join(ogs)}"
            for o, d in OUTGROUP_SETS.items()
            for sg, ogs in d.items()
        ),
        read_ogs=" ".join(READ_OUTGROUPS),
        mode=config["outgroup_order_check"],
    shell:
        """
        python3 {params.script} --tree {input} {params.sets} \
            --read-outgroups {params.read_ogs} --mode {params.mode} \
            --out {output} &>{log}
        """
