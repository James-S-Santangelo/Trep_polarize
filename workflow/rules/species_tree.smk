# Species tree, Cactus guide tree and the reference for checking outgroup
# order, from BUSCOs complete and single-copy in every genome (compleasm). The
# T. repens subgenomes are separate tips, so their BUSCOs are single-copy
# despite the tetraploid genome. All per-locus work runs inside single jobs
# (no checkpoint: there are ~1-2k small loci).
#
# Two data types from the same loci and the same alignment columns:
#   aa  protein alignments (MAFFT L-INS-i, trimAl -automated1); the
#       concatenated protein tree is the reference topology
#   nt  the same alignments back-translated to codons (trimAl -backtrans,
#       CDS extracted with Degenotate); codon-position partitioned
#       supermatrix, codon locus trees
# For each data type: concatenated tree (UFBoot), locus trees, gCF and sCF
# and wASTRAL, all reported on the reference topology. The Cactus guide tree
# is the reference topology with branch lengths re-estimated on 4-fold
# degenerate sites (Degenotate), close to neutral divergence, which is the
# scale of Cactus's divergence-dependent alignment parameters.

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
        gff=f"{TREE_DIR}/compleasm/{{genome}}/{LINEAGE}/detected_genes.gff",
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
    job. The untrimmed alignments are kept for back-translation to codons.
    Alignments trimmed to nothing are dropped.
    """
    input:
        rules.sco_fastas.output.fastas,
    output:
        trimmed=directory(f"{TREE_DIR}/aa/alignments"),
        untrimmed=directory(f"{TREE_DIR}/aa/alignments_untrimmed"),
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
    shell:
        """
        (
            rm -rf {output.trimmed} {output.untrimmed}
            mkdir -p {output.trimmed} {output.untrimmed}
            export UNTR={output.untrimmed} OUTD={output.trimmed}
            find {input} -name '*.fa' -print0 | xargs -0 -P {threads} -I FILE bash -c '
              set -euo pipefail
              b=$(basename FILE .fa)
              linsi --quiet --thread 1 FILE > "$UNTR/$b.fa"
              trimal -in "$UNTR/$b.fa" -out "$OUTD/$b.fa" -automated1
              [ -s "$OUTD/$b.fa" ] || rm -f "$OUTD/$b.fa"'
            n=$(find {output.trimmed} -name '*.fa' | wc -l)
            echo "Alignments kept: $n"
            [ "$n" -gt 0 ]
        ) &>{log}
        """


rule busco_cds:
    """
    Degenotate, per genome: the CDS of every single-copy BUSCO compleasm
    called (from its detected_genes.gff), then the degeneracy (0/2/3/4-fold)
    of every CDS position. compleasm_gff_for_degenotate.py first adds the gene
    features and CDS phases Degenotate needs, and restores the last codon
    where miniprot's CDS lines stop one codon short of its translated protein
    (alignments not ending at a stop codon). FASTA headers are cut at the
    first space (-d " ").
    """
    input:
        gff=rules.compleasm_run.output.gff,
        markers=rules.compleasm_run.output.markers,
        fasta=genome_fasta,
    output:
        cds=f"{TREE_DIR}/cds/{{genome}}/cds.fa",
        degeneracy=f"{TREE_DIR}/cds/{{genome}}/degeneracy-all-sites.bed",
    log:
        f"{LOGS}/busco_cds/{{genome}}.log",
    conda:
        "../envs/tree.yaml"
    resources:
        mem_mb=lambda w, attempt: attempt * TREE["mem_mb"],
        runtime=lambda w, attempt: attempt * TREE["runtime_min"],
    params:
        script=f"{workflow.basedir}/scripts/python/compleasm_gff_for_degenotate.py",
        work=lambda w, output: f"{os.path.dirname(output.cds)}/work",
    shell:
        """
        (
            rm -rf {params.work} && mkdir -p {params.work}
            python3 {params.script} --gff {input.gff} --markers {input.markers} \
                --out {params.work}/genes.gff
            degenotate.py -a {params.work}/genes.gff -g {input.fasta} -d " " \
                -o {params.work}/extract -c {output.cds} --overwrite
            degenotate.py -s {output.cds} -o {params.work}/degeneracy --overwrite
            mv {params.work}/degeneracy/degeneracy-all-sites.bed {output.degeneracy}
            n=$(grep -c '>' {output.cds} || true)
            echo "CDS: $n"
            [ "$n" -gt 0 ]
            rm -rf {params.work}
        ) &>{log}
        """


rule codon_alignments:
    """
    Codon alignments of the protein alignments' loci. A genome's copy passes
    when its CDS (terminal stop removed) is a whole number of codons with no
    internal stop and translates to exactly its aligned protein (in-frame
    stops and miniprot frameshifts fail). A failing genome is masked in that
    locus (left out of its codon alignment and gene tree, missing data in the
    supermatrices); a locus with more than tree.codon_max_masked failing
    genomes is dropped. trimAl back-translates the untrimmed protein alignment
    with the CDS (masked genomes as N codons) and trims it with -automated1,
    which keeps the same columns as the protein trimming. Then: the trimmed
    codon alignments concatenated, with codon-position charsets; and the
    4-fold supermatrix: third positions of kept codon columns where every
    unmasked genome has a base Degenotate calls 4-fold degenerate.
    """
    input:
        untrimmed=rules.align_scos.output.untrimmed,
        trimmed=rules.align_scos.output.trimmed,
        cds=expand(rules.busco_cds.output.cds, genome=TREE_GENOMES),
        degeneracy=expand(rules.busco_cds.output.degeneracy, genome=TREE_GENOMES),
    output:
        alignments=directory(f"{TREE_DIR}/nt/alignments"),
        concat=f"{TREE_DIR}/nt/codons.fa",
        partitions=f"{TREE_DIR}/nt/codon_positions.nex",
        loci=f"{TREE_DIR}/nt/codon_loci.tsv",
        fourfold=f"{TREE_DIR}/fourfold/fourfold_sites.fa",
        fourfold_stats=f"{TREE_DIR}/fourfold/fourfold_sites_per_locus.tsv",
    log:
        f"{LOGS}/codon_alignments/codon_alignments.log",
    benchmark:
        f"{BENCH}/codon_alignments/codon_alignments.tsv"
    conda:
        "../envs/tree.yaml"
    threads: TREE["align_threads"]
    resources:
        mem_mb=lambda w, attempt: attempt * TREE["mem_mb"],
        runtime=lambda w, attempt: attempt * TREE["runtime_min"],
    params:
        loci_script=f"{workflow.basedir}/scripts/python/codon_loci.py",
        sites_script=f"{workflow.basedir}/scripts/python/codon_sites.py",
        work=lambda w, output: f"{os.path.dirname(output.concat)}/codon_work",
        cds=lambda w, input: " ".join(
            f"--cds {g}={p}" for g, p in zip(TREE_GENOMES, input.cds)
        ),
        degeneracy=lambda w, input: " ".join(
            f"--degeneracy {g}={p}" for g, p in zip(TREE_GENOMES, input.degeneracy)
        ),
        max_masked=TREE.get("codon_max_masked", 2),
    shell:
        """
        (
            rm -rf {params.work} {output.alignments}
            mkdir -p {params.work}/cds {params.work}/full {params.work}/cols {output.alignments}
            python3 {params.loci_script} --aln-dir {input.untrimmed} \
                --keep-dir {input.trimmed} {params.cds} --max-masked {params.max_masked} \
                --outdir {params.work}/cds --table {output.loci}
            export UNTR={input.untrimmed} OUTD={output.alignments} WORK={params.work}
            find {params.work}/cds -name '*.fa' -print0 | xargs -0 -P {threads} -I FILE bash -c '
              set -euo pipefail
              b=$(basename FILE .fa)
              trimal -in "$UNTR/$b.fa" -backtrans FILE -automated1 -out "$OUTD/$b.fa"
              trimal -in "$UNTR/$b.fa" -backtrans FILE -out "$WORK/full/$b.fa"
              trimal -in "$UNTR/$b.fa" -automated1 -colnumbering -out /dev/null \
                | grep "^#ColumnsMap" | cut -f2 > "$WORK/cols/$b.txt"'
            python3 {params.sites_script} --codon-dir {output.alignments} \
                --loci-table {output.loci} \
                --full-dir {params.work}/full --cols-dir {params.work}/cols \
                {params.degeneracy} --concat {output.concat} \
                --partitions {output.partitions} --fourfold {output.fourfold} \
                --fourfold-stats {output.fourfold_stats}
            rm -rf {params.work}
        ) &>{log}
        """


rule iqtree_aa:
    """
    Concatenated protein tree (the reference topology). IQ-TREE -s <dir>
    concatenates every file in the directory (one model, no partitions), so it
    gets a scratch directory of symlinks to the *.fa alignments only; the
    alignment directory also holds Snakemake's hidden .snakemake_timestamp,
    which IQ-TREE cannot read.
    """
    input:
        rules.align_scos.output.trimmed,
    output:
        tree=f"{TREE_DIR}/aa/iqtree/concat.treefile",
        iqtree=f"{TREE_DIR}/aa/iqtree/concat.iqtree",
    log:
        f"{LOGS}/iqtree/aa.log",
    benchmark:
        f"{BENCH}/iqtree/aa.tsv"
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


rule iqtree_nt:
    """
    Concatenated codon tree, partitioned by codon position with ModelFinder
    per partition (-m MFP; edge-proportional branch lengths). The best-fit
    scheme is reused for the site concordance factors.
    """
    input:
        concat=rules.codon_alignments.output.concat,
        partitions=rules.codon_alignments.output.partitions,
    output:
        tree=f"{TREE_DIR}/nt/iqtree/concat.treefile",
        iqtree=f"{TREE_DIR}/nt/iqtree/concat.iqtree",
        scheme=f"{TREE_DIR}/nt/iqtree/concat.best_scheme.nex",
    log:
        f"{LOGS}/iqtree/nt.log",
    benchmark:
        f"{BENCH}/iqtree/nt.tsv"
    conda:
        "../envs/tree.yaml"
    threads: TREE["iqtree_threads"]
    resources:
        mem_mb=lambda w, attempt: attempt * TREE["mem_mb"],
        runtime=lambda w, attempt: attempt * TREE["runtime_min"],
    params:
        prefix=lambda w, output: output.tree.removesuffix(".treefile"),
        seed=TREE["seed"],
        boot=f"-B {TREE['ufboot']}" if TREE.get("ufboot") else "",
        extra=TREE.get("iqtree_extra", ""),
    shell:
        """
        iqtree3 -s {input.concat} -p {input.partitions} --seqtype DNA -m MFP \
            -T {threads} --seed {params.seed} {params.boot} {params.extra} \
            --prefix {params.prefix} --redo &>{log}
        """


rule fourfold_lengths:
    """
    Branch lengths on 4-fold degenerate sites for the reference (protein)
    topology, which is fixed (-te); ModelFinder picks the model.
    """
    input:
        tree=rules.iqtree_aa.output.tree,
        aln=rules.codon_alignments.output.fourfold,
    output:
        tree=f"{TREE_DIR}/fourfold/fourfold.treefile",
        iqtree=f"{TREE_DIR}/fourfold/fourfold.iqtree",
    log:
        f"{LOGS}/fourfold_lengths/fourfold_lengths.log",
    conda:
        "../envs/tree.yaml"
    threads: TREE["iqtree_threads"]
    resources:
        mem_mb=lambda w, attempt: attempt * TREE["mem_mb"],
        runtime=lambda w, attempt: attempt * TREE["runtime_min"],
    params:
        prefix=lambda w, output: output.tree.removesuffix(".treefile"),
        seed=TREE["seed"],
    shell:
        """
        iqtree3 -te {input.tree} -s {input.aln} --seqtype DNA -m MFP -T {threads} \
            --seed {params.seed} --prefix {params.prefix} --redo &>{log}
        """


rule root_tree:
    """
    The reference topology rooted (tree.root, or the midpoint), with protein
    branch lengths (aa) or 4-fold-site lengths (4fold; the Cactus guide tree).
    """
    input:
        lambda w: {
            "aa": rules.iqtree_aa.output.tree,
            "4fold": rules.fourfold_lengths.output.tree,
        }[w.lengths],
    output:
        tree=f"{TREE_DIR}/species_tree_rooted.{{lengths}}.nwk",
        distances=f"{TREE_DIR}/patristic_distances.{{lengths}}.tsv",
    log:
        f"{LOGS}/root_tree/{{lengths}}.log",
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
# sorting, introgression, gene-tree error). These rules measure that, for
# each data type, always on the branches of the reference topology.


rule locus_trees:
    """
    One IQ-TREE tree per alignment (ModelFinder per locus by default, aBayes
    support), run in parallel within the job. Writes the trees in alignment
    order, their names, and a copy with only the aBayes value as node label
    (IQ-TREE writes "aLRT/aBayes" labels with the aLRT field empty, which
    wASTRAL cannot read).
    """
    input:
        lambda w: {
            "aa": rules.align_scos.output.trimmed,
            "nt": rules.codon_alignments.output.alignments,
        }[w.dtype],
    output:
        trees=f"{TREE_DIR}/{{dtype}}/locus_trees/loci.treefile",
        abayes=f"{TREE_DIR}/{{dtype}}/locus_trees/loci_abayes.treefile",
        names=f"{TREE_DIR}/{{dtype}}/locus_trees/loci_names.txt",
    log:
        f"{LOGS}/locus_trees/{{dtype}}.log",
    benchmark:
        f"{BENCH}/locus_trees/{{dtype}}.tsv"
    conda:
        "../envs/tree.yaml"
    threads: TREE["locus_threads"]
    resources:
        mem_mb=lambda w, attempt: attempt * TREE["mem_mb"],
        runtime=lambda w, attempt: attempt * TREE["runtime_min"],
    params:
        work=lambda w, output: f"{os.path.dirname(output.trees)}/work",
        seqtype=lambda w: {"aa": "AA", "nt": "DNA"}[w.dtype],
        model=TREE["locus_model"],
        seed=TREE["seed"],
    shell:
        """
        (
            rm -rf {params.work} && mkdir -p {params.work}/aln {params.work}/runs
            for f in {input}/*.fa; do ln -s "$(readlink -f "$f")" {params.work}/aln/; done
            export RUNS={params.work}/runs MODEL="{params.model}" SEED={params.seed}
            export SEQTYPE={params.seqtype}
            find {params.work}/aln -name '*.fa' -print0 | xargs -0 -P {threads} -I FILE bash -c '
                set -euo pipefail
                b=$(basename FILE .fa)
                iqtree3 -s FILE --seqtype "$SEQTYPE" -m "$MODEL" --abayes -T 1 \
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
    Gene (gCF, from the locus trees) and site (likelihood-based sCF) concordance
    factors for every branch of the reference topology. sCF uses the data
    type's own species-tree model: the protein model (aa), or the codon-
    position partition scheme (nt). Branch lengths and model parameters are
    re-estimated (IQ-TREE cannot fix branch lengths under FreeRate models).
    """
    input:
        tree=rules.iqtree_aa.output.tree,
        loci=rules.locus_trees.output.trees,
        scf_aln=lambda w: {
            "aa": rules.align_scos.output.trimmed,
            "nt": rules.codon_alignments.output.concat,
        }[w.dtype],
        scf_model=lambda w: {
            "aa": rules.iqtree_aa.output.iqtree,
            "nt": rules.iqtree_nt.output.scheme,
        }[w.dtype],
    output:
        gcf_stat=f"{TREE_DIR}/{{dtype}}/concordance/gcf.cf.stat",
        gcf_branch=f"{TREE_DIR}/{{dtype}}/concordance/gcf.cf.branch",
        scf_stat=f"{TREE_DIR}/{{dtype}}/concordance/scf.cf.stat",
        scf_branch=f"{TREE_DIR}/{{dtype}}/concordance/scf.cf.branch",
    log:
        f"{LOGS}/concordance_factors/{{dtype}}.log",
    benchmark:
        f"{BENCH}/concordance_factors/{{dtype}}.tsv"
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
            iqtree3 -t {input.tree} --gcf {input.loci} --prefix {params.gcf} --redo
            if [ "{wildcards.dtype}" = aa ]; then
                rm -rf {params.aln} && mkdir -p {params.aln}
                for f in {input.scf_aln}/*.fa; do
                    ln -s "$(readlink -f "$f")" {params.aln}/
                done
                M=$(grep -m1 -E '^(Best-fit model according to [A-Za-z]+|Model of substitution):' \
                    {input.scf_model} | sed 's/^[^:]*: *//')
                echo "Species-tree model: $M"
                [ -n "$M" ]
                iqtree3 -te {input.tree} -s {params.aln} --seqtype AA -m "$M" \
                    --scfl {params.quartets} -T {threads} --seed {params.seed} \
                    --prefix {params.scf} --redo
                rm -rf {params.aln}
            else
                iqtree3 -te {input.tree} -s {input.scf_aln} -p {input.scf_model} \
                    --seqtype DNA --scfl {params.quartets} -T {threads} \
                    --seed {params.seed} --prefix {params.scf} --redo
            fi
        ) &>{log}
        """


rule astral:
    """
    wASTRAL (hybrid weighting by aBayes support and branch length): its own
    species-tree search, and the rooted reference topology scored with the
    locus trees (quartet frequencies, local PP, coalescent-unit lengths).
    """
    input:
        loci=rules.locus_trees.output.abayes,
        tree=tree_for("aa"),
    output:
        search=f"{TREE_DIR}/{{dtype}}/astral/wastral_species_tree.tre",
        scored=f"{TREE_DIR}/{{dtype}}/astral/wastral_scored_reference_tree.tre",
    log:
        f"{LOGS}/astral/{{dtype}}.log",
    benchmark:
        f"{BENCH}/astral/{{dtype}}.tsv"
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
    One data type's UFBoot (its own concatenated tree), gCF, sCF and wASTRAL
    support joined onto the rooted reference topology by bipartition (protein
    branch lengths for aa, 4-fold lengths for nt); per-branch table; wASTRAL
    tree rooted the same way. Stops if the data type's concatenated tree
    disagrees with the reference among the Cactus genomes, whose guide tree
    the reference topology provides.
    """
    input:
        tree=lambda w: tree_for({"aa": "aa", "nt": "4fold"}[w.dtype]),
        ufboot=lambda w: {
            "aa": rules.iqtree_aa.output.tree,
            "nt": rules.iqtree_nt.output.tree,
        }[w.dtype],
        gcf_stat=rules.concordance_factors.output.gcf_stat,
        gcf_branch=rules.concordance_factors.output.gcf_branch,
        scf_stat=rules.concordance_factors.output.scf_stat,
        scf_branch=rules.concordance_factors.output.scf_branch,
        scored=rules.astral.output.scored,
        search=rules.astral.output.search,
    output:
        tree=f"{TREE_DIR}/{{dtype}}/species_tree_rooted_support.nwk",
        table=f"{TREE_DIR}/{{dtype}}/branch_support.tsv",
        astral=f"{TREE_DIR}/{{dtype}}/astral/wastral_species_tree_rooted.nwk",
    log:
        f"{LOGS}/branch_support/{{dtype}}.log",
    conda:
        "../envs/tree.yaml"
    params:
        script=f"{workflow.basedir}/scripts/python/branch_support.py",
        cactus=",".join(CACTUS_GENOMES),
    shell:
        """
        python3 {params.script} --tree {input.tree} --ufboot {input.ufboot} \
            --gcf-branch {input.gcf_branch} --gcf-stat {input.gcf_stat} \
            --scf-branch {input.scf_branch} --scf-stat {input.scf_stat} \
            --astral-scored {input.scored} --astral-search {input.search} \
            --must-agree {params.cactus} \
            --out-tree {output.tree} --table {output.table} \
            --astral-tree {output.astral} &>{log}
        """


rule check_outgroup_order:
    input:
        tree_for("4fold"),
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
