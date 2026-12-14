# One progressive Cactus alignment of both T. repens subgenomes and the
# assemblies used by any outgroup set (plus cactus_extra), then one MAF per T. repens
# chromosome with that chromosome's subgenome as reference. Outgroup sets are
# chosen later, so adding a set never reruns Cactus.
#
# Cactus runs from the official image: bioconda's cactus 3.3.0 lacks the
# taffy binaries that cactus-hal2maf calls. Inside the image, binaries run
# locally (--binariesMode local). The Toil job store is kept on failure, and
# a rerun with the same seqFile restarts it (--restart); a changed seqFile
# starts over (as does a changed Cactus config). cactus.sensitive (default
# true) switches off Cactus's divergence classes, so every subproblem uses
# its most sensitive LASTZ settings: the guide-tree lengths (4-fold sites,
# BUSCO genes) may still underestimate neutral divergence between genomes.
# cactus.image may name a local .sif of the same image (pulled
# elsewhere when the server cannot reach quay.io); Snakemake uses a local path
# as is, without pulling.

CACTUS = config["cactus"]
H2M = config["hal2maf"]
CACTUS_IMAGE = (
    CACTUS.get("image") or "docker://quay.io/comparative-genomics-toolkit/cactus:v3.3.0"
)
if not CACTUS_IMAGE.startswith("docker://") and not os.path.exists(CACTUS_IMAGE):
    raise ValueError(f"cactus.image: file not found: {CACTUS_IMAGE}")


rule write_seqfile:
    """
    Cactus seqFile: the species tree pruned to the Cactus genomes (branch
    lengths summed over removed nodes; still rooted and bifurcating).
    """
    input:
        tree=tree_for("4fold"),
        fastas=[genome_fasta_path(g) for g in CACTUS_GENOMES],
    output:
        seqfile=f"{CACTUS_DIR}/seqfile.txt",
        tree=f"{CACTUS_DIR}/guide_tree_pruned.nwk",
    log:
        f"{LOGS}/write_seqfile/write_seqfile.log",
    conda:
        "../envs/tree.yaml"
    params:
        script=f"{workflow.basedir}/scripts/python/write_seqfile.py",
        genomes=lambda w, input: " ".join(
            f"--genome {g}={f}" for g, f in zip(CACTUS_GENOMES, input.fastas)
        ),
    shell:
        """
        python3 {params.script} --tree {input.tree} {params.genomes} \
            --out {output.seqfile} --pruned-tree {output.tree} &>{log}
        """


rule cactus:
    input:
        seqfile=rules.write_seqfile.output.seqfile,
        fastas=rules.write_seqfile.input.fastas,
    output:
        hal=f"{CACTUS_DIR}/alignment.hal",
    log:
        f"{LOGS}/cactus/cactus.log",
    benchmark:
        f"{BENCH}/cactus/cactus.tsv"
    container:
        CACTUS_IMAGE
    threads: CACTUS["threads"]
    resources:
        mem_mb=CACTUS["mem_mb"],
        runtime=CACTUS["runtime_min"],
    params:
        js=f"{CACTUS_DIR}/jobstore",
        work=CACTUS["work_dir"],
        config=f"{CACTUS_DIR}/cactus_config.xml",
        config_script=f"{workflow.basedir}/scripts/python/cactus_config.py",
        sensitive="--sensitive" if CACTUS.get("sensitive", True) else "",
        extra=CACTUS.get("extra", ""),
    shell:
        """
        (
            python3 {params.config_script} --out {params.config} {params.sensitive}
            JS={params.js}
            TAG="$JS.seqfile.md5"
            NEW=$(cat {input.seqfile} {params.config} | md5sum | cut -d' ' -f1)
            RESTART=""
            if [ -d "$JS" ] && [ -f "$TAG" ] && [ "$(cat "$TAG")" = "$NEW" ]; then
                RESTART="--restart"
                echo "Restarting job store $JS"
            else
                rm -rf "$JS"
                echo "$NEW" >"$TAG"
            fi
            mkdir -p {params.work}
            cactus "$JS" {input.seqfile} {output.hal} \
                --configFile {params.config} --binariesMode local \
                --maxCores {threads} --maxMemory {resources.mem_mb}M \
                --workDir {params.work} $RESTART {params.extra}
            rm -rf "$JS" "$TAG"
            halStats {output.hal}
        ) &>{log}
        """


rule hal2maf:
    input:
        hal=rules.cactus.output.hal,
    output:
        maf=f"{CACTUS_DIR}/maf/{{chrom}}.maf.gz",
    log:
        f"{LOGS}/hal2maf/{{chrom}}.log",
    benchmark:
        f"{BENCH}/hal2maf/{{chrom}}.tsv"
    container:
        CACTUS_IMAGE
    threads: H2M["threads"]
    resources:
        mem_mb=lambda w, attempt: attempt * H2M["mem_mb"],
        runtime=lambda w, attempt: attempt * H2M["runtime_min"],
    params:
        js=f"{CACTUS_DIR}/hal2maf_jobstores/{{chrom}}",
        ref=lambda w: FOCAL_OF[SUBGENOME[w.chrom]],
        out_type=H2M["out_type"],
        chunk=H2M["chunk_size"],
        work=CACTUS["work_dir"],
        extra=H2M.get("extra", ""),
    shell:
        """
        (
            rm -rf {params.js} && mkdir -p $(dirname {params.js}) {params.work}
            cactus-hal2maf {params.js} {input.hal} {output.maf} \
                --refGenome {params.ref} --refSequence {wildcards.chrom} \
                --noAncestors --outType {params.out_type} \
                --chunkSize {params.chunk} --batchCores {threads} \
                --maxCores {threads} --binariesMode local \
                --workDir {params.work} {params.extra}
            rm -rf {params.js}
            [ "$(zcat {output.maf} | grep -c '^a' || true)" -gt 0 ]
        ) &>{log}
        """
