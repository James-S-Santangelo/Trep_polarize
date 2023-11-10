rule generate_cactus_seq_file:
    input:
        tree = rules.run_iqtree.output,
        phyml_fasta = rules.split_tree_input_by_subgenome.output
    output:
        f"{CACTUS_DIR}/{{sg}}_removed/seq_file_{{sg}}Removed.txt"
    run:
        tree = open(input["tree"][0], "r").readlines()[0].strip()
        refs = []
        with open(input["phyml_fasta"][0], "r") as fin:
            lines = fin.readlines()
            for l in lines:
                if l.startswith(">"):
                    sl = l[1:].strip()
                    refs.append(sl)
        with open(output[0], "w") as fout:
            fout.write(f"{tree}\n")
            for ref in refs:
                fout.write(f"{ref}\t{config['genomes'][ref]}\n")

rule run_cactus:
    input:
        rules.generate_cactus_seq_file.output 
    output:
        f"{CACTUS_DIR}/{{sg}}_removed/cactus_{{sg}}Removed.hal"
    log: f"{LOG_DIR}/cactus/cactus_{{sg}}Removed.log"
    singularity: "docker://quay.io/comparative-genomics-toolkit/cactus:v2.6.11" 
    threads: 24
    params:
        job_store = f"{CACTUS_DIR}/{{sg}}_removed/js"
    shell:
        """
        cactus \
            --lastzCores {threads} \
            --consCores {threads} \
            --logFile {log} \
            {params.job_store} {input} {output}
        """

rule cactus_hal2maf:
    input:
        rules.run_cactus.output
    output:
        f"{CACTUS_DIR}/{{sg}}_removed/cactus_{{sg}}Removed.maf"
    log: f"{LOG_DIR}/cactus/cactus_hal2maf_{{sg}}Removed.log"
    singularity: "docker://quay.io/comparative-genomics-toolkit/cactus:v2.6.11" 
    threads: 16
    params:
        job_store = f"{CACTUS_DIR}/{{sg}}_removed/js",
        refGenome = lambda w: "TrepO" if w.sg == "TrepP" else "TrepP"
    shell:
        """
        cactus-hal2maf \
            --batchParallelHal2maf {threads} \
            --batchParallelTaf {threads} \
            --logFile {log} \
            --refGenome {params.refGenome} \
            --noAncestors \
            --dupeMode single \
            --filterGapCausingDupes \
            --chunkSize 1000000 \
            {params.job_store} {input} {output}
        """

rule get_nucl_from_cactus_alignments:
    input:
        maf = rules.cactus_hal2maf.output
    output:
        nucl_df = temp(f"{CACTUS_DIR}/{{sg}}_removed/cactus_{{sg}}Removed_nucleotides.txt"), 
        self_df = f"{CACTUS_DIR}/{{sg}}_removed/cactus_{{sg}}Removed_blocks_with_self_alignments.txt", 
        dups_df = f"{CACTUS_DIR}/{{sg}}_removed/cactus_{{sg}}Removed_blocks_with_dup_alignments.txt", 
    conda: "../envs/biopython.yaml"
    script:
        "../scripts/python/get_nucl_from_cactus_alignments.py"

rule concat_cactus_nucleotides:
    input:
        expand(rules.get_nucl_from_cactus_alignments.output, sg=["TrepO", "TrepP"])
    output:
        temp(f"{CACTUS_DIR}/cactus_nucleotides.txt")
    shell:
        """
        awk 'NR == 1 || FNR > 1' {input} > {output}
        """

rule split_cactus_nucl_by_chrom:
    input:
        rules.concat_cactus_nucleotides.output
    output:
        f"{CACTUS_DIR}/cactus_nucleotides/{{chrom}}_cactus_nucleotides.txt"
    shell:
        """
        head -n1 {input} > {output}
        grep {wildcards.chrom} {input} >> {output}
        """

rule cactus_done:
    input:
        expand(rules.split_cactus_nucl_by_chrom.output, chrom=ALL_CHROMS)
    output:
        f"{CACTUS_DIR}/cactus.done"
    shell:
        """
        touch {output}
        """
