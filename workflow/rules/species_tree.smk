rule download_embryophyta_db:
    output:
        directory(f"{TREE_DIR}/buscos/embryophyta_db")
    log: f"{LOG_DIR}/compleasm/download_embryophyta.log"
    conda: "../envs/tree.yaml"
    shell:
        """
        compleasm download -L {output} embryophyta &> {log}
        """
    
rule run_compleasm:
    input:
        fasta = lambda w: config["genomes"][w.ref],
        db = rules.download_embryophyta_db.output
    output:
        f"{TREE_DIR}/buscos/{{ref}}/embryophyta_odb10/gene_marker.fasta"
    log: f"{LOG_DIR}/compleasm/{{ref}}_compleasm.log"
    conda: "../envs/tree.yaml"
    threads: 8
    params:
        outdir = f"{TREE_DIR}/buscos/{{ref}}"
    shell:
        """
        compleasm run -a {input.fasta} \
            -L {input.db} \
            -t {threads} \
            -o {params.outdir} \
            -l embryophyta &> {log}
        """

checkpoint create_sco_fastas:
    input:
        fastas = expand(rules.run_compleasm.output, ref=REFS)
    output:
        directory(f"{TREE_DIR}/buscos/sco_fastas")
    conda: "../envs/tree.yaml"
    params:
        refs = REFS
    notebook:
        "notebooks/create_sco_fastas.py.ipynb"

rule run_mafft:
    input:
        f"{TREE_DIR}/buscos/sco_fastas/{{sco}}.fasta"
    output:
        f"{TREE_DIR}/buscos/mafft_alignments/{{sco}}.fasta"
    conda: "../envs/tree.yaml"
    threads: 2
    log: f"{LOG_DIR}/mafft/{{sco}}_mafft.log"
    shell:
        """
        linsi --thread {threads} {input} > {output} 2> {log}
        """
        
rule run_trimal:
    input:
        f"{TREE_DIR}/buscos/mafft_alignments/{{sco}}.fasta"
    output:
        f"{TREE_DIR}/buscos/trimal_alignments/{{sco}}.fasta"
    conda: "../envs/tree.yaml"
    threads: 2
    log: f"{LOG_DIR}/trimal/{{sco}}_trimal.log"
    shell:
        """
        trimal -in {input} -out {output} -automated1 2> {log}
        """

def get_SCOs(wildcards):
    ck_output = checkpoints.create_sco_fastas.get(**wildcards).output[0]
    SCO, = glob_wildcards(os.path.join(ck_output, "{sco}.fasta"))
    return expand(f"{TREE_DIR}/buscos/trimal_alignments/{{sco}}.fasta", sco=SCO)

rule catfasta2phyml:
    input:
        get_SCOs
    output:
        f"{TREE_DIR}/buscos/all_scos_concatenated.fasta"
    conda: "../envs/tree.yaml"
    threads: 2
    log: f"{LOG_DIR}/catfasta2phyml/catfasta2phyml.log"
    shell:
        """
        catfasta2phyml -f -c {input} > {output} 2> {log}
        """

rule split_tree_input_by_subgenome:
    input:
        rules.catfasta2phyml.output
    output:
        f"{TREE_DIR}/buscos/all_scos_concatenated_{{sg}}Removed.fasta"
    conda: "../envs/tree.yaml"
    script:
        "scripts/python/split_tree_input_by_subgenome.py"

rule run_iqtree:
    input:
        rules.split_tree_input_by_subgenome.output 
    output:
        tree = f"{TREE_DIR}/iqtree/all_scos_{{sg}}Removed.treefile"
    conda: "../envs/tree.yaml"
    threads: 2
    log: f"{LOG_DIR}/iqtree/iqtree_{{sg}}Removed.log"
    threads: 8
    params:
        prefix = f"{TREE_DIR}/iqtree/all_scos_{{sg}}Removed" 
    shell:
        """
        iqtree -s {input} -nt {threads} --seqtype AA --prefix {params.prefix} &> {log}
        """

rule trees_done:
    input:
        expand(rules.run_iqtree.output, sg=["TrepO", "TrepP"])
    output:
        f"{TREE_DIR}/trees.done"
    shell:
        """
        touch {output}
        """

