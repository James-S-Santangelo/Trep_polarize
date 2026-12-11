# The two T. repens subgenomes enter the species tree and the Cactus alignment
# as separate genomes, extracted from the panel's reference so that alignment
# coordinates are panel coordinates (no liftover, same chromosome names).


rule subgenome_fasta:
    input:
        ref=config["reference"],
        fai=f"{config['reference']}.fai",
    output:
        fa=f"{GENOMES_DIR}/{{sg}}_subgenome.fa",
        fai=f"{GENOMES_DIR}/{{sg}}_subgenome.fa.fai",
    log:
        f"{LOGS}/subgenome_fasta/{{sg}}.log",
    conda:
        "../envs/htslib.yaml"
    params:
        chroms=lambda w: " ".join(CHROMS_OF[w.sg]),
        n=lambda w: len(CHROMS_OF[w.sg]),
    shell:
        """
        (
            samtools faidx {input.ref} {params.chroms} >{output.fa}
            samtools faidx {output.fa}
            [ "$(wc -l <{output.fai})" -eq {params.n} ]
        ) &>{log}
        """
