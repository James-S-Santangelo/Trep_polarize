rule get_vcf_allele_counts:
    input:
        vcf = config["snp_vcf"]
    output:
        f"{EST_SFS_DIR}/allele_counts/allele_counts.txt"
    conda: "../envs/est_sfs.yaml"
    notebook:
        "../notebooks/get_vcf_allele_counts.py.ipynb"

rule split_allele_counts_by_chrom:
    input:
        rules.get_vcf_allele_counts.output
    output:
        f"{EST_SFS_DIR}/allele_counts/{{chrom}}_allele_counts.txt"
    shell:
        """
        head -n1 {input} > {output}
        grep {wildcards.chrom} {input} >> {output}
        """

rule join_allele_counts_and_cactus_nucleotides:
    input:
        ac = rules.split_allele_counts_by_chrom.output,
        cn = rules.split_cactus_nucl_by_chrom.output
    output:
        f"{EST_SFS_DIR}/merged_count_files/{{chrom}}_ac_nucl.txt"
    conda: "../envs/est_sfs.yaml"
    notebook:
        "../notebooks/join_allele_counts_and_cactus_nucleotides.r.ipynb"

rule concat_chromosomal_ac_nucl_files:
    input:
        expand(rules.join_allele_counts_and_cactus_nucleotides.output, chrom=ALL_CHROMS)
    output:
        f"{EST_SFS_DIR}/ac_nucl.txt"
    shell:
        """
        awk 'NR == 1 || FNR > 1' {input} > {output}
        """
        
rule write_est_sfs_input_files:
    input:
        rules.concat_chromosomal_ac_nucl_files.output
    output:
        data = f"{EST_SFS_DIR}/data_file.txt",
        config = f"{EST_SFS_DIR}/config_file.txt",
        seed = f"{EST_SFS_DIR}/seed.txt"
    conda: "../envs/est_sfs.yaml"
    params:
        n_outgroup = 2,
        model = 2,
        nrandom = 10
    notebook:
        "../notebooks/write_est_sfs_input_file.py.ipynb"

rule est_sfs_done:
    input:
        rules.write_est_sfs_input_files.output
    output:
        f"{EST_SFS_DIR}/est_sfs.done"
    shell:
        """
        touch {output}
        """
