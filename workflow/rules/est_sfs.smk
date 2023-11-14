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

rule write_est_sfs_input_files:
    input:
        rules.join_allele_counts_and_cactus_nucleotides.output
    output:
        data = f"{EST_SFS_DIR}/input_files/{{chrom}}_data_file.txt",
        config = f"{EST_SFS_DIR}/input_files/{{chrom}}_config_file.txt",
        seed = f"{EST_SFS_DIR}/input_files/{{chrom}}_seed.txt"
    conda: "../envs/est_sfs.yaml"
    params:
        n_outgroup = 2,
        model = 2,
        nrandom = 10
    notebook:
        "../notebooks/write_est_sfs_input_file.py.ipynb"

rule run_est_sfs:
    input:
        seed = rules.write_est_sfs_input_files.output.seed,
        config = rules.write_est_sfs_input_files.output.config,
        data = rules.write_est_sfs_input_files.output.data
    output:
        sfs = f"{EST_SFS_DIR}/output_files/{{chrom}}_output.sfs",
        pval = f"{EST_SFS_DIR}/output_files/{{chrom}}_output.pvals"
    log: f"{LOG_DIR}/est_sfs/{{chrom}}_est_sfs.log"
    conda: "../envs/est_sfs.yaml"
    shell:
        """
        est-sfs {input.config} {input.data} {input.seed} \
            {output.sfs} {output.pval} verbose &> {log}
        """

rule write_inferred_ancestral_alleles:
    input:
        pval = rules.run_est_sfs.output.pval,
        alleles = rules.join_allele_counts_and_cactus_nucleotides.output
    output:
        polar = f"{ANCESTRAL_DIR}/polarized/{{chrom}}_ancestral_alleles.txt",
        unclear = f"{ANCESTRAL_DIR}/unpolarized/{{chrom}}_ancestral_alleles_unclear.txt", 
    conda: "../envs/est_sfs.yaml"
    params:
        cutoff = 0.90
    notebook:
        "../notebooks/write_inferred_ancestral_alleles.r.ipynb"

rule est_sfs_done:
    input:
        expand(rules.write_inferred_ancestral_alleles.output, chrom=ALL_CHROMS)
    output:
        f"{EST_SFS_DIR}/est_sfs.done"
    shell:
        """
        touch {output}
        """
