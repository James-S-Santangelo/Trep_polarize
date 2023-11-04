from Bio import SeqIO

with open(snakemake.output[0], "w") as fout:
    for record in SeqIO.parse(snakemake.input[0], "fasta"):
        if record.id != snakemake.wildcards["sg"]:
            fout.write(f">{record.id}\n{record.seq}\n")
    
