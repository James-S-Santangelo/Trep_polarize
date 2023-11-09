from tqdm import tqdm
from itertools import groupby
import pandas as pd

def contains_alns(ln):
    return ln[0] == "s"

with open(snakemake.input["maf"][0], "r") as fin:
    blocks = [[ln.split() for ln in group] for has_data, group in groupby(fin, contains_alns) if has_data]

df_list = []
blocks_with_dups = []
blocks_with_self = []
for blk in tqdm(blocks):
    nucl_dict = {}
    num_alns = len(blk)

    # Ignore block with multiple alignments to either outgroup
    sps = [blk[i][1].split(".")[0] for i in range(1, num_alns)]
    dups = [x for x in sps if sps.count(x) > 1]
    if dups:
        blocks_with_dups.append(blk)
        continue
        
    # Blocks with over 3 alignments and no dups have self alignments
    if num_alns > 3:
        blocks_with_self.append(blk)
        continue
    else:

        ref_sp = blk[0][1].split(".")[0]
        ref_seq = blk[0][6]
        chrom = blk[0][1].split(".")[1]
        start = int(blk[0][2])

        alpha_chars = sum(c.isalpha() for c in ref_seq)
        nucl_dict["chrom"] = [chrom for x in range(alpha_chars)]
        nucl_dict["pos"] = [start + i for i in range(alpha_chars)]
        nucl_dict[ref_sp] = [nuc for nuc in ref_seq if nuc != "-"]


        for i in range(1, num_alns):
            sp = blk[i][1].split(".")[0]
            sps.append(sp)
            seq = blk[i][6]
            nucl_dict[sp] = [nuc for i, nuc in enumerate(seq) if ref_seq[i] != "-"]

        df_list.append(pd.DataFrame(nucl_dict))

nucl_df = pd.concat(df_list, axis=0)
nucl_df.to_csv(snakemake.output["nucl_df"], sep="\t", index=False)

with open(snakemake.output["dups_df"], "w") as fout:
    for blk in blocks_with_dups:
        fout.write(f"{blk}\n")

with open(snakemake.output["self_df"], "w") as fout:
    for blk in blocks_with_self:
        fout.write(f"{blk}\n")
