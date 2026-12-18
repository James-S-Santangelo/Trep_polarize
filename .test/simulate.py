#!/usr/bin/env python3
"""
Simulated inputs for the test run, with the true ancestral allele of every
SNP recorded so polarization accuracy can be checked.

Two chromosomes (one per subgenome). An ancestral sequence evolves along a
fixed tree into the T. repens subgenome references and the outgroups. The
panel SNPs have a neutral-like derived frequency spectrum; the reference
carries the derived allele at a rate equal to its frequency, so REF is often
not ancestral. Writes:
  reference FASTA, panel VCF + normalized (unfiltered, GQ/DP/AD) VCF,
  duplicate positions and site-depth table per chromosome, SAM files of the
  panel samples (depth and MAPQ only, with low-depth, low-MAPQ and
  collapsed-repeat blocks) and of a read-based outgroup (2 samples), a cactus-style
  MAF per chromosome (with minus-strand reference blocks, insertions,
  duplicated outgroup rows, duplicated-reference blocks, soft-masking and
  missing rows), truth.tsv, and for the species-tree stage 60 BUSCO-like
  genes placed in every genome (inside the T. repens chromosomes, SNP-free;
  as contigs in the outgroup assemblies) with compleasm-style outputs
  (gene_marker.fasta, detected_genes.gff, summary.txt).
"""

import argparse
import os

import numpy as np

B = np.array(list("ACGT"))
COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "a": "t", "c": "g", "g": "c", "t": "a", "-": "-", "N": "N", "n": "n"}


def mutate(seq, rate, rng):
    s = seq.copy()
    hit = rng.random(len(s)) < rate
    s[hit] = (s[hit] + rng.integers(1, 4, hit.sum())) % 4
    return s


def revcomp(t):
    return "".join(COMP[c] for c in reversed(t))


CODE = {a + b + c: aa for (a, b, c), aa in zip(
    [(x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG"],
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}
SENSE = [c for c, aa in CODE.items() if aa != "*"]
EXCLUDED = "SX"     # called by the panel, then excluded (in the normalized BCF only)
GENOMES = ["TrepOcc", "TrepPall", "Tocc", "Tprat", "Tfrag", "Mtrun"]


def translate(cds):
    return "".join(CODE[cds[i:i + 3]] for i in range(0, len(cds) - 2, 3))


def simulate_genes(n=60, codons=150, seed=21):
    """
    BUSCO-like single-copy genes for the species-tree test: codon sequences
    evolved along (((((TrepOcc,Tocc),TrepPall),Tprat),Tfrag),Mtrun) (~30% of
    loci swap TrepOcc and TrepPall), with substitutions that would create a
    stop codon rejected. Per locus: CDS per genome (+ terminal TAA), an
    intron split mid-codon for every third locus, minus strand for every
    fourth. Locus 5: Tprat has a 1-base insertion in its CDS (a miniprot
    frameshift) while its protein is the intended one, so the codon step must
    mask Tprat there. Locus 7: absent from Mtrun (not single-copy
    everywhere). Loci with k % 5 == 2 (Mtrun) and k % 10 == 4 (TrepOcc):
    miniprot's quirk for alignments that do not end at a stop codon: the gene
    continues past the protein, the CDS lines stop at the last aligned codon,
    and the marker protein carries one extra residue (the next codon's).
    """
    r = np.random.default_rng(seed)

    def ev(cds, d):
        out = list(cds)
        for i in range(3, len(out)):          # keep the start codon
            if r.random() < d:
                c0 = i - i % 3
                old = out[i]
                out[i] = "ACGT"[(("ACGT".index(old)) + int(r.integers(1, 4))) % 4]
                if CODE["".join(out[c0:c0 + 3])] == "*":
                    out[i] = old
        return "".join(out)

    loci = []
    for k in range(n):
        root = "ATG" + "".join(SENSE[i] for i in r.integers(0, len(SENSE), codons - 1))
        tfrag = ev(root, 0.12)
        n1 = ev(root, 0.03)
        tprat = ev(n1, 0.08)
        n2 = ev(n1, 0.03)
        a1, a2 = ("TrepPall", "TrepOcc") if r.random() < 0.3 else ("TrepOcc", "TrepPall")
        n3 = ev(n2, 0.02)
        cds = {a1: ev(n3, 0.02), "Tocc": ev(n3, 0.02), a2: ev(n2, 0.04),
               "Tprat": tprat, "Tfrag": tfrag, "Mtrun": ev(root, 0.35)}
        prot = {g: translate(c) for g, c in cds.items()}
        genomic_cds = {g: c + "TAA" for g, c in cds.items()}
        if k == 5:
            c = genomic_cds["Tprat"]
            genomic_cds["Tprat"] = c[:200] + "A" + c[200:]
        tail = {}
        for g in [g for g, on in (("Mtrun", k % 5 == 2), ("TrepOcc", k % 10 == 4)) if on]:
            if g in cds:
                nxt = SENSE[int(r.integers(0, len(SENSE)))]
                genomic_cds[g] = cds[g]
                tail[g] = nxt + "".join(SENSE[i] for i in r.integers(0, len(SENSE), 5)) + "TGA"
                prot[g] = prot[g] + CODE[nxt]
        if k == 7:
            for d in (cds, prot, genomic_cds, tail):
                d.pop("Mtrun", None)
        intron = None
        if k % 3 == 0:
            intron = (151, "GTAAGT" + "".join("ACGT"[i] for i in r.integers(0, 4, 48)) + "TTTCAG")
        loci.append({"busco": f"{3000 + k}at3193", "cds": genomic_cds, "prot": prot,
                     "tail": tail, "intron": intron, "minus": k % 4 == 1})
    return loci


def gene_genomic(locus, g):
    """Genomic sequence (gene strand) and exon spans (the CDS lines) relative
    to its start; a tail is genome sequence after the CDS lines."""
    c = locus["cds"][g]
    t = locus["tail"].get(g, "")
    if locus["intron"]:
        cut, intr = locus["intron"]
        return c[:cut] + intr + c[cut:] + t, [(0, cut), (cut + len(intr), len(c) + len(intr))]
    return c + t, [(0, len(c))]


def place_gene(locus, g, contig, start0, gff, markers, seq_out):
    """Write the gene at start0 (0-based) of contig into seq_out (a list of
    bases), and compleasm-style GFF/marker records."""
    gen, exons = gene_genomic(locus, g)
    if locus["minus"]:
        gen = revcomp(gen)
        exons = [(len(gen) - e, len(gen) - s) for s, e in exons]
    seq_out[start0:start0 + len(gen)] = list(gen)
    strand = "-" if locus["minus"] else "+"
    b = locus["busco"]
    gff.append(f"{contig}\t.\tmRNA\t{start0 + 1}\t{start0 + len(gen)}\t.\t{strand}\t.\t"
               f"ID={b};Status=Single;\n")
    for s_, e_ in sorted(exons):
        gff.append(f"{contig}\t.\tCDS\t{start0 + s_ + 1}\t{start0 + e_}\t.\t{strand}\t.\t"
                   f"Parent={b};\n")
    markers.append(f">{b}_1\n{locus['prot'][g]}\n")
    return len(gen)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--resultsdir", required=True)
    ap.add_argument("--length", type=int, default=200000)
    ap.add_argument("--samples", type=int, default=30)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    o = a.outdir
    for d in ["vcf", "normalized", "site_depth", "panel_bams/projA", "panel_bams/projB", "reads"]:
        os.makedirs(f"{o}/{d}", exist_ok=True)
    os.makedirs(f"{a.resultsdir}/cactus/maf", exist_ok=True)
    os.makedirs(f"{a.resultsdir}/species_tree", exist_ok=True)

    L = a.length
    chroms = {"CP000001.1": "Occ", "CP000002.1": "Pall"}
    samples = [f"S{i:02d}" for i in range(a.samples)]
    ref_fa = open(f"{o}/reference.fa", "w")
    truth = open(f"{o}/truth.tsv", "w")
    truth.write("chrom\tpos\tancestral\tderived\tref\tdaf\n")
    sam_hdr = "".join(f"@SQ\tSN:{c}\tLN:{L}\n" for c in chroms)
    # two samples per progenitor at different coverage (per-sample depth caps)
    read_cov = {1: 15, 2: 40}
    sams = {}
    for sp in ("Tocc", "Tpall"):
        for k in (1, 2):
            fh = open(f"{o}/reads/{sp}_{k}.sam", "w")
            fh.write(sam_hdr + f"@RG\tID:{sp}_{k}\tSM:{sp}_{k}\n")
            sams[(sp, k)] = fh
    prng = np.random.default_rng(a.seed + 100)   # panel reads, depth and FORMAT fields
    pbams = {}
    for smp in samples:
        proj = "projA" if int(smp[1:]) % 2 else "projB"
        fh = open(f"{o}/panel_bams/{proj}/{smp}.sam", "w")
        fh.write(sam_hdr + f"@RG\tID:{smp}\tSM:{smp}\n")
        pbams[smp] = fh

    genes = simulate_genes()
    gene_starts = [3000 + 3200 * k for k in range(len(genes))]
    gff = {g: [] for g in GENOMES}
    markers = {g: [] for g in GENOMES}

    for chrom, sg in chroms.items():
        anc = rng.integers(0, 4, L)               # ancestor of focal + outgroups
        node_far = mutate(anc, 0.02, rng)         # lineage towards Tfrag/Tprat split
        tfrag = mutate(anc, 0.10, rng)
        tprat = mutate(node_far, 0.06, rng)
        root_rep = mutate(node_far, 0.03, rng)    # ancestor of T. repens + progenitor
        prog = mutate(root_rep, 0.01, rng)        # progenitor (Tocc / Tpall)
        focal_anc = mutate(root_rep, 0.01, rng)   # T. repens ancestral state

        # BUSCO-like genes in the T. repens subgenome (and the same genes in
        # the outgroup rows at those positions); no SNPs inside genes
        focal = {"Occ": "TrepOcc", "Pall": "TrepPall"}[sg]
        arrs = {focal: focal_anc, "Tprat": tprat, "Tfrag": tfrag}
        gene_mask = np.zeros(L, bool)
        for locus, st in zip(genes, gene_starts):
            n_ref = None
            for g, arr in arrs.items():
                buf = [""] * (L + 1000)
                n_ = place_gene(locus, g, chrom, st, gff[g] if g == focal else [],
                                markers[g] if g == focal else [], buf)
                n_ref = n_ if g == focal else n_ref
                if n_ == n_ref:        # same length as the T. repens gene
                    arr[st:st + n_] = ["ACGT".index(x) for x in buf[st:st + n_]]
            gene_mask[st:st + n_ref] = True

        # SNPs: true ancestral = focal_anc; derived allele frequency ~ 1/i
        snp_pos = np.sort(rng.choice(np.setdiff1d(np.arange(100, L - 100), np.flatnonzero(gene_mask)),
                                     size=L // 100, replace=False))
        n = 2 * a.samples
        i = np.arange(1, n)
        p = (1 / i) / (1 / i).sum()
        dcount = rng.choice(i, size=len(snp_pos), p=p)
        daf = dcount / n
        derived = (focal_anc[snp_pos] + rng.integers(1, 4, len(snp_pos))) % 4
        refseq = focal_anc.copy()
        carries = rng.random(len(snp_pos)) < daf
        refseq[snp_pos[carries]] = derived[carries]

        # reference with soft-masked stretches
        txt = np.array(list("".join(B[refseq])))
        for st in rng.integers(0, L - 2000, 20):
            txt[st:st + 1000] = np.char.lower(txt[st:st + 1000])
        ref_fa.write(f">{chrom}\n")
        s = "".join(txt)
        for k in range(0, L, 80):
            ref_fa.write(s[k:k + 80] + "\n")

        # panel reads (SEQ '*': only depth and MAPQ matter), per 1-kb block:
        # normal (12x, MAPQ 60), low depth (2x), low MAPQ (12x, 80% of reads
        # MAPQ 5, as at mismapped homeologs) and collapsed repeats (3x depth);
        # each sample has its own coverage multiplier
        nblk = L // 1000
        btype = prng.choice(4, nblk, p=[0.8, 0.08, 0.06, 0.06])
        bcov = np.array([12.0, 2.0, 12.0, 36.0])[btype]
        dp30 = {}
        for smp in samples + [EXCLUDED]:
            mult = prng.uniform(0.7, 1.3)
            nreads = prng.poisson(bcov * mult * 1000 / 100)
            st = np.concatenate([b * 1000 + prng.integers(0, 1000, k) for b, k in enumerate(nreads)])
            st = np.sort(st[st <= L - 100])
            mq = np.where((btype[st // 1000] == 2) & (prng.random(len(st)) < 0.8), 5, 60)
            if smp in samples:
                pbams[smp].write("".join(
                    f"{smp}_{chrom}_{k}\t0\t{chrom}\t{x + 1}\t{q}\t100M\t*\t0\t0\t*\t*\tRG:Z:{smp}\n"
                    for k, (x, q) in enumerate(zip(st, mq))))
            d = np.zeros(L + 1, np.int32)
            ok = mq >= 30
            np.add.at(d, st[ok], 1)
            np.add.at(d, st[ok] + 100, -1)
            dp30[smp] = np.cumsum(d[:L])

        def fmt(gt, dp):
            """GT:GQ:DP:AD with GQ rising ~3.5 per read (GQ 20 at ~7 reads)."""
            if dp == 0:
                return "./.:.:0:0,0"
            n_alt = gt.count("1")
            ao = 0 if n_alt == 0 else (dp if n_alt == 2 else int(prng.binomial(dp, 0.5)))
            gq = int(np.clip(round(3.5 * dp - 5 + prng.normal(0, 2)), 0, 99))
            return f"{gt}:{gq}:{dp}:{dp - ao},{ao}"

        # panel VCF: genotypes from daf, ~3% missing; AC/AN deliberately absent.
        # normalized "BCF" (all records, unfiltered, every called sample incl.
        # one the panel later excluded): the SNPs plus filtered-out records
        hdr = (
            "##fileformat=VCFv4.2\n" + "".join(f"##contig=<ID={c},length={L}>\n" for c in chroms)
            + '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        )
        hdr_norm = hdr + (
            '##FORMAT=<ID=GQ,Number=1,Type=Float,Description="Genotype quality">\n'
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n'
            '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
            + "\t".join(samples + [EXCLUDED]) + "\n"
        )
        hdr += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n"
        norm = []
        snp_dp = []
        with open(f"{o}/vcf/{chrom}_snps.vcf", "w") as fh:
            fh.write(hdr)
            for j, pos0 in enumerate(snp_pos):
                r = B[refseq[pos0]]
                alt_base = B[derived[j]] if refseq[pos0] == focal_anc[pos0] else B[focal_anc[pos0]]
                p_alt = daf[j] if refseq[pos0] == focal_anc[pos0] else 1 - daf[j]
                gts, full = [], []
                for _ in samples:
                    g = rng.random(2) < p_alt
                    gt = f"{int(g[0])}/{int(g[1])}"
                    full.append(gt)
                    gts.append("./." if rng.random() < 0.03 else gt)
                full.append("0/0")
                fh.write(f"{chrom}\t{pos0 + 1}\t.\t{r}\t{alt_base}\t50\tPASS\t.\tGT\t" + "\t".join(gts) + "\n")
                norm.append((pos0 + 1, f"{chrom}\t{pos0 + 1}\t.\t{r}\t{alt_base}\t50\t.\t.\tGT:GQ:DP:AD\t"
                             + "\t".join(fmt(gt, int(dp30[smp][pos0]))
                                         for gt, smp in zip(full, samples + [EXCLUDED])) + "\n"))
                snp_dp.append(sum(int(dp30[smp][pos0]) for smp in samples))
                truth.write(f"{chrom}\t{pos0 + 1}\t{B[focal_anc[pos0]]}\t{B[derived[j]]}\t{r}\t{daf[j]:.4f}\n")
        # filtered-out variants: normalized BCF only (an indel and some SNPs)
        for pos0 in rng.choice(np.setdiff1d(np.arange(200, L - 200), snp_pos), 300, replace=False):
            r = B[refseq[pos0]]
            if rng.random() < 0.3:
                rec = f"{r}{B[refseq[pos0 + 1]]}{B[refseq[pos0 + 2]]}\t{r}"
            else:
                rec = f"{r}\t{B[(refseq[pos0] + 1) % 4]}"
            norm.append((pos0 + 1, f"{chrom}\t{pos0 + 1}\t.\t{rec}\t5\t.\t.\tGT:GQ:DP:AD\t"
                         + "\t".join(fmt("0/0", int(dp30[smp][pos0])) for smp in samples + [EXCLUDED]) + "\n"))
        with open(f"{o}/normalized/{chrom}_normalized.vcf", "w") as fh:
            fh.write(hdr_norm + "".join(line for _, line in sorted(norm)))
        # positions dropped upstream for duplicate records: in neither VCF
        used = np.array(sorted(p for p, _ in norm)) - 1
        dups = np.sort(prng.choice(np.setdiff1d(np.arange(300, L - 300), np.concatenate([used, used + 1, used + 2])),
                                   20, replace=False))
        with open(f"{o}/normalized/{chrom}_duplicate_positions.txt", "w") as fh:
            fh.write("".join(f"{chrom}\t{x + 1}\n" for x in dups))
        # the panel's site-depth table (median summed FORMAT/DP at SNPs)
        med = float(np.median(snp_dp))
        with open(f"{o}/site_depth/{chrom}_snps_site_depth.tsv", "w") as fh:
            fh.write("chrom\tsite_type\tn_sites\tmedian\tmax_depth\n"
                     f"{chrom}\tsnps\t{len(snp_dp)}\t{med:g}\t{int(2 * med)}\n")

        # read-based progenitor outgroup on its own subgenome: progenitor + het sites
        sp = "Tocc" if sg == "Occ" else "Tpall"
        het = rng.random(L) < 0.002
        other = (prog + 1) % 4
        for k in (1, 2):
            sam = sams[(sp, k)]
            for r_i in range(L * read_cov[k] // 100):
                st = int(rng.integers(0, L - 100))
                hap = prog[st:st + 100].copy()
                h = het[st:st + 100] & (rng.random(100) < 0.5)
                hap[h] = other[st:st + 100][h]
                sq = "".join(B[hap])
                sam.write(f"{sp}{k}_{chrom}_{r_i}\t0\t{chrom}\t{st + 1}\t60\t100M\t*\t0\t0\t{sq}\t{'I' * 100}\tRG:Z:{sp}_{k}\n")

        # MAF with T. repens subgenome as reference
        refname = {"Occ": "TrepOcc", "Pall": "TrepPall"}[sg]
        rows_src = {"Tprat": tprat, "Tfrag": tfrag}
        if sg == "Occ":
            rows_src["Tocc"] = prog
        else:
            rows_src["Tocc"] = mutate(prog, 0.05, rng)  # wrong progenitor: distant-ish
        with open(f"{a.resultsdir}/cactus/maf/{chrom}.maf", "w") as m:
            m.write("##maf version=1\n\n")
            pos = 0
            while pos < L:
                size = int(min(rng.integers(200, 800), L - pos))
                if rng.random() < 0.08:          # unaligned gap
                    pos += size
                    continue
                cols_ref = list("".join(txt[pos:pos + size]))
                rows = {g: list(np.char.lower(B[v[pos:pos + size]]) if rng.random() < 0.3 else B[v[pos:pos + size]])
                        for g, v in rows_src.items() if rng.random() > 0.1}
                # insertion relative to the reference
                if size > 50 and rng.random() < 0.3:
                    ins_at = int(rng.integers(10, size - 10))
                    cols_ref.insert(ins_at, "-")
                    for g in rows:
                        rows[g].insert(ins_at, "A")
                # deletions in outgroups
                for g in rows:
                    if rng.random() < 0.3:
                        dst = int(rng.integers(0, len(rows[g]) - 5))
                        rows[g][dst:dst + 5] = ["-"] * 5
                ref_t = "".join(cols_ref)
                minus = rng.random() < 0.25
                lines = []
                if minus:
                    lines.append((refname, chrom, L - (pos + size), size, "-", L, revcomp(ref_t)))
                else:
                    lines.append((refname, chrom, pos, size, "+", L, ref_t))
                if rng.random() < 0.03:        # duplicated in T. repens: whole block unusable
                    lines.append((refname, chrom, 5, size, "+", L, ref_t))
                for g, t in rows.items():
                    t = "".join(t)
                    t = revcomp(t) if minus else t
                    nb = len(t.replace("-", ""))
                    lines.append((g, "scaf1", 1000, nb, "+", 10 ** 7, t))
                    if g == "Tprat" and rng.random() < 0.05:   # duplicated outgroup row
                        lines.append((g, "scaf2", 50, nb, "-", 10 ** 7, t))
                m.write("a score=0\n")
                for g, c, st, sz, strand, srcsize, t in lines:
                    m.write(f"s {g}.{c} {st} {sz} {strand} {srcsize} {t}\n")
                m.write("\n")
                pos += size

    ref_fa.close()
    truth.close()
    for fh in sams.values():
        fh.close()
    # mock compleasm library (its outputs are pre-seeded below)
    lib = f"{o}/busco_lib"
    for d in ["embryophyta_odb12/hmms", "eukaryota_odb12/hmms", "placement_files"]:
        os.makedirs(f"{lib}/{d}", exist_ok=True)
    for f in ["embryophyta_odb12/scores_cutoff", "embryophyta_odb12/refseq_db.faa.gz",
              "embryophyta_odb12.done",
              "eukaryota_odb12.done", "placement_files.done"]:
        open(f"{lib}/{f}", "w").close()
    with open(f"{lib}/file_versions.tsv", "w") as fh:
        fh.write("embryophyta_odb12\t2024-01-08\tx\tEukaryota\tlineages\n"
                 "eukaryota_odb12\t2024-01-08\tx\tEukaryota\tlineages\n")
    # outgroup assemblies (index_Trep_refs layout + table): one contig per
    # BUSCO-like gene with random flanks (Tocc, Tprat, Tfrag), and Mtrun
    # outside the table (explicit path in the config)
    rg = np.random.default_rng(31)

    def gene_contigs(g, path):
        with open(path, "w") as fa:
            for k, locus in enumerate(genes):
                if g not in locus["cds"]:
                    continue
                contig = f"{g}_ctg{k}"
                gen, _ = gene_genomic(locus, g)
                buf = list("".join("ACGT"[i] for i in rg.integers(0, 4, 2 * 60 + len(gen))))
                place_gene(locus, g, contig, 60, gff[g], markers[g], buf)
                fa.write(f">{contig} simulated gene {locus['busco']}\n{''.join(buf)}\n")

    with open(f"{o}/assemblies.tsv", "w") as fh:
        fh.write("accession\tgenus_dir\tspecies_dir\tprefix\torganism\n")
        for acc, sp, asm, g in [("GCA_000000001.1", "occidentale", "TestOcc", "Tocc"),
                                ("GCA_000000002.1", "pratense", "TestPrat", "Tprat"),
                                ("GCA_000000003.1", "fragiferum", "TestFrag", "Tfrag")]:
            prefix = f"{acc}_{asm}"
            os.makedirs(f"{o}/assemblies/{sp}/{acc}", exist_ok=True)
            gene_contigs(g, f"{o}/assemblies/{sp}/{acc}/{prefix}_genomic.fna")
            fh.write(f"{acc}\ttrifolium\t{sp}\t{prefix}\tTrifolium {sp}\n")
    os.makedirs(f"{o}/other_assemblies", exist_ok=True)
    gene_contigs("Mtrun", f"{o}/other_assemblies/Mtrun_genomic.fna")
    # compleasm outputs (pre-seeded: compleasm itself is not run in the test)
    for g in GENOMES:
        d = f"{a.resultsdir}/species_tree/compleasm/{g}/embryophyta_odb12"
        os.makedirs(d, exist_ok=True)
        with open(f"{d}/gene_marker.fasta", "w") as fh:
            fh.write("".join(markers[g]))
        with open(f"{d}/detected_genes.gff", "w") as fh:
            fh.write("##gff-version 3\n" + "".join(gff[g]))
        with open(f"{a.resultsdir}/species_tree/compleasm/{g}/summary.txt", "w") as fh:
            fh.write(f"## lineage: embryophyta_odb12\nS:{len(markers[g])}\n")
    for fh in pbams.values():
        fh.close()
    with open(f"{o}/chromosomes.tsv", "w") as fh:
        fh.write("chrom\tname\tsubgenome\n")
        for c, sg in chroms.items():
            fh.write(f"{c}\tChr01_{sg}\t{sg}\n")


if __name__ == "__main__":
    main()
