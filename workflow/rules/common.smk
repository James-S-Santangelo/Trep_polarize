# Helper functions only (no rules). Anything that touches the filesystem runs
# once at parse time, from the Snakefile.

import gzip
import math
import os
import re
import zlib

GENOME_NAME_RE = re.compile(r"^[A-Za-z][A-Za-z0-9_]*$")


def check_genome_name(name, where):
    """
    Genome names become HAL genome names and MAF row prefixes
    ("<genome>.<chrom>"); the MAF parser splits on the first dot, so names
    must not contain dots (chromosome names may, e.g. CP125836.1).
    """
    if not GENOME_NAME_RE.match(name):
        raise ValueError(
            f"{where}: genome name '{name}' must match {GENOME_NAME_RE.pattern} "
            "(letters, digits, underscore; no dots or spaces)"
        )


def read_fai(path):
    """{sequence: length} from a samtools .fai index."""
    if not os.path.exists(path):
        raise ValueError(
            f"{path} not found: index the reference with 'samtools faidx' first"
        )
    out = {}
    with open(path) as fh:
        for line in fh:
            name, length = line.split("\t")[:2]
            out[name] = int(length)
    return out


def chunk_ids(length, chunk_size):
    """1-based chunk numbers for a chromosome split into equal-size chunks."""
    return [str(i) for i in range(1, math.ceil(length / chunk_size) + 1)]


def vcf_samples(path):
    """
    Sample names from the #CHROM line of a (b)gzipped VCF, read with the
    standard library so the sample list is known at DAG construction.
    """
    if not os.path.exists(path):
        raise ValueError(f"Panel VCF not found: {path}")
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                return line.rstrip("\n").split("\t")[9:]
            if not line.startswith("#"):
                break
    raise ValueError(f"No #CHROM header line in {path}")


def find_files(roots, suffix, names, exclude_dirs=()):
    """
    One walk over `roots`, matching files named exactly {name}{suffix} for the
    requested names. Raises (naming the samples) when a name has zero or
    several matches, so problems surface at DAG construction, not mid-run.
    """
    if isinstance(roots, str):
        roots = [roots]
    wanted = set(names)
    hits = {n: [] for n in wanted}
    exclude = set(exclude_dirs)
    seen = set()
    stack = list(roots)
    while stack:
        d = stack.pop()
        real = os.path.realpath(d)
        if real in seen:
            continue
        seen.add(real)
        try:
            with os.scandir(d) as it:
                for e in it:
                    if e.is_dir(follow_symlinks=True):
                        if e.name not in exclude:
                            stack.append(e.path)
                    elif e.name.endswith(suffix):
                        n = e.name[: -len(suffix)]
                        if n in wanted:
                            hits[n].append(e.path)
        except (PermissionError, FileNotFoundError):
            continue
    missing = sorted(n for n, p in hits.items() if not p)
    multi = {n: p for n, p in hits.items() if len(p) > 1}
    if missing:
        raise ValueError(
            f"No '*{suffix}' file under {roots} for {len(missing)} sample(s): "
            f"{missing[:20]}{' ...' if len(missing) > 20 else ''}"
        )
    if multi:
        ex = dict(list(multi.items())[:5])
        raise ValueError(f"Several '*{suffix}' files for {len(multi)} sample(s): {ex}")
    return {n: p[0] for n, p in hits.items()}


def chunk_seed(base_seed, chrom, chunk):
    """Deterministic per-chunk seed, identical across outgroup sets."""
    return (int(base_seed) + zlib.crc32(f"{chrom}:{chunk}".encode())) % (2**31 - 1)


def genome_fasta_path(genome):
    """FASTA of one genome in the species tree / Cactus alignment."""
    if genome in FOCAL:
        sg = {v: k for k, v in FOCAL_OF.items()}[genome]
        return rules.subgenome_fasta.output.fa.format(sg=sg)
    return ASSEMBLIES[genome]


def genome_fasta(wildcards):
    return genome_fasta_path(wildcards.genome)


def oset_outgroups(oset, subgenome):
    """Ordered outgroup list (closest first) for one outgroup set and subgenome."""
    return OUTGROUP_SETS[oset][subgenome]


def chrom_chunks(chrom):
    return CHUNKS[chrom]


def outgroup_inputs(wildcards):
    """
    Outgroup base arrays needed for one chromosome in one outgroup set: the
    Cactus-derived array (always) plus one array per read-based outgroup used
    by this set on this chromosome's subgenome.
    """
    sg = SUBGENOME[wildcards.chrom]
    ins = {"cactus": rules.maf_outgroup_bases.output.npz.format(chrom=wildcards.chrom)}
    for og in oset_outgroups(wildcards.oset, sg):
        if og in READ_OUTGROUPS:
            ins[og] = rules.read_outgroup_bases.output.npz.format(
                read_og=og, chrom=wildcards.chrom
            )
    return ins


def panel_bam(wildcards):
    """BAM and index of one panel sample; fails here if they were not found."""
    if PANEL_ERROR:
        raise ValueError(f"Panel inputs needed for callable sites: {PANEL_ERROR}")
    bam = PANEL_BAMS[wildcards.sample]
    return {"bam": bam, "bai": bam_index(bam)}


def panel_samples_checked():
    """Panel samples; fails here if the panel inputs were not found."""
    if PANEL_ERROR:
        raise ValueError(f"Panel inputs needed for callable sites: {PANEL_ERROR}")
    return PANEL_SAMPLES


def panel_depth_beds(wildcards):
    """Per-sample depth BEDs (sample_depth) of every panel sample."""
    if PANEL_ERROR:
        raise ValueError(f"Panel inputs needed for callable sites: {PANEL_ERROR}")
    return [rules.sample_depth.output.bed.format(sample=s) for s in PANEL_SAMPLES]


def optional_panel_file(key):
    """Input function for an optional per-chromosome panel file (null = none)."""

    def f(wildcards):
        pattern = config.get(key)
        return [pattern.format(chrom=wildcards.chrom)] if pattern else []

    return f


def bam_index(bam):
    """Index path of a BAM: <bam>.bai or <stem>.bai, whichever exists."""
    alt = f"{bam[:-4]}.bai"
    return (
        alt
        if not os.path.exists(f"{bam}.bai") and os.path.exists(alt)
        else f"{bam}.bai"
    )


def check_busco_library(lib, lineage, odb):
    """
    A pre-downloaded compleasm library must hold everything `compleasm run`
    would otherwise fetch: file_versions.tsv, the lineage, eukaryota (always
    loaded) and the placement files, each with its .done marker. Made by
    `compleasm download -L <dir> --odb <odb> <lineage>` with internet access.
    """
    need = [
        "file_versions.tsv",
        f"{lineage}_{odb}/hmms",
        f"{lineage}_{odb}/scores_cutoff",
        f"{lineage}_{odb}.done",
        f"eukaryota_{odb}.done",
        "placement_files.done",
    ]
    missing = [n for n in need if not os.path.exists(os.path.join(lib, n))]
    refseq = [f"{lineage}_{odb}/refseq_db.faa.gz", f"{lineage}_{odb}/refseq_db.faa"]
    if not any(os.path.exists(os.path.join(lib, r)) for r in refseq):
        missing.append(f"{lineage}_{odb}/refseq_db.faa(.gz)")
    if missing:
        raise ValueError(
            f"tree.busco_library {lib} lacks {missing}. Build it where the "
            f"internet is reachable with 'compleasm download -L <dir> --odb {odb} "
            f"{lineage}' (compleasm 0.2.10) and copy the whole directory."
        )


def abbreviate_species(organism):
    """'Trifolium fragiferum' -> 'T. fragiferum' (other names unchanged)."""
    parts = organism.split()
    return f"{parts[0][0]}. {' '.join(parts[1:])}" if len(parts) > 1 else organism


def outgroup_roles(sets):
    """
    Genome -> text of its positions in the outgroup sets, e.g.
    'distant o2 (Occ, Pall); progenitor_reads o3 (Occ, Pall)'.
    """
    acc = {}
    for oset, per_sg in sets.items():
        for sg, ogs in per_sg.items():
            for i, og in enumerate(ogs, 1):
                acc.setdefault(og, {}).setdefault((oset, i), []).append(sg)
    return {
        og: "; ".join(f"{o} o{i} ({', '.join(sgs)})" for (o, i), sgs in d.items())
        for og, d in acc.items()
    }


def tree_for(lengths):
    """Rooted reference topology: protein (aa) or 4-fold-site (4fold) lengths."""
    return f"{TREE_DIR}/species_tree_rooted.{lengths}.nwk"


def distances_for(lengths):
    """Patristic distances on tree_for(lengths)."""
    return f"{TREE_DIR}/patristic_distances.{lengths}.tsv"
