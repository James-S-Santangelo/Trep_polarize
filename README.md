## White clover SNP polarization (ancestral alleles with est-sfs)

Snakemake pipeline that infers the ancestral allele of every SNP in the white
clover (*Trifolium repens*) reference panel, as a probability, using outgroup
genomes and [est-sfs](https://sourceforge.net/projects/est-usfs/). Inputs are
the final SNP VCFs and the raw (pre-filter) VCFs of
[clover_ref_panel](https://github.com/James-S-Santangelo/clover_ref_panel), the
mosdepth files and BAMs of
[align_trifolium_reads](https://github.com/James-S-Santangelo/align_trifolium_reads),
and outgroup assemblies. Every outgroup set in the config is run separately,
so the sets can be compared.

### Strategy

1. **Subgenomes as genomes.** The *T. occidentale* and *T. pallescens*
   subgenomes of the panel's reference (`resources/chromosomes.tsv`) become two
   genomes (`TrepOcc`, `TrepPall`). Alignment coordinates are therefore panel
   coordinates, with no liftover, and each subgenome gets its own outgroups.
2. **Species tree of every outgroup assembly**, for choosing outgroups, the
   outgroup-order check and the Cactus guide tree.
   - Assemblies are listed by accession (`assemblies:`) and their FASTAs are
     found through the index_Trep_refs table (`assembly_table`,
     `assembly_fasta`); an assembly outside that table (another genus) is
     given as accession, organism and FASTA path. FASTAs are checked at DAG
     construction.
   - compleasm finds BUSCOs complete and single-copy in every genome
     (single-copy in each subgenome despite the tetraploid genome). Each is
     aligned with MAFFT L-INS-i and trimmed with trimAl `-automated1`, and
     IQ-TREE 3 builds a supermatrix tree from them, with ultrafast bootstrap
     support (`tree.ufboot`). Supports are carried onto the rooted tree by
     bipartition (not through re-rooting, which can move a label to the wrong
     branch); the tree given to Cactus has no labels. On a genome-scale
     supermatrix, UFBoot is usually 100 even where many genes disagree, so it
     says little about gene-tree discordance (incomplete lineage sorting).
   - Gene-tree discordance is measured separately: one IQ-TREE tree per SCO
     (ModelFinder per locus, aBayes support), gene and likelihood site
     concordance factors (gCF, sCF; species-tree topology and model, with
     branch lengths re-estimated because IQ-TREE cannot fix them under
     FreeRate +R models) on the species tree, and wASTRAL (weighted by aBayes and branch
     length) both as its own species-tree search and scoring the
     concatenated topology (quartet frequencies, local PP, coalescent-unit
     branch lengths). All supports are joined onto the rooted tree by
     bipartition (`branch_support.tsv`).
   - The tree is rooted (`tree.root`, or at the midpoint), because Cactus no
     longer accepts polytomies. The server config roots it on *Medicago
     truncatula* (tree only), so the root no longer depends on rate
     constancy; the root edge is drawn on the outgroup's side, and the
     outgroup's long branch is shortened (marked `//`) in the tree plot and
     left off the distance colour scale. Rooting does not affect est-sfs,
     which uses unrooted relationships; it sets the root of the pruned Cactus
     guide tree.
3. **One Cactus alignment** of the two subgenomes and only the assemblies
   that an outgroup set uses (plus `cactus_extra`); every other assembly is
   tree-only. The guide tree is the species tree pruned to those genomes,
   with branch lengths summed over removed nodes. Then one MAF per chromosome
   (`cactus-hal2maf --refGenome <subgenome> --refSequence <chrom>`).
4. **Outgroup bases** at every T. repens position, stored per genome and
   looked up by **name**, never by column position:
   - Assemblies come from the MAF. MAF starts are 0-based and are converted to
     1-based, and minus-strand reference blocks are handled.
   - Soft-masked bases count as bases. Gaps and N count as missing.
   - A genome with several rows in a block is missing for that block, and a
     block where T. repens itself is duplicated is skipped.
   - Every aligned T. repens base is checked against the reference FASTA, so a
     coordinate shift fails the job (`hal2maf.max_ref_mismatch_frac`).
   - Read-based outgroups (the progenitors, from their BAMs on the T. repens
     reference) come from `bcftools mpileup` allele depths on their own
     subgenome's chromosomes. Each sample's base is called when its depth is
     between `read_calls.min_depth` and `max_depth_mult` × that sample's own
     median depth, and one base has ≥ `min_major_frac` of the reads; the
     samples must agree. Heterozygous or disagreeing positions are missing
     and flagged.
5. **Sites given to est-sfs:**
   - **SNPs:** every panel SNP, with AC/AN recomputed from the genotypes.
   - **Monomorphic sites:** every *callable* non-variant position. Callable
     means at least `callable.min_sample_frac` of panel samples have depth
     ≥ `callable.min_depth` (from the mosdepth `--quantize` bins, matching the
     panel's `DP < 5` masking), the position is not inside any raw variant
     record (so sites the panel filtered out are never counted as
     monomorphic), and it passes the optional upper depth bound.

   est-sfs fits outgroup branch rates to whatever sites it gets. Giving it
   SNPs only (as the old version did) inflates the apparent divergence.
6. **est-sfs input**, per outgroup set and per 10-Mb chunk:
   - Each SNP is subsampled without replacement (hypergeometric) from its
     AC of AN called copies to `n_copies` copies, because est-sfs needs the
     same number of copies at every site. SNPs with AN < n are dropped. The
     default n is odd (201), so major and minor counts can't tie.
   - Monomorphic sites get n copies of REF.
   - Outgroups are written in the configured order. est-sfs's model is the
     unrooted tree ((focal, o1), o2), o3, so o1 must be the outgroup that is
     sister to the focal subgenome among those listed; o2 and o3 (or the two
     outgroups of a 2-outgroup set) can be in either order. The order check
     tests exactly this on the species tree.
   - Chunking keeps the true ratio of monomorphic sites to SNPs while
     letting est-sfs run in parallel. Its runtime grows with both the number
     of sites and n (see limits). Each chunk estimates its own rates, and the
     summary shows whether they agree.
   - The seed is written inside the run rule because est-sfs overwrites its
     seed file.
7. **Ancestral calls:** each SNP gets P(REF ancestral) by one of four methods
   (`AA_METHOD`):
   - `p_major`: SNP still polymorphic after subsampling; uses est-sfs's
     P(major allele ancestral), oriented to REF.
   - `node1`: SNP lost to subsampling, with 2–3 outgroups; uses the posterior
     of the internal node between T. repens and outgroup 1, conditioned on
     the two observed alleles.
   - `p_fixed`: SNP lost to subsampling, with 1 outgroup; uses P(fixed allele
     ancestral).
   - `tie`: only possible with even n; no call.

   The call is **AA = REF if P ≥ `p_cutoff` (c), ALT if P ≤ 1 − c, otherwise
   "."**. With c = 0.9, a SNP is polarized only when one allele has at least
   90% posterior probability of being ancestral. A higher c gives fewer but
   more reliable calls. The old version dropped SNPs whose *minor* allele was
   confidently ancestral, and this one keeps them.
8. **Summary** across outgroup sets:
   - Derived-allele frequency spectra of polarized SNPs. An excess at high
     frequency is the signature of misorientation, such as from incomplete
     lineage sorting with a progenitor outgroup.
   - est-sfs's own unfolded SFS.
   - Resolution rates and agreement between sets.
   - Per-chunk rates.
   - Input checks: callable fraction, alignment coverage, reference check.

**Fixed from the previous (notebook) version:**
- Final positions were 0-based (one base off).
- Soft-masked outgroup bases were treated as missing.
- Outgroups were read by column position, with an order that wasn't
  guaranteed.
- `2N − AC` ignored missing genotypes.
- Confidently minor-ancestral SNPs were dropped.
- The est-sfs p-value header and columns were hard-coded.
- `grep {chrom}` matched substrings.
- Notebook and script paths were relative to `rules/`.
- There were `.done` sentinels, and a tree with three taxa (one possible
  topology).

### Outputs (`results_prefix`)

| Path | Contents |
|---|---|
| `ancestral_alleles/{oset}/{chrom}_ancestral.vcf.gz` | Sites-only panel VCF with AC/AN and `INFO/AA` (ancestral base, `.` = unresolved), `INFO/AA_PREF` (P(REF ancestral)), `INFO/AA_METHOD` |
| `ancestral_alleles/{oset}/{chrom}_ancestral.tsv.gz` | Per SNP (tabix-indexed): alleles, AC/AN, subsampled counts, P(major ancestral), P(REF ancestral), method, AA, outgroup bases (set order), read-outgroup polymorphism flag |
| `est_sfs/{oset}/{chrom}/chunk{k}.sfs` | est-sfs unfolded SFS (n + 1 classes) per chunk |
| `est_sfs/{oset}/{chrom}/chunk{k}_rates.tsv`, `_input_stats.tsv` | est-sfs log-likelihood, rates, kappa; sites, dropped SNPs, outgroup missingness |
| `summary/polarization_summary.{pdf,tsv}` | Spectra and resolution per set × subgenome |
| `summary/oset_agreement.tsv`, `est_sfs_rates.tsv`, `input_checks.tsv` | Agreement between sets; all rates; all input checks |
| `species_tree/species_tree.pdf` | Species tree with each genome's role (focal, aligned by Cactus with its positions in the outgroup sets, tree only) and UFBoot/gCF/sCF/local PP on every branch; concordance per branch (gene trees, sites, wASTRAL quartets); wASTRAL species tree; patristic-distance heatmap; outgroup-order check |
| `species_tree/branch_support.tsv` | Per branch of the rooted tree (clade below it): UFBoot, gCF/gDF1/gDF2/gDFP, sCF/sDF1/sDF2, wASTRAL q1–q3, local PP, coalescent units, whether the wASTRAL tree has it |
| `species_tree/locus_trees/`, `concordance/`, `astral/` | Locus trees (as written by IQ-TREE and with aBayes-only labels), IQ-TREE `.cf.stat`/`.cf.branch` files, wASTRAL trees |
| `species_tree/species_tree_rooted.nwk`, `species_tree_rooted_support.nwk`, `outgroup_order_check.tsv`, `patristic_distances.tsv` | Rooted species tree (plain, for Cactus; and with UFBoot labels), outgroup-order check, distances |
| `summary/cactus_qc.{pdf,tsv}` | Alignment QC: guide tree; per-genome coverage of each subgenome; raw divergence from T. repens vs species-tree distance (should rise together); coverage and divergence along every chromosome (`hal2maf.qc_window_bp` windows); reference check |
| `cactus/guide_tree_pruned.nwk`, `cactus/seqfile.txt` | Tree pruned to the Cactus genomes; Cactus seqFile |
| `cactus/alignment.hal`, `cactus/maf/{chrom}.maf.gz` | Whole-genome alignment and per-chromosome MAFs |
| `sites/{chrom}/sites_stats.tsv`, `callable_stats.tsv` | SNPs, callable and monomorphic counts per chromosome |
| `outgroup_bases/{genome or read outgroup}/…_stats.tsv` | Alignment coverage, duplicates, reference check; read-call rates |

To add the annotation to a genotype VCF of the same sites:
`bcftools annotate -a {chrom}_ancestral.vcf.gz -c INFO/AA,INFO/AA_PREF,INFO/AA_METHOD in.vcf.gz`.

### Running (lab server)

```bash
conda env create -f environment.yaml -n trep_polarize
conda activate trep_polarize
cd workflow
./run_snakemake.sh -n                              # dry run
./run_snakemake.sh plot_species_tree              # 1. species tree only
# 2. look at species_tree/species_tree.pdf, set the outgroup sets (these decide
#    which assemblies Cactus aligns), then re-check and re-plot with
#    ./run_snakemake.sh plot_species_tree --forcerun check_outgroup_order
./run_snakemake.sh                                 # 3. everything else, in tmux/screen
```

Step 1 needs only the reference, the outgroup assemblies and the BUSCO
lineage library. With `tree.busco_library` set, compleasm uses that local
copy and never touches the network (its per-run check of the remote file list
is sent to a dead local proxy so it fails at once instead of hanging). Build
the copy where the internet is reachable, with compleasm 0.2.10, and copy the
whole directory to the server:

```bash
compleasm download -L compleasm_odb12 --odb odb12 embryophyta
rsync -a compleasm_odb12/ server:/research/references/busco/compleasm_odb12/
```

This also fetches the `eukaryota` lineage and the placement files, which
`compleasm run` otherwise downloads itself. With `busco_library: null` the
pipeline downloads into `species_tree/busco_lineages/` instead. The panel VCFs, mosdepth files and progenitor BAMs are checked only
by the jobs that use them, so the tree can be built before they exist; a
full run without them stops with a message naming what is missing.

Before the first full run:
- Edit the `EDIT` paths in `config/server.yaml`. These include the assembly
  root in `assembly_fasta`, the progenitor BAMs, the raw-VCF pattern, the
  mosdepth root and, if the panel used one, `callable.max_total_depth`.
- Align the progenitor reads with align_trifolium_reads to UTM_Trep_v1.0
  first.
- `resources/trifolium_assemblies.tsv` is a copy of the index_Trep_refs table
  (Dec 2026); replace it when that pipeline re-queries NCBI.
- The reference needs its `.fai`, and the mosdepth BEDs their `.csi`
  (written by mosdepth).
- Apptainer/Singularity must be on PATH for Cactus. Set
  `apptainer-args: --bind ...` in `workflow/profiles/local/profile.yaml` to
  cover the genome and results paths. Never bind all of `/home`: the Cactus
  image installs `cactus` under `/home/cactus`, and the bind hides it.
- Firewall: allow `conda.anaconda.org`, `quay.io` plus the hosts it serves
  image layers from (check the error of a test
  `apptainer pull docker://quay.io/comparative-genomics-toolkit/cactus:v3.3.0`),
  and `busco-data.ezlab.org` (HTTPS) if compleasm should download the BUSCO
  library itself (`tree.busco_library: null`).
- Without access to quay.io, pull the Cactus image where it is reachable
  (`apptainer pull cactus_v3.3.0.sif docker://quay.io/comparative-genomics-toolkit/cactus:v3.3.0`),
  copy the `.sif` to the server and set `cactus.image` to its path (optional
  key; unset = pull from quay.io). The `.sif` must be under a bound path.

**What reruns** (`rerun-triggers: mtime`): new outgroup sets and new
chromosomes are new targets. Config values are not tracked, so a change
needs `--forcerun`:

| Changed | `--forcerun` |
|---|---|
| `p_cutoff` | `call_ancestral` |
| `est_sfs` (`n_copies`, `model`, `nrandom`, `seed`) | `est_sfs_input` |
| `est_sfs.chunk_size` | `est_sfs_input` (chunk files are renumbered; delete `est_sfs/` first) |
| `callable`, `est_sfs.mono_fraction` | `callable_mask` (or `build_sites` for `variant_pad`/`mono_fraction`) |
| `read_calls` | `read_outgroup_bases` |
| an outgroup set's members or order | delete `est_sfs/{oset}` and `ancestral_alleles/{oset}` |
| an assembly added | nothing: its compleasm output is newer, so the SCO set and everything after it reruns (including Cactus, through the guide tree) |
| an assembly removed | delete `species_tree/` except `species_tree/compleasm/` (the SCO set changes) |
| `tree.lineage`/`odb` | delete `species_tree/` (the SCO set changes) |
| `tree.ufboot`, `iqtree_model`, `iqtree_extra`, `seed` | `iqtree` |
| `tree.locus_model` | `locus_trees` |
| `tree.scfl_quartets` | `concordance_factors` |
| `tree.root` | `root_tree` |
| outgroup sets changing which assemblies Cactus aligns, `cactus_extra` | `write_seqfile` (Cactus reruns) |

### Resources and known limits

- **est-sfs runtime** grows with both site count and n. Measured in the build
  sandbox (2 CPUs, 3 outgroups, Kimura): 200k sites at n = 201 took 354 s; 1M
  sites at n = 201 and 200k sites at n = 1161 did not finish within 900 s.
  The defaults (n = 201, 10-Mb chunks) therefore give one job per chunk
  taking hours, not days. Check `benchmarks/run_est_sfs/` after the first
  chromosome and adjust `chunk_size`, `nrandom` or `runtime_min`. Two
  outgroups run roughly 10× faster than three.
- **Cactus** with about four to six ~0.4–1 Gb plant genomes: allow days and
  hundreds of GB of RAM (`cactus.mem_mb`). An interrupted run restarts from
  its job store when the seqFile is unchanged.
- **Incomplete lineage sorting:** est-sfs assumes no polymorphism shared
  between the focal species and its outgroups. With a progenitor split of
  ~15–28 ka this is violated, and the bias grows with derived-allele
  frequency. The species tree shows the same at deeper splits: T.
  isthmocarpum sits ~1 coalescent unit from the occidentale lineage, and
  even the split from the fragiferum group has 16–21% discordant quartets.
  The server config therefore runs three sets that differ by one factor
  each: `deep` (Tfrag, Tprat) vs `isth` (Tisth, Tfrag) tests whether Tisth
  misorients sites, and `isth` vs `progenitor` (reads, Tisth, Tfrag) shows
  what the progenitor adds. An excess of high-frequency derived alleles in
  one set relative to another, and the `read_outgroup_poly` flag (sites
  where a progenitor's reads look heterozygous or the two samples
  disagree), are the diagnostics. The test data has no shared ancestral
  polymorphism, so it cannot show this bias.
- **Guide tree** branch lengths are amino-acid substitutions per site, which
  are shorter than neutral divergence. Cactus uses them only as a guide.
  Read-based outgroups are not in the tree, so their position is not
  checked (they are expected first).
- **Callable sites** are judged on depth only (no GQ for invariant sites).
  The upper depth bound uses mosdepth bin lower bounds, so it removes only
  positions certain to exceed it. Panel SNPs are all kept, even the ~10%
  outside the callable mask in the test data, because they already passed
  the panel's own filters.
- **Reference bias:** progenitor reads are mapped to the T. repens
  reference, so divergent regions lose coverage and become missing.
- **SNPs lost to subsampling** (rare variants) are polarized from the node
  posterior (`node1`), not from est-sfs's P(major ancestral).

### Testing

`.test/build_test_data.sh` simulates two 200-kb chromosomes (one per
subgenome), 30 samples, two read-based progenitor outgroups (two BAMs each,
at 15× and 40×), stub assemblies with an assembly table, and the truth. It
pre-seeds 30 SCO protein alignments (about 30% of loci swap TrepOcc and
TrepPall) and the per-chromosome Cactus MAFs, because compleasm needs a real
BUSCO library and Cactus needs Apptainer; IQ-TREE (with UFBoot), the locus
trees, concordance factors, wASTRAL, rooting, the order check, both reports
and everything downstream of the MAFs run in the test. The discordant branch
comes out at gCF 73, sCF 69, wASTRAL q1 0.73 (0.83 coalescent units). A
stub *Medicago* assembly given by explicit path roots the tree. The MAFs it writes include
minus-strand blocks, insertions, duplicated rows, duplicated-reference
blocks, soft-masking and absent rows.

```bash
.test/build_test_data.sh            # needs samtools/bcftools/htslib + numpy on PATH
cd workflow
snakemake --configfile ../.test/config_test.yaml --workflow-profile profiles/local --cores 2 \
  --allowed-rules all subgenome_fasta iqtree root_tree locus_trees concordance_factors astral \
    branch_support check_outgroup_order plot_species_tree \
    write_seqfile plot_cactus_qc panel_snps raw_variant_spans callable_mask build_sites \
    maf_outgroup_bases read_outgroup_bases est_sfs_input run_est_sfs call_ancestral \
    concat_ancestral_calls ancestral_vcf summarize
```

Results (Dec 2026, all 58 jobs):

| Outgroup set | Resolved SNPs | Correct among resolved | REF happened to be ancestral |
|---|---|---|---|
| `distant` | 85–89% | 98% | 78–81% |
| `progenitor_reads` | 98–99% | 99.6% | 78–81% |

- Cactus genomes were pruned to the four used by the sets; the
  T. occidentale assembly stayed tree-only.
- Per-sample read depth caps were 37 (15× sample) and 100 (40× sample).
- The alignment matched the reference at every aligned base.
- A MAF shifted by one base fails with 58% mismatches.
- A wrong outgroup order stops the run.
- No monomorphic site fell inside a raw variant span.

`snakefmt --check` and `snakemake --lint` are clean. The species-tree and
Cactus rules have only been dry-run (full DAG: 63 jobs, `--sdm conda`
because the sandbox has no Apptainer), not run on real data.

### Versions (checked December 2026)

| Tool | Version | Notes |
|---|---|---|
| Snakemake | 9.27.2 | Python 3.14 (3.15 blocked: Snakemake needs pandas < 3) |
| Cactus | 3.3.0 (`quay.io/comparative-genomics-toolkit/cactus:v3.3.0`) | Container: bioconda's cactus 3.3.0 lacks taffy, used by `cactus-hal2maf`. `--dupeMode` became `--outType`. Record the image digest after the first pull. |
| est-sfs | 2.04 | Latest. Needs gsl < 2.8, so it has its own env without bcftools. |
| compleasm | 0.2.10 (odb12) | Its tree env is held at Python 3.13 (sepp → pasta has no 3.14 build) |
| IQ-TREE | 3.1.4 | Binary `iqtree3` |
| ASTER (wASTRAL) | 1.25 | wASTRAL v1.25.3.8 |
| MAFFT / trimAl | 7.526 / 1.5.1 | |
| samtools / bcftools / htslib | 1.25 | |
| Python / numpy / pandas | 3.15 / 2.5.5 / 3.1.2 | Script envs |
| R / tidyverse | 4.5.3 / 2.0.0 | R 4.6 blocked: tidyverse 2.0.0 has only r45 builds |

Conda pin files (`workflow/envs/*.linux-64.pin.txt`) fix exact builds.
