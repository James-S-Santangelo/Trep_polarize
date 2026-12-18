## White clover SNP polarization (ancestral alleles with est-sfs)

Snakemake pipeline that infers the ancestral allele of every SNP in the white
clover (*Trifolium repens*) reference panel, as a probability, using outgroup
genomes and [est-sfs](https://sourceforge.net/projects/est-usfs/). Inputs are
the final SNP VCFs, the normalized pre-filter BCFs and the QC tables of
[clover_ref_panel](https://github.com/James-S-Santangelo/clover_ref_panel), the
panel and progenitor BAMs of
[align_trifolium_reads](https://github.com/James-S-Santangelo/align_trifolium_reads),
and outgroup assemblies. It also writes the panel's callable-sites mask
(`callable/callable_sites.bed.gz`), the denominator for SFS and diversity
statistics. Every outgroup set in the config is run separately,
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
     aligned as protein with MAFFT L-INS-i and trimmed with trimAl
     `-automated1`.
   - **Two data types from the same loci and columns.** Degenotate extracts
     each genome's BUSCO CDS from compleasm's gene coordinates
     (`detected_genes.gff`). A small step first adds the gene features and
     CDS phases Degenotate needs, and restores a codon miniprot leaves out:
     when its alignment does not end at a stop codon, miniprot's translated
     protein (compleasm's marker protein) has one residue more than its CDS
     lines, the translation of the next codon, so the 3' CDS line is extended
     by that codon. (Without this, 817 of 1,326 loci failed on the server,
     683 of them because of Medicago, whose C-termini differ most from the
     BUSCO reference proteins.) A genome's copy is used only if its CDS is
     whole codons, has no internal stop, and translates exactly to its
     aligned protein; a failing copy (in-frame stop, frameshift) is masked
     in that locus (left out of its codon alignment and gene tree, gaps in
     the supermatrices), and a locus with more than `tree.codon_max_masked`
     (default 2) failing copies is dropped (`nt/codon_loci.tsv`).
     `diagnose_codon_loci.py` explains each failing copy. trimAl
     back-translates the untrimmed protein alignment with the CDS (masked
     copies as N codons) and trims it with `-automated1`, which keeps the
     same columns as the protein trimming.
     - **Amino acids (`aa`)**: the concatenated protein tree (IQ-TREE 3,
       ModelFinder, ultrafast bootstrap `tree.ufboot`) is the **reference
       topology** every support is reported on.
     - **Codons (`nt`)**, the headline supports: more informative at
       shallow branches, where proteins carry few informative sites (so
       protein gene trees are noisier). A supermatrix partitioned by codon
       position (ModelFinder per position) gives UFBoot. Codons are also more
       prone to composition and saturation bias, which proteins mostly avoid;
       the two data types agreeing on a branch makes systematic error an
       unlikely explanation for either.
   - Supports are carried onto the rooted tree by bipartition (not through
     re-rooting, which can move a label to the wrong branch); the tree given
     to Cactus has no labels. On a genome-scale supermatrix, UFBoot is
     usually 100 even where many genes disagree, so it says little about
     gene-tree discordance (incomplete lineage sorting).
   - Gene-tree discordance is measured separately for each data type: one
     IQ-TREE tree per locus (ModelFinder, aBayes support), gene and
     likelihood site concordance factors (gCF, sCF) on the reference
     topology (sCF with the data type's own concatenated model, or its
     codon-position scheme; branch lengths re-estimated because IQ-TREE
     cannot fix them under FreeRate +R models), and wASTRAL (weighted by
     aBayes and branch length) both as its own species-tree search and
     scoring the reference topology (quartet frequencies, local PP,
     coalescent-unit branch lengths). `{aa,nt}/branch_support.tsv` also says
     whether each reference branch is in that data type's concatenated tree.
   - **4-fold branch lengths.** Degenotate calls the degeneracy of every CDS
     position. A site is 4-fold when it is the third position of a kept
     codon column and every unmasked genome has a codon there that
     Degenotate calls 4-fold degenerate. IQ-TREE re-estimates the reference topology's branch
     lengths on these sites (fixed topology, ModelFinder). These are close to
     neutral divergence, the scale Cactus's divergence-dependent alignment
     parameters assume; protein branch lengths are several times shorter.
     The codon tree must agree with the reference topology among the Cactus
     genomes, or the run stops (`branch_support`), since the guide tree takes
     its topology from the protein tree.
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
   tree-only. The guide tree is the rooted species tree with 4-fold-site
   branch lengths, pruned to those genomes, with branch lengths summed over
   removed nodes. With `cactus.sensitive: true` (the default) a copy of the
   image's own Cactus config with the divergence classes switched off
   (`<divergences useDefault="1">`) is passed with `--configFile`, so every
   subproblem uses Cactus's most sensitive LASTZ settings, in case the BUSCO
   4-fold lengths still underestimate genome-wide divergence. Slower than
   per-distance settings, more sensitive for the deeper outgroups. Then one MAF per chromosome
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
   - **Monomorphic sites:** every *callable* non-variant position. The
     panel VCFs have no invariant sites, so "callable" reproduces the
     panel's filters from the reads (`rules/sites.smk`):

     | Panel filter (clover_ref_panel) | Callable-site equivalent |
     |---|---|
     | freebayes `--min-mapping-quality 30` | per-sample depth (mosdepth, `--fast-mode`) counts only reads with MAPQ ≥ `callable.min_mapq` |
     | genotype masked when GQ < 20 | a sample is "called" when that depth is ≥ `callable.min_depth`, chosen from the GQ-vs-depth calibration |
     | site missingness ≤ 20% | ≥ (1 − `callable.max_missing`) of panel samples called |
     | site depth ≤ 2 × chromosome median | summed depth ≤ `max_depth_x_median` × its median at panel SNPs (estimated from bin midpoints; the relative bound cancels most of the binning bias) |
     | any record that failed a filter | every base in the REF span of a record of the normalized, unfiltered BCF, plus the positions the panel dropped as duplicate records, is excluded |

     The mask's own missingness is checked against the panel's (GQ ≥ 20 at
     every `calibration_thin`-th raw SNP) in `summary/callable_qc.pdf`.
     Panel SNPs outside the mask are kept for est-sfs by default
     (`callable.snps_outside_mask`); the callable-sites BED never includes
     them, so SFS and diversity counts should be restricted to it.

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
| `species_tree/species_tree.pdf` | Species tree with each genome's role (focal, aligned by Cactus with its positions in the outgroup sets, tree only): codon supports on 4-fold-site branch lengths (the Cactus guide tree), then amino-acid supports on protein lengths (UFBoot/gCF/sCF/local PP on every branch); concordance per branch for both data types (gene trees, sites, wASTRAL quartets); both wASTRAL species trees; 4-fold-site distance heatmap; outgroup-order check |
| `species_tree/{aa,nt}/branch_support.tsv` | Per branch of the reference tree (clade below it), per data type: UFBoot, gCF/gDF1/gDF2/gDFP, sCF/sDF1/sDF2, wASTRAL q1–q3, local PP, coalescent units, whether the data type's concatenated and wASTRAL trees have it |
| `species_tree/{aa,nt}/iqtree/`, `locus_trees/`, `concordance/`, `astral/` | Concatenated tree (codons: also its partition scheme), locus trees (as written by IQ-TREE and with aBayes-only labels), IQ-TREE `.cf.stat`/`.cf.branch` files, wASTRAL trees |
| `species_tree/aa/alignments/`, `nt/alignments/`, `nt/codons.fa`, `nt/codon_loci.tsv` | Trimmed protein and codon alignments per locus; codon supermatrix; why each locus was kept or not as a codon locus |
| `species_tree/cds/{genome}/` | Degenotate: BUSCO CDS and per-position degeneracy |
| `species_tree/fourfold/` | 4-fold site supermatrix, sites per locus, IQ-TREE fit of the 4-fold branch lengths |
| `species_tree/species_tree_rooted.{aa,4fold}.nwk`, `{aa,nt}/species_tree_rooted_support.nwk`, `outgroup_order_check.tsv`, `patristic_distances.{aa,4fold}.tsv` | Rooted reference tree with protein or 4-fold lengths (4fold: for Cactus), with support labels, outgroup-order check, distances |
| `summary/cactus_qc.{pdf,tsv}` | Alignment QC: guide tree; per-genome coverage of each subgenome; raw divergence from T. repens vs species-tree distance (should rise together); coverage and divergence along every chromosome (`hal2maf.qc_window_bp` windows); reference check |
| `cactus/guide_tree_pruned.nwk`, `cactus/seqfile.txt` | Tree pruned to the Cactus genomes; Cactus seqFile |
| `cactus/alignment.hal`, `cactus/maf/{chrom}.maf.gz` | Whole-genome alignment and per-chromosome MAFs |
| `callable/callable_sites.bed.gz` | Callable sites, genome-wide: callable monomorphic positions plus the panel SNPs inside the mask. Use as the denominator for SFS and diversity statistics (π, θ_W), and restrict SNP counts to it |
| `summary/callable_qc.{pdf,tsv}`, `callable_gq_by_depth.tsv` | Callable-site QC: GQ against depth (choice of `min_depth`), mask vs panel missingness at panel SNPs, callable fraction per chromosome and along the genome, summed-depth median vs the panel's |
| `summary/callable_gq_calibration.{pdf,tsv}` | The GQ-against-depth page on its own (`./run_snakemake.sh gq_calibration`) |
| `panel_depth/{sample}.quantized.bed.gz` | Per-sample MAPQ-filtered depth (mosdepth bins); kept so mask settings other than `min_mapq`/`min_depth`/`depth_bins` rerun without them |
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
pipeline downloads into `species_tree/busco_lineages/` instead. The panel VCFs and BAMs and the progenitor BAMs are checked only
by the jobs that use them, so the tree can be built before they exist; a
full run without them stops with a message naming what is missing.

Before the first full run:
- Edit the `EDIT` paths in `config/server.yaml`. These include the assembly
  root in `assembly_fasta`, the progenitor BAMs, the panel VCF/BCF/QC
  patterns and the panel BAM root. Check that the `callable` values match
  the panel's config (`freebayes.min_mapping_quality`, `filters.min_gq`,
  `max_site_missingness`, `max_depth_x_median`).
- Choose `callable.min_depth`: run `./run_snakemake.sh gq_calibration`
  (reads only the panel BCFs) and look at
  `summary/callable_gq_calibration.pdf`. Pick the depth at which genotypes
  reach GQ ≥ 20 (see "Known limits" for which curve). The per-sample depth
  jobs (one mosdepth run per panel sample, ~574) only start after that.
- Align the progenitor reads with align_trifolium_reads to UTM_Trep_v1.0
  first.
- `resources/trifolium_assemblies.tsv` is a copy of the index_Trep_refs table
  (Dec 2026); replace it when that pipeline re-queries NCBI.
- The reference needs its `.fai`, and the panel BAMs their `.bai`.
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
chromosomes are new targets. Config values, code and a rule's list of
inputs are not tracked: after a pipeline update that changes what a rule
reads or does, an existing output is not redone (even if its new inputs do
not exist yet), so `--forcerun` the changed rule or delete its outputs. A
config change also needs `--forcerun`:

| Changed | `--forcerun` |
|---|---|
| `p_cutoff` | `call_ancestral` |
| `est_sfs` (`n_copies`, `model`, `nrandom`, `seed`) | `est_sfs_input` |
| `est_sfs.chunk_size` | `est_sfs_input` (chunk files are renumbered; delete `est_sfs/` first) |
| `callable.min_mapq`, `min_depth`, `depth_bins` | `sample_depth` (every panel sample) |
| `callable.max_missing`, `max_depth_x_median` | `callable_mask` |
| `callable.variant_pad`, `snps_outside_mask`, `est_sfs.mono_fraction` | `build_sites` |
| `callable.min_gq`, `calibration_thin` | `panel_gq_sites` |
| `read_calls` | `read_outgroup_bases` |
| an outgroup set's members or order | delete `est_sfs/{oset}` and `ancestral_alleles/{oset}` |
| an assembly added | nothing: its compleasm output is newer, so the SCO set and everything after it reruns (including Cactus, through the guide tree) |
| an assembly removed | delete `species_tree/` except `species_tree/compleasm/` (the SCO set changes) |
| `tree.lineage`/`odb` | delete `species_tree/` (the SCO set changes) |
| `tree.ufboot`, `iqtree_extra`, `seed` | `iqtree_aa iqtree_nt` |
| `tree.iqtree_model` | `iqtree_aa` (the codon supermatrix always uses ModelFinder per codon position) |
| `tree.locus_model` (used for both data types) | `locus_trees` |
| `tree.codon_max_masked` | `codon_alignments` |
| `tree.scfl_quartets` | `concordance_factors` |
| `tree.root` | `root_tree` |
| outgroup sets changing which assemblies Cactus aligns, `cactus_extra` | `write_seqfile` (Cactus reruns) |
| `cactus.sensitive` | `cactus` (its job store restarts from scratch: the config is part of the restart check) |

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
- **Guide tree** branch lengths are from 4-fold sites of BUSCO genes, which
  are conserved, so they may still underestimate genome-wide divergence;
  `cactus.sensitive` covers that for the alignment parameters. Read-based
  outgroups are not in the tree, so their position is not checked (they
  are expected first).
- **Codon loci**: a genome copy with an in-frame stop or frameshift is
  masked in that locus, so codon gene trees can lack a taxon (gCF and
  wASTRAL handle this). 4-fold sites need a 4-fold codon in every unmasked
  genome, so the distant Medicago root lowers their number.
- **Callable sites** are judged on read depth, not GQ, because freebayes
  wrote no invariant records. Which depth stands in for GQ ≥ 20 is a
  choice: freebayes' GQ uses population priors, so at a truly invariant
  site a hom-REF call reaches GQ 20 with fewer reads than at a SNP. The
  calibration therefore uses raw SNPs, the depth a *variant* there would
  have needed to pass the panel's missingness filter, which is what makes
  the monomorphic and SNP sites comparable. Because the prior depends on
  allele frequency, common variants are expected to need a few more reads
  than rare ones; the calibration pools all SNPs.
- Depth from mosdepth ignores base quality (freebayes used BQ ≥ 20) and
  counts reads with deletions at a site; both are small with modern
  Illumina data, and the missingness check against the panel's own GQ
  calls shows the net effect.
- Summed depth comes from per-sample bins, so the upper bound is
  approximate at its edge; the test data agree with exact per-base depth
  at 99.9% of positions.
- **Reference bias:** progenitor reads are mapped to the T. repens
  reference, so divergent regions lose coverage and become missing.
- **SNPs lost to subsampling** (rare variants) are polarized from the node
  posterior (`node1`), not from est-sfs's P(major ancestral).

### Testing

`.test/build_test_data.sh` simulates two 200-kb chromosomes (one per
subgenome), 30 samples, two read-based progenitor outgroups (two BAMs each,
at 15× and 40×), outgroup assemblies with an assembly table, and the truth.
It also simulates 60 BUSCO-like genes as codon sequences evolved along the
test tree (about 30% of loci swap TrepOcc and TrepPall), placed in every
genome (inside the T. repens chromosomes, kept free of SNPs; as contigs in
the assemblies, including a *Medicago* assembly given by explicit path that
roots the tree), with introns split mid-codon, minus-strand genes, soft-
masking, one locus with a frameshift in one genome and one missing from a
genome, and genes where miniprot's CDS lines stop one codon short of its
protein. compleasm's outputs (`gene_marker.fasta`, `detected_genes.gff`) and
the per-chromosome Cactus MAFs are pre-seeded, because compleasm needs a
real BUSCO library and Cactus needs Apptainer. Everything else of the tree
stage runs: SCO selection, MAFFT and trimAl, Degenotate, codon alignments
and 4-fold sites, both concatenated trees, the 4-fold branch lengths, locus
trees, concordance factors and wASTRAL for both data types, rooting, the
order check and both reports, and everything downstream of the MAFs. The
MAFs include minus-strand blocks, insertions, duplicated rows,
duplicated-reference blocks, soft-masking and absent rows.

```bash
.test/build_test_data.sh            # needs samtools/bcftools/htslib + numpy on PATH
cd workflow
snakemake --configfile ../.test/config_test.yaml --workflow-profile profiles/local --cores 2 \
  --allowed-rules all subgenome_fasta sco_fastas align_scos busco_cds codon_alignments \
    iqtree_aa iqtree_nt fourfold_lengths root_tree locus_trees concordance_factors astral \
    branch_support check_outgroup_order plot_species_tree \
    write_seqfile plot_cactus_qc panel_samples_file sample_depth panel_snps raw_variant_spans \
    panel_gq_sites callable_mask build_sites callable_sites_bed plot_callable_qc \
    maf_outgroup_bases read_outgroup_bases est_sfs_input run_est_sfs call_ancestral \
    concat_ancestral_calls ancestral_vcf summarize
```

Results (Dec 2026, all 109 jobs):

| Outgroup set | Resolved SNPs | Correct among resolved | REF happened to be ancestral |
|---|---|---|---|
| `distant` | 84–88% | 98–99% | 78–81% |
| `progenitor_reads` | 96% | 99.6% | 78–81% |

- Callable sites: the test BAMs have normal, low-depth, low-MAPQ
  (mismapped-homeolog-like) and 3×-depth blocks. The mask kept 78–80% of
  each chromosome. Its missingness part matched `samtools depth -Q 30` on
  all 30 BAMs at every position, and with the summed-depth bound it agreed
  at 99.94% (115 bp at the bound's edge). At the panel's raw SNPs, its
  pass/fail at 20% missingness matched the simulated GQ ≥ 20 calls at
  97.6–99.4%. The BED held no duplicate position, no base of a filtered-out
  record (except panel SNPs inside a filtered indel's span) and no SNP
  outside the mask.
- 59 loci were single-copy everywhere and all 59 became codon loci: the
  frameshifted Tprat copy was masked, and the CDS of the 17 simulated
  miniprot cases (11 Mtrun, 6 TrepOcc, both strands) were extended by their
  missing codon. Recomputing the 4-fold sites independently from the
  simulated CDS (genetic code, not Degenotate) gives the same 2,679 sites,
  base for base; every codon alignment translates to its trimmed protein
  alignment, and the masked copy is absent from its locus alignment.
- The discordant branch (TrepOcc + Tocc) comes out at gCF 78 / 78
  (codons / amino acids), wASTRAL ~1.0 coalescent units for both.

- Cactus genomes were pruned to the four used by the sets; the
  T. occidentale assembly stayed tree-only.
- Per-sample read depth caps were 37 (15× sample) and 100 (40× sample).
- The alignment matched the reference at every aligned base.
- A MAF shifted by one base fails with 58% mismatches.
- A wrong outgroup order stops the run.
- No monomorphic site fell inside a raw variant span or a duplicate position.

`snakefmt --check` and `snakemake --lint` are clean. Cactus and compleasm
have only been dry-run (the sandbox has no Apptainer or BUSCO library);
`cactus_config.py` was tested against a stand-in `cactus` package.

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
| Degenotate | 1.3 | Latest (Feb 2024). Adding it moved the tree env's openjdk from 11 to 27 (used only by sepp, which compleasm calls for automatic lineage placement, not with a fixed lineage); no other tool changed. |
| samtools / bcftools / htslib | 1.25 | |
| mosdepth | 0.3.14 | Latest (Dec 2026); own env (`depth.yaml`), per-sample depth for the callable mask |
| Python / numpy / pandas | 3.15 / 2.5.5 / 3.1.2 | Script envs |
| R / tidyverse | 4.5.3 / 2.0.0 | R 4.6 blocked: tidyverse 2.0.0 has only r45 builds |

Conda pin files (`workflow/envs/*.linux-64.pin.txt`) fix exact builds.
