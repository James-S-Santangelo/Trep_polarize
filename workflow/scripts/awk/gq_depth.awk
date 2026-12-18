# Per-genotype GQ vs depth at panel SNPs, from
#   bcftools query -f '%POS[\t%GQ:%DP:%AD]\n'
# Variables (-v): chrom, min_gq, max_dp (depths above are pooled), sites, calib.
# Writes
#   sites: chrom pos n_samples n_gq_pass       (one row per SNP, with header)
#   calib: chrom class dp n n_gq_pass          (genotypes pooled over SNPs)
# class: ref_only = all reads carry REF (what an invariant site looks like),
# with_alt = at least one ALT read. Genotypes without DP or AD are counted in
# n_samples (as failing, if their GQ is missing) but not in calib.
BEGIN {
    FS = "\t"; OFS = "\t"
    print "chrom", "pos", "n_samples", "n_gq_pass" > sites
}
{
    pass = 0
    for (i = 2; i <= NF; i++) {
        split($i, f, ":")
        ok = (f[1] != "." && f[1] != "" && f[1] + 0 >= min_gq)
        pass += ok
        if (f[2] == "." || f[2] == "" || f[3] == "." || f[3] == "") continue
        na = split(f[3], ad, ",")
        ao = 0
        for (k = 2; k <= na; k++) if (ad[k] != ".") ao += ad[k]
        dp = f[2] + 0
        if (dp > max_dp) dp = max_dp
        cls = (ao == 0) ? "ref_only" : "with_alt"
        n[cls, dp]++
        p[cls, dp] += ok
    }
    print chrom, $1, NF - 1, pass > sites
}
END {
    print "chrom", "class", "dp", "n", "n_gq_pass" > calib
    for (key in n) {
        split(key, kk, SUBSEP)
        print chrom, kk[1], kk[2], n[key], p[key] + 0 > calib
    }
}
