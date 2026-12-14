# compleasm detected_genes.gff -> GFF Degenotate can read: a gene feature per
# mRNA (ID=gene-<BUSCO>; the mRNA gets Parent=gene-<BUSCO>) and phase 0 on
# CDS lines (compleasm writes "."; miniprot CDS start on a codon boundary,
# and Degenotate reads only the first CDS's phase).
BEGIN { FS = OFS = "\t" }
/^#/ { print; next }
$3 == "mRNA" {
    match($9, /ID=[^;]+/)
    id = substr($9, RSTART + 3, RLENGTH - 3)
    print $1, $2, "gene", $4, $5, $6, $7, $8, "ID=gene-" id
    sub(/;*$/, ";Parent=gene-" id, $9)
    print
    next
}
$3 == "CDS" { $8 = 0 }
{ print }
