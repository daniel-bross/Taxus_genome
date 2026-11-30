# ---------------------------------------------------------------------------
# Purpose: Classifies the DNA-seq SNPs of one individual for the ASE
#          analysis: target gene, stratum, role (test/calib), filter flags.
# Author:  Malte Mader
# Input:   six files in THIS order (counted via FNR==1):
#            1 variant_annotation.tsv (DNA-seq step 07, with header)
#            2 exons.bed   (RNA-seq, 0-based half-open, column 4 transcript)
#            3 genes.tsv   (RNA-seq, 1-based inclusive, with header)
#            4 targets.bed (RNA-seq, 0-based half-open, column 4 gene)
#            5 nested_genes.tsv (step 01, 1-based incl. pad, with header)
#            6 bcftools query stream: contig pos ref alt gt dp ad gq,
#              sorted by position (records of one position are adjacent)
#          Variables (-v): min_gq min_dp min_ad ab_min ab_max logfile dna_id
# Output:  stdout = site rows (21 columns, no header; the header is written
#          by sites.sh); logfile = filter-log rows "dna_id criterion n"
# Steps:   1. load files 1-5 into arrays (paralog flag, exons, gene spans,
#             target regions, nested genes)
#          2. buffer the genotype stream per position (contig:pos); process
#             the buffer on a change of position and at the end: more than
#             one record (multiallelic site split by "norm -m -any") ->
#             position discarded for this individual, n_multiallelic_pos++
#             (the genotype is not reconstructed: a 0/0 on a partial record
#             is no homozygosity of the position);
#             exactly one record -> classify: missing GT -> discarded;
#             target gene via the target region; stratum nested_gene > exon >
#             intron > flank; filter flags; het -> role test, hom -> role
#             calib (pass=1 only)
#          3. END: write the filter-log counters to logfile (16 criteria)
# Tools:   awk
# Modules: none (called from sites.sh)
# Usage:   awk -f sites_classify.awk -v ... anno exons genes targets nested query
# ---------------------------------------------------------------------------
BEGIN { FS = "\t"; OFS = "\t"; fileno = 0; buf_n = 0; buf_key = "" }
FNR == 1 { fileno++ }

# 1 Annotation: key contig:pos:ref:alt -> paralog flag (SNPs only)
fileno == 1 { if (FNR == 1) next; if ($2 != "snps") next; par[$3 ":" $4 ":" $5 ":" $6] = $11; next }
# 2 Exons per gene (gene = transcript without ".t<n>")
fileno == 2 { g = $4; sub(/\.t[0-9]+$/, "", g); ne[g]++; es[g, ne[g]] = $2; ee[g, ne[g]] = $3; next }
# 3 Gene spans
fileno == 3 { if (FNR == 1) next; gs[$1] = $3; ge[$1] = $4; next }
# 4 Target regions
fileno == 4 { nt++; tc[nt] = $1; ts[nt] = $2; te[nt] = $3; tg[nt] = $4; next }
# 5 Nested gene models (already extended by NESTED_PAD)
fileno == 5 { if (FNR == 1) next; nn[$1]++; ns[$1, nn[$1]] = $3; nne[$1, nn[$1]] = $4; next }

# 6 Genotypes of the individual: buffer per position, process on change
fileno == 6 {
  n_rows++
  key = $1 ":" $2
  if (key != buf_key) { flush(); buf_key = key }
  buf_n++; buf[buf_n] = $0
  next
}

# Process the buffer of one position: >1 record -> discard and count
function flush() {
  if (buf_n == 0) return
  if (buf_n > 1) n_multi++
  else classify(buf[1])
  buf_n = 0
}

function classify(line,   f, contig, pos, ref, alt, gt, dp, ad, gq, gene, i, stratum, k,
                          paralog, has_anno, a, adr, ada, f_gq, f_dp, f_par, f_ad, ab, f_ab, pass, absent) {
  split(line, f, "\t")
  contig = f[1]; pos = f[2] + 0; ref = f[3]; alt = f[4]; gt = f[5]; dp = f[6]; ad = f[7]; gq = f[8]
  if (gt == "./." || gt == ".|." || gt == ".") { n_missing++; return }   # missing is NOT 0/0

  # Target gene via the target region. First of two BED comparisons (targets,
  # exons): BED is 0-based half-open, VCF 1-based -> hit if start < pos <= end.
  gene = ""
  for (i = 1; i <= nt; i++) if (tc[i] == contig && ts[i] < pos && pos <= te[i]) { gene = tg[i]; break }
  if (gene == "") { n_outside++; return }

  # Stratum: nested_gene > exon > intron > flank
  stratum = "flank"
  if ((gene in gs) && gs[gene] <= pos && pos <= ge[gene]) stratum = "intron"
  # Second BED comparison (exons): 0-based half-open vs 1-based -> start < pos <= end.
  for (i = 1; i <= ne[gene]; i++) if (es[gene, i] < pos && pos <= ee[gene, i]) { stratum = "exon"; break }
  for (i = 1; i <= nn[gene]; i++) if (ns[gene, i] <= pos && pos <= nne[gene, i]) { stratum = "nested_gene"; break }

  k = contig ":" pos ":" ref ":" alt
  if (k in par) { paralog = par[k]; has_anno = 1 } else { paralog = "NA"; has_anno = 0; n_no_anno++ }
  split(ad, a, ","); adr = (a[1] == "." ? 0 : a[1] + 0); ada = (a[2] == "." ? 0 : a[2] + 0)
  if (dp == ".") dp = 0; if (gq == ".") gq = 0
  f_gq = (gq + 0 >= min_gq) ? 1 : 0
  f_dp = (dp + 0 >= min_dp) ? 1 : 0
  f_par = (has_anno && paralog == "0") ? 1 : 0

  if (gt == "0/1" || gt == "1/0" || gt == "0|1" || gt == "1|0") {
    n_het++
    f_ad = (adr >= min_ad && ada >= min_ad) ? 1 : 0
    ab = (adr + ada > 0) ? ada / (adr + ada) : -1
    f_ab = (ab >= 0 && ab >= ab_min && ab <= ab_max) ? 1 : 0
    pass = (f_gq && f_dp && f_ad && f_ab && f_par) ? 1 : 0
    if (!f_gq) n_fail_gq++; if (!f_dp) n_fail_dp++; if (!f_ad) n_fail_ad++
    if (!f_ab) n_fail_ab++
    # a missing annotation is counted only in n_no_annotation, not here
    if (!f_par && has_anno) n_fail_par++
    if (pass) n_test_pass++
    print gene, contig, pos, ref, alt, "test", gt, dp, adr, ada, gq, (ab < 0 ? "NA" : sprintf("%.3f", ab)),
          paralog, stratum, f_gq, f_dp, f_ad, f_ab, f_par, pass, "NA"
  } else if (gt == "0/0" || gt == "0|0" || gt == "1/1" || gt == "1|1") {
    n_hom++
    absent = (gt == "0/0" || gt == "0|0") ? alt : ref
    pass = (f_gq && f_dp && f_par) ? 1 : 0
    if (pass) n_calib_pass++
    # calib rows with pass=0 are not written; sites.sh additionally keeps
    # only positions at which another individual is test/pass=1
    if (pass) print gene, contig, pos, ref, alt, "calib", gt, dp, adr, ada, gq, "NA",
                    paralog, stratum, f_gq, f_dp, "NA", "NA", f_par, pass, absent
  } else { n_other++ }
}
END {
  flush()
  # ">>" instead of ">": sites.sh calls this program once per individual in
  # a separate awk process; ">" would truncate the log on the first open and
  # keep only the last individual. sites.sh writes the header.
  printf "%s\tn_rows\t%d\n%s\tn_missing_gt\t%d\n%s\tn_other_gt\t%d\n%s\tn_outside_target\t%d\n%s\tn_multiallelic_pos\t%d\n%s\tn_no_annotation\t%d\n",
         dna_id, n_rows, dna_id, n_missing, dna_id, n_other, dna_id, n_outside, dna_id, n_multi, dna_id, n_no_anno >> logfile
  printf "%s\tn_het\t%d\n%s\tn_het_fail_gq\t%d\n%s\tn_het_fail_dp\t%d\n%s\tn_het_fail_ad\t%d\n%s\tn_het_fail_ab\t%d\n%s\tn_het_fail_paralog\t%d\n%s\tn_test_pass\t%d\n",
         dna_id, n_het, dna_id, n_fail_gq, dna_id, n_fail_dp, dna_id, n_fail_ad, dna_id, n_fail_ab, dna_id, n_fail_par, dna_id, n_test_pass >> logfile
  printf "%s\tn_hom\t%d\n%s\tn_calib_pass_filters\t%d\n", dna_id, n_hom, dna_id, n_calib_pass >> logfile
}
