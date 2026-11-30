# ---------------------------------------------------------------------------
# Purpose: Classifies the DNA-seq SNPs of one individual for the allele-
#          fraction table: target gene, gene role, stratum, role
#          (test/calib), allele frequency. Unlike sites_classify.awk of the
#          ASE pipeline there is NO filter on GQ/DP/AD/AB - the table holds
#          all SNPs.
# Author:  Malte Mader
# Input:   four files in THIS order (counted via FNR==1), then the data
#          stream:
#            1 exons.bed   (RNA-seq, 0-based half-open, column 4 transcript)
#            2 genes.tsv   (RNA-seq, 1-based inclusive, with header)
#            3 targets.bed (RNA-seq, 0-based half-open, column 4 gene)
#            4 nested_genes.tsv (ASE step 01, 1-based incl. NESTED_PAD,
#              with header)
#            5 bcftools query stream: contig pos ref alt gt dp ad gq,
#              sorted by position (records of one position are adjacent)
#          Variables (-v): dna_id rna_id sex role_map logfile
#          role_map = "gene=role;gene=role;..." (semicolon separated)
# Output:  stdout = 20 columns without header:
#            datatype dna_id rna_id sex gene gene_role stratum role dupmode
#            contig pos ref alt gt dp ad_ref ad_alt ad_other n_use af
#          logfile = rows "DNA <criterion> <n>" (appended, see END)
# Steps:   1. load files 1-4 into arrays (exons, gene spans, target regions,
#             nested gene models)
#          2. buffer the genotype stream per position (contig:pos); process
#             the buffer on a change of position and at the end. More than
#             one record per position = multiallelic site split by
#             "bcftools norm -m -any" -> position discarded for this
#             individual (the genotype is not reconstructed: a 0/0 on a
#             partial record is no homozygosity of the position). Exactly
#             one record -> classify().
#          3. classify() counts every input row in EXACTLY ONE final
#             counter, in this order: missing genotype -> outside every
#             target region -> stratum nested_gene -> unusable genotype ->
#             kept. Hence
#               n_rows = n_missing_gt + n_outside_target + n_nested_gene
#                        + n_other_gt + n_multiallelic_rows + n_kept
#             and af_table.sh checks exactly this equation.
#          4. END: append the filter-log counters.
# Tools:   awk
# Modules: none (called from af_table.sh)
# Usage:   awk -f af_classify.awk -v dna_id=TXBAC_7_1 -v rna_id=BK_34 \
#              -v sex=male -v role_map="g34939=AGL11;..." -v logfile=... \
#              exons.bed genes.tsv targets.bed nested_genes.tsv query.tsv
#          The fifth input must be a FILE, not "-" (stdin): the inputs are
#          assigned via FNR==1, and an empty stdin stream would never set
#          fileno to 5. af_table.sh therefore writes the query stream to a
#          file first.
# ---------------------------------------------------------------------------
BEGIN {
  FS = "\t"; OFS = "\t"; fileno = 0; buf_n = 0; buf_key = ""
  # Gene roles from role_map; role names contain blanks ("MADS-23 (a)"),
  # hence the semicolon as separator and a split only at the FIRST "=".
  nrm = split(role_map, rm, ";")
  for (i = 1; i <= nrm; i++) {
    if (rm[i] == "") continue
    p = index(rm[i], "=")
    if (p > 0) grole[substr(rm[i], 1, p - 1)] = substr(rm[i], p + 1)
  }
}
FNR == 1 { fileno++ }

# 1 Exons per gene (gene = transcript without ".t<n>")
fileno == 1 { g = $4; sub(/\.t[0-9]+$/, "", g); ne[g]++; es[g, ne[g]] = $2; ee[g, ne[g]] = $3; next }
# 2 Gene spans (1-based inclusive)
fileno == 2 { if (FNR == 1) next; gs[$1] = $3; ge[$1] = $4; next }
# 3 Target regions (0-based half-open)
fileno == 3 { nt++; tc[nt] = $1; ts[nt] = $2; te[nt] = $3; tg[nt] = $4; next }
# 4 Nested gene models (1-based, NESTED_PAD already included)
fileno == 4 { if (FNR == 1) next; nn[$1]++; ns[$1, nn[$1]] = $3; nne[$1, nn[$1]] = $4; next }

# 5 Genotypes of the individual: buffer per position, process on change
fileno == 5 {
  n_rows++
  key = $1 ":" $2
  if (key != buf_key) { flush(); buf_key = key }
  buf_n++; buf[buf_n] = $0
  next
}

# Process the buffer of one position: >1 record -> discard the position.
# n_multi counts positions, n_multi_rows the rows discarded with them; only
# the latter enters the row balance.
function flush() {
  if (buf_n == 0) return
  if (buf_n > 1) { n_multi++; n_multi_rows += buf_n }
  else classify(buf[1])
  buf_n = 0
}

function classify(line,   f, contig, pos, ref, alt, gt, dp, ad, gene, grl, i, stratum,
                          a, na_, adr, ada, ado, nuse, af, role) {
  split(line, f, "\t")
  contig = f[1]; pos = f[2] + 0; ref = f[3]; alt = f[4]; gt = f[5]; dp = f[6]; ad = f[7]
  # Field 8 (GQ) is deliberately not used: this table does not filter on
  # genotype quality. It is only queried so that the query expression stays
  # identical to the one of the ASE pipeline.

  # "./." is NOT "0/0": a missing genotype is no homozygosity but a missing
  # observation. Every notation containing a dot is discarded.
  if (gt ~ /\./) { n_missing++; return }

  # Target gene via the target region. First of two comparisons of a 0-based
  # BED with a 1-based VCF position: targets.bed is half-open [start, end),
  # the VCF position is 1-based -> hit if start < pos <= end.
  gene = ""
  for (i = 1; i <= nt; i++) if (tc[i] == contig && ts[i] < pos && pos <= te[i]) { gene = tg[i]; break }
  if (gene == "") { n_outside++; return }

  # Stratum, the first hit in this order wins:
  # nested_gene > exon > intron > flank (identical to sites_classify.awk).
  stratum = "flank"
  # genes.tsv is 1-based inclusive like the VCF position -> start <= pos <= end.
  if ((gene in gs) && gs[gene] <= pos && pos <= ge[gene]) stratum = "intron"
  # Second comparison of a 0-based BED with a 1-based position (exons.bed,
  # half-open) -> hit if start < pos <= end.
  for (i = 1; i <= ne[gene]; i++) if (es[gene, i] < pos && pos <= ee[gene, i]) { stratum = "exon"; break }
  # nested_genes.tsv is 1-based inclusive (from the GTF, pad included)
  # -> start <= pos <= end.
  for (i = 1; i <= nn[gene]; i++) if (ns[gene, i] <= pos && pos <= nne[gene, i]) { stratum = "nested_gene"; break }
  if (stratum == "nested_gene") { n_nested++; return }   # does not belong to the target gene

  if (gt == "0/1" || gt == "1/0" || gt == "0|1" || gt == "1|0") role = "test"
  else if (gt == "0/0" || gt == "0|0" || gt == "1/1" || gt == "1|1") role = "calib"
  else { n_other++; return }   # e.g. 1/2 - cannot occur after the multiallelic filter

  # split() returns the number of fields; length(array) would be a gawk
  # extension and is not reliable in mawk.
  na_ = split(ad, a, ",")
  adr = (a[1] == "." || a[1] == "") ? 0 : a[1] + 0
  ada = (na_ < 2 || a[2] == "." || a[2] == "") ? 0 : a[2] + 0
  ado = 0
  for (i = 3; i <= na_; i++) if (a[i] != "." && a[i] != "") ado += a[i] + 0
  if (dp == ".") dp = 0
  # The denominator is ad_ref + ad_alt, NOT dp: ad_other (third and further
  # alleles) is not included.
  nuse = adr + ada
  af = (nuse > 0) ? sprintf("%.6f", ada / nuse) : "NA"
  if (nuse == 0) n_af_undef++

  n_kept++
  n_stratum[stratum]++
  n_role[role]++
  grl = (gene in grole) ? grole[gene] : "NA"
  print "DNA", dna_id, rna_id, sex, gene, grl, stratum, role, "NA",
        contig, pos, ref, alt, gt, dp, adr, ada, ado, nuse, af
}
END {
  flush()
  # ">>" instead of ">": af_table.sh calls this program once per individual
  # in a separate awk process; ">" would truncate the log on the first open.
  # af_table.sh sums the counters over the individuals.
  printf "DNA\tn_rows\t%d\n", n_rows >> logfile
  printf "DNA\tn_missing_gt\t%d\n", n_missing >> logfile
  printf "DNA\tn_outside_target\t%d\n", n_outside >> logfile
  printf "DNA\tn_nested_gene\t%d\n", n_nested >> logfile
  printf "DNA\tn_other_gt\t%d\n", n_other >> logfile
  printf "DNA\tn_multiallelic_pos\t%d\n", n_multi >> logfile
  printf "DNA\tn_multiallelic_rows\t%d\n", n_multi_rows >> logfile
  printf "DNA\tn_kept\t%d\n", n_kept >> logfile
  printf "DNA\tn_af_undefined\t%d\n", n_af_undef >> logfile
  printf "DNA\tn_stratum_exon\t%d\n", n_stratum["exon"] >> logfile
  printf "DNA\tn_stratum_flank\t%d\n", n_stratum["flank"] >> logfile
  printf "DNA\tn_stratum_intron\t%d\n", n_stratum["intron"] >> logfile
  printf "DNA\tn_role_test\t%d\n", n_role["test"] >> logfile
  printf "DNA\tn_role_calib\t%d\n", n_role["calib"] >> logfile
}
