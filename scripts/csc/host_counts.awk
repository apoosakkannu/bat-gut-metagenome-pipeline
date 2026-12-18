# Count one sample's bowtie2 SAM stream for host removal and pass every line on unchanged (to samtools fastq).
# Primary records only (flags 0x100 and 0x800 not set), one per read. A read counts for the reference group of its
# primary alignment, from the sequence name prefix of the combined index: bat_nuc__, bat_mt__, human_nuc__,
# human_mt__ (scripts/csc/build_host_index.sh). A pair is host-free when neither read aligns (flags 4 and 8).
# usage: bowtie2 ... | awk -v out=<table> -v q=<min MAPQ> -f host_counts.awk | samtools fastq -f 12 -F 0x900 ...
BEGIN { OFS = "\t"; split("bat_nuc bat_mt human_nuc human_mt", G, " ") }
/^@/ { print; next }
{
  print
  f = $2
  if (int(f / 256) % 2 == 1 || int(f / 2048) % 2 == 1) next
  n++; bases += length($10)
  if (int(f / 4) % 2 == 1) {
    if (int(f / 8) % 2 == 1) { free++; free_bases += length($10) } else mate++
    next
  }
  g = substr($3, 1, index($3, "__") - 1)
  if (!(g in seen)) { seen[g] = 1 }
  c[g]++; if ($5 >= q) cq[g]++
}
END {
  if (n == 0) { print "no reads in the SAM stream" > "/dev/stderr"; exit 1 }
  h = "reads_in\tbases_in"; v = n OFS bases
  for (i = 1; i <= 4; i++) { h = h "\treads_" G[i]; v = v OFS c[G[i]] + 0 }
  for (i = 1; i <= 4; i++) { h = h "\treads_" G[i] "_mapq" q; v = v OFS cq[G[i]] + 0 }
  other = 0; for (g in seen) { ok = 0; for (i = 1; i <= 4; i++) if (g == G[i]) ok = 1; if (!ok) other += c[g] }
  h = h "\treads_unknown_reference\treads_unaligned_mate\treads_hostfree\tbases_hostfree"
  v = v OFS other OFS mate + 0 OFS free + 0 OFS free_bases + 0
  print h > out; print v > out
}
