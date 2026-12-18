# Split an interleaved FASTQ stream (fasterq-dump -Z --split-spot: mate 1 then mate 2 of each spot) into two
# compressed files, so no uncompressed FASTQ ever lands on disk.
# Spot names may end in /1 and /2 (fasterq-dump --split-spot); those suffixes are ignored when pairing.
# Variables: r1, r2 (output files, appended to), threads (pigz), stats (output: pairs, quality symbols in the first
# 10,000 mate-1 reads). Exits non-zero on a broken record, mates with different spot names, or a failed compressor.
BEGIN {
    c1 = "pigz -p " threads " >> " r1
    c2 = "pigz -p " threads " >> " r2
}
{
    h1 = $0
    if ((getline s1) <= 0 || (getline p1) <= 0 || (getline q1) <= 0) { bad = "truncated mate 1 at " h1; exit 1 }
    if ((getline h2) <= 0 || (getline s2) <= 0 || (getline p2) <= 0 || (getline q2) <= 0) { bad = "missing mate 2 for " h1; exit 1 }
    split(h1, a, " "); split(h2, b, " ")
    sub(/\/1$/, "", a[1]); sub(/\/2$/, "", b[1])
    if (substr(h1, 1, 1) != "@" || a[1] != b[1]) { bad = "unpaired records " h1 " / " h2; exit 1 }
    print h1 "\n" s1 "\n" p1 "\n" q1 | c1
    print h2 "\n" s2 "\n" p2 "\n" q2 | c2
    n++
    if (n <= 10000) for (i = 1; i <= length(q1); i++) seen[substr(q1, i, 1)] = 1
}
END {
    if (bad != "") { print bad > "/dev/stderr"; exit 1 }
    if (close(c1) != 0 || close(c2) != 0) { print "pigz failed" > "/dev/stderr"; exit 1 }
    for (k in seen) nq++
    print n "\t" nq > stats
}
