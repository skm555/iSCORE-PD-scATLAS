#!/usr/bin/env bash
set -o pipefail

# Arguments: compressed MatrixMarket file, column-to-donor map, output triplets.
gzip -dc "$1" | awk -v mapfile="$2" '
BEGIN {
    FS = "[ \t]+"
    OFS = "\t"
    while ((getline line < mapfile) > 0) {
        split(line, a, "\t")
        donor[a[1]] = a[2]
    }
    close(mapfile)
}
/^%/ { next }
!dims_seen { dims_seen = 1; next }
($2 in donor) { sums[$1 SUBSEP donor[$2]] += $3 }
END {
    for (key in sums) {
        split(key, a, SUBSEP)
        printf "%s\t%s\t%.0f\n", a[1], a[2], sums[key]
    }
}' > "$3"
