#!/usr/bin/env bash
set -euo pipefail

: "${PROCESSOR_CMD:?PROCESSOR_CMD must be set by the test harness}"
: "${CONFIG_FILE:?CONFIG_FILE must be set by the test harness}"

# 2000 pairs of 150 bp: ~650 KiB per segment, in one block (default 10000 reads)
seq=$(printf 'ACGT%.0s' $(seq 1 37))AC
qual=$(printf 'IIII%.0s' $(seq 1 37))II
for mate in 1 2; do
    awk -v s="$seq" -v q="$qual" -v m="$mate" \
        'BEGIN { for (i = 1; i <= 2000; i++) printf "@pair%d/%d\n%s\n+\n%s\n", i, m, s, q }' \
        > "input_read$mate.fq"
done

reader_pid=""
cleanup() {
    [[ -n $reader_pid ]] && kill "$reader_pid" 2>/dev/null || true
    rm -f output_read1.fq output_read2.fq input_read1.fq input_read2.fq pairs.txt
}
trap cleanup EXIT

mkfifo output_read1.fq output_read2.fq

# One record from read1, then the matching one from read2, as aligners do.
(
    exec 3<output_read1.fq 4<output_read2.fq
    while read -r n1 <&3; do
        read -r _ <&3; read -r _ <&3; read -r _ <&3
        read -r n2 <&4; read -r _ <&4; read -r _ <&4; read -r _ <&4
        echo "${n1%/1} ${n2%/2}"
    done > pairs.txt
) &
reader_pid=$!

if ! timeout 60 "$PROCESSOR_CMD" process "$CONFIG_FILE" "$(pwd)"; then
    echo "ERROR: processor failed or deadlocked writing paired named pipes" >&2
    exit 1
fi
wait "$reader_pid"
reader_pid=""

pairs=$(wc -l < pairs.txt)
if [[ $pairs -ne 2000 ]]; then
    echo "ERROR: reader saw $pairs pairs, expected 2000" >&2
    exit 1
fi
if awk '$1 != $2 { bad = 1 } END { exit !bad }' pairs.txt; then
    echo "ERROR: read1 and read2 out of step" >&2
    exit 1
fi
echo "paired lockstep reader test passed"
