#!/bin/sh
# Clean-copy test: build both implementations, run census + alt at 10^10,
# diff their full outputs, verify the shipped 10^11 log.
set -e
cd "$(dirname "$0")"
gcc -O3 -march=native -Wall -o census census.c -lm
gcc -O3 -march=native -Wall -o alt_census alt_census.c -lm
nice -n 10 ./census 10000000000 > /tmp/census_1e10.txt
nice -n 10 ./alt_census 10000000000 > /tmp/alt_census_1e10.txt
diff /tmp/census_1e10.txt /tmp/alt_census_1e10.txt
echo "census == alt_census at 1e10"
tail -9 /tmp/census_1e10.txt
python3 verify.py logs/census_1e11.txt | tail -1
echo "RUN.SH OK"
