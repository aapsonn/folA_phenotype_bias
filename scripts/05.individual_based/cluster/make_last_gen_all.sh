#!/bin/bash
# Author: Andrei Papkou (aapsonn@gmail.com)
# Genotype counts in the last recorded generation of every population -> last_gen_all.csv
# (used by scripts/03.figures/figS12_kem_endpoint.R).
# Commands as run on the cluster (from the shell history). Run in the folder that contains the
# unpacked condition folders n<N>m<mu>/ (e.g. ~/simul_test on the cluster, or raw_simulations/).
# Last recorded generation: 19,999 for N = 100 and 1,000; 19,995 for N = 10,000 (recorded every 5th generation).

find n100m* -maxdepth 1 -type d |    while read adir;do      echo $adir;      pop_size=$(echo "$adir" | sed -E 's/^n([0-9]+)m.*/\1/');      mut=$(echo "$adir" | sed -E 's/^n[0-9]+m(.*)/\1/');      echo "pop_size = $pop_size";     echo "mut = $mut";     awk -F',' -v OFS=',' -v pop_size="$pop_size"  -v mut="$mut" '$2 == 19999 { print $0, pop_size, mut}' "$adir"/*_haplonum.csv > "$adir/last_gen.csv" ;     done

find n10000m* -maxdepth 1 -type d |    while read adir;do      echo $adir;      pop_size=$(echo "$adir" | sed -E 's/^n([0-9]+)m.*/\1/');      mut=$(echo "$adir" | sed -E 's/^n[0-9]+m(.*)/\1/');      echo "pop_size = $pop_size";     echo "mut = $mut";     cat "$adir"/*_haplonum.csv |grep 19995| awk -F',' -v OFS=',' -v pop_size="$pop_size"  -v mut="$mut" '{ print $0, pop_size, mut}'  > "$adir/last_gen.csv" ;     done

find n1000m* -maxdepth 1 -type d |    while read adir;do      echo $adir;      pop_size=$(echo "$adir" | sed -E 's/^n([0-9]+)m.*/\1/');      mut=$(echo "$adir" | sed -E 's/^n[0-9]+m(.*)/\1/');      echo "pop_size = $pop_size";     echo "mut = $mut";     awk -F',' -v OFS=',' -v pop_size="$pop_size"  -v mut="$mut" '$2 == 19999 { print $0, pop_size, mut}' "$adir"/*_haplonum.csv > "$adir/last_gen.csv" ;     done

echo "simulation_id,gen,start,genotype_ind,count,pop_size,mut" > last_gen_all.csv
cat */last_gen.csv >> last_gen_all.csv
