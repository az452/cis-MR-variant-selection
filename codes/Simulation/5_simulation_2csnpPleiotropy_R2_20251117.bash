#!/bin/bash

cd ~/rds/hpc-work/cisMR_iv/data/simulation/

for i in $(seq 1 1 100)
do
  for j in $(seq 0.1 0.1 0.9)
  do
  ./gcta-1.94.1 --bfile ~/rds/hpc-work/cisMR_iv/data/haptoglobin/snps_in_haptoglobin \
  --keep ~/rds/hpc-work/cisMR_iv/data/simulation/txt_samplelist_COJO_simulation.txt \
  --extract ~/rds/hpc-work/cisMR_iv/data/simulation/txt_snplist_in_haptoglobin_simulation.txt \
  --cojo-file ~/rds/hpc-work/cisMR_iv/data/simulation/cojo2snpPleiotropy/txt_summarystats_cojo_sim_rep${i}.ma \
  --cojo-slct \
  --cojo-p 1e-3 \
  --cojo-collinear ${j} \
  --out ~/rds/hpc-work/cisMR_iv/data/simulation/cojo2snpPleiotropy/sim_cojo_p0.001_rep${i}_collinear${j}
  done
done
