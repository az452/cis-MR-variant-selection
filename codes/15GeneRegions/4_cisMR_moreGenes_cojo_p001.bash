#!/bin/bash

cd  ~/rds/hpc-work/cisMR_iv/data/pQTLs_examples

genes=("IL2RA" "GRPEL1" "FGG" "SDF2" "CFB" "POFUT1" "C1S" "PLOD2" "CRP" "SAA1" "IL17RA" "GGH" "F2" "GDF15" "LGALS3BP" "SMOC1" "AP2A2" "VWA2")
gene_index=$((SLURM_ARRAY_TASK_ID))
gene=${genes[$gene_index]}


collinear=(0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9)

for i in "${collinear[@]}"
do
    ./gcta-1.94.1 --bfile ~/rds/hpc-work/cisMR_iv/data/pQTLs_examples/${gene}_plink \
    --extract ~/rds/hpc-work/cisMR_iv/data/pQTLs_examples/${gene}.cojosnplist \
    --cojo-file ~/rds/hpc-work/cisMR_iv/data/pQTLs_examples/${gene}.ma \
    --cojo-slct \
    --cojo-p 1e-3 \
    --cojo-collinear ${i} \
    --out ~/rds/hpc-work/cisMR_iv/data/pQTLs_examples/${gene}_p0.001_collinear${i}
done

