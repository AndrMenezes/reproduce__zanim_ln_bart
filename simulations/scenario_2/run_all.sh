#!/bin/bash

cd "$(dirname "$0")"

for k in {1..2}; do
  for j in {1..2}; do
    for i in {1..3}; do
        echo "Running  dgp_index=$k sample_index=$i dimension_index=$j"
        Rscript ./02__run_simulations.R $i $j $k
    done
  done
done
