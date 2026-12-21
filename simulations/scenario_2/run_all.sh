#!/bin/bash

for k in {1..2}; do
  for j in {1..2}; do
    for i in {1..3}; do
        # echo "Running  dgp_index=$k dimension_index=$j sample_index=$i"
        Rscript ./simulations/scenario_2/02__run_simulations_.R $i $j $k
    done
  done
done
