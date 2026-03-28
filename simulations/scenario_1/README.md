## Simulations: Scenario 1

This folder contains the code required to reproduce **Scenario 1** from the
simulation studies.

The scripts `0{j}__sim_{distname}.R` for $j \in \{1,\ldots,4\}$ and `distname` in {`zanim`, `zanidm`, `zanim_ln`, `mult_ln`}, perform the following tasks:
- Simulate the data under the different data generating process (ZANIM, ZANIDM, ZANIM-LN and MLN).
- Run the MCMC scheme of following models: ZANIM-BART, ZANIM-LN-BART, ML-BART, MLN-BART, MLN-GP, DM-reg, ZANIDM-reg,
- Save intermediate performance summaries into to files named `table_summary.rds`.
- Generate figures comparing posterior estimates of compositional and structural zero probabilities across the considered models.
For example, the Figures 1 and 2 in the paper are generated in script `01__sim_zanim.R`

Finally, the script `05__generate_table.R` loads `table_summary.R` files obtained
under the different data generating process and aggregate the results to produce
Table 1 presented in the paper.
