# Reproducible Code for "Bayesian nonparametric models for zero-inflated count-compositional data using ensembles of regression trees"

This repository is associated with the article
["Bayesian nonparametric models for zero-inflated count-compositional data using ensembles of regression trees"](https://arxiv.org/abs/2601.08067) and provides reproducible code for all simulations and the two applications presented in the paper.

The results depends on the R package [`zanicc`](https://github.com/AndrMenezes/zanicc), which implements the novel
ZANIM-BART and ZANIM-LN-BART models proposed in the paper, along with other
related models from the literature such as the multinomial logistic BART and
ZANIDM regression models.

To install the development version of `zanicc`, you can use:
``` r
remotes::install_github("AndrMenezes/zanicc")
```

The repository is organised as follows:

- `simulations`: Code for the simulation studies presented in Section 3, comparing the proposed models with existing methods.
  - `scenario_1`: Counts are generated under different distributional assumptions in a setting with $d = 4$ categories and $n = 400$ observations.
  - `scenario_2`: Counts are generated under ZANIDM and ZANIM-LN assumptions in a more challenging setting, varying the number of categories $d \in \lbrack 20, 40 \rbrack$ and sample sizes $n \in \lbrack 200, 500, 1000 \rbrack$.
  - `scenario_3`: Counts are generated under ZANIDM distribution in a challenging setting to eveluate variable selection using the DART prior, varying the number of covariates $p \in \lbrack 50, 100 \rbrack$ and sample sizes $n \in \lbrack 200, 1000 \rbrack$.

- `pollen`: Code for the pollen-climate data application  presented in Section 4.

- `microbiome`: Code for the human gut microbiome data application presented in Supplementary Material S.5.
