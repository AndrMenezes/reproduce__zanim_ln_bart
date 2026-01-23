# Replication associated to the paper: 

This repository is associated with the article
[“Bayesian nonparametric models for zero-inflated count-compositional data using ensembles of regression trees”](https://arxiv.org/abs/2601.08067), and aims to provide reproducible
codes for the results presenting in the article.

The results depends on the R package [`zanicc`](https://github.com/AndrMenezes/zanicc), which implements the novel
ZANIM-BART and ZANIM-LN-BART models proposed in the article, along with other
related models from the literature such as the multinomial logistic BART and
the ZANIDM regression models.

To install the development version of `zanicc`, you can use:
``` r
remotes::install_github("AndrMenezes/zanicc")
```

In both the simulation studies and the applications, we compared our models with
the ZIDM-reg model proposed by [Koslovsky (2023)](https://academic.oup.com/biometrics/article/79/4/3239/7589504).
We used the corresponding `R` package
[`ZIDM`](https://github.com/mkoslovsky/ZIDM), 
which can be installed from GitHub as follows:

```{r zidm, eval=FALSE}
remotes::install_github("/mkoslovsky/ZIDM")
```

The repository is organised as follows:

- `simulations`:

- `applications`:
