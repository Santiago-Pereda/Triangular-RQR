This repository contains the following matlab m-files to implement the estimator in "Identification and Estimation of Triangular Models with a Binary Treatment" Pereda-Fernández (2023)

The article can be accessed at https://www.sciencedirect.com/science/article/abs/pii/S0304407622000410

The folder "Matlab files" contains all the functions that are needed to compute the Rotate Quantile Regression estimator for the triangular model. In particular, it includes the estimator with a parametric copula (copularqr0.m and copularqr1.m) and with a Bernstein copula (berncop\_rqr0.m and berncop\_rqr1.m). In addition, it includes all the other necessary files that are used by these functions, including the files needed to estimate the propensity score:

-rqr\_fnm.m

-berncoporder.m

-logit.m

-logit\_lik.m

There is an additional file (example.m) that has a small example to showcase how to implement the estimator.

A more detailed description of the input and output for each function can be found within each file.

