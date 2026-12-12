# Python verification tools

NumPy 2.2.6 generates the synthetic sample data for the index-tracking,
Lasso and soft-margin SVM examples and the seeded random differential problems.
NumPy is distributed under the BSD 3-Clause license.
[NumPy 2.2.6 license](https://github.com/numpy/numpy/blob/v2.2.6/LICENSE.txt).

SciPy 1.15.3 provides the SLSQP reference optimum for index tracking,
constructs the Lasso, SVM, cart MPC and random differential QP matrices, and provides the
independent SVM primal solution through `trust-constr`.
SciPy is distributed under the BSD 3-Clause license.
[SciPy 1.15.3 license](https://github.com/scipy/scipy/blob/v1.15.3/LICENSE.txt).

The Lasso coordinate descent reference is project-authored under Apache-2.0.
Its soft-thresholding update follows equations (5)–(8) of Friedman, Hastie and Tibshirani
(2010), published under Creative Commons Attribution.
[Article](https://www.jstatsoft.org/article/view/v033i01),
[journal license](https://www.jstatsoft.org/about/submissions#copyrightNotice).
