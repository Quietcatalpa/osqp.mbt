# Maros-Meszaros QP test problems

HS21, HS35, HS35MOD, HS51, HS52, HS268 and QPTEST are problems from the
Maros-Meszaros convex quadratic programming test set:

> I. Maros, C. Meszaros (1999), "A repository of convex quadratic programming
> problems", *Optimization Methods and Software* 11-12, 671-681.

The files here are copied unmodified from the GTSAM repository
(https://github.com/borglab/gtsam, `examples/Data/`, BSD license), which
distributes them as test data. The optimal objective values below are those
published with the test set and are used by the tests as an independent check
of the QPS reader and the solver.

| problem | n | m | optimal objective |
|---|---|---|---|
| HS21 | 2 | 1 | -9.99599999E+01 |
| HS35 | 3 | 1 | 1.11111111E-01 |
| HS35MOD | 3 | 1 | 2.50000000E-01 |
| HS51 | 5 | 3 | 8.88178420E-16 |
| HS52 | 5 | 3 | 5.32664756E+00 |
| HS268 | 5 | 5 | 5.73107049E-07 |
| QPTEST | 2 | 2 | 4.37187500E+00 |
