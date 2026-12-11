# Changelog

## Unreleased

- Report the specific setting, vector, bound or matrix update that failed
  validation. Setup rejects bounds reversed by infinity clamping.
  Setup and vector updates reject NaN bounds, and setup consistently rejects
  NaN settings. Invalid vector updates and warm starts leave solver state intact.
- Add a runnable cart MPC example and the sample-only
  `examples/mpc/model.simulate()` API for the trajectory and the warm- and
  cold-start iteration totals on the same states.
- Add a runnable linear soft-margin SVM example and the sample-only
  `examples/svm/model.solve()` API, which returns the classifier fit
  and the dual solver.
