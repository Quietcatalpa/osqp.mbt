// Reader for the QPS format of the Maros-Meszaros convex QP test set: MPS
// (ROWS, COLUMNS, RHS, RANGES, BOUNDS) plus a QUADOBJ section holding one
// triangle of the symmetric Hessian (QMATRIX, both triangles, is accepted
// too). The problem is
//
//   minimize   c0 + c'x + 1/2 x'Qx
//   subject to row bounds on Ax and variable bounds lb <= x <= ub,
//
// where c0 is minus the RHS entry of the objective row (MPS convention).
// Fields are separated by blanks (free MPS), which covers the test set.

///|
/// Problems found while reading a QPS file.
#derive(Debug, Eq)
pub(all) suberror QpsError {
  /// A malformed line, with its 1-based line number.
  Syntax(line~ : Int32, message~ : String)
  /// A row or column name that was never declared.
  UnknownName(line~ : Int32, name~ : String)
  /// Features outside convex continuous QPs (integer or binary bounds).
  Unsupported(line~ : Int32, message~ : String)
}

///|
/// A QP read from a QPS file.
pub struct QpsProblem {
  name : String
  var_names : Array[String]
  con_names : Array[String]
  /// Upper triangle of Q (canonical CSC).
  p : @csc.CscMatrix
  /// Linear objective c.
  q : FixedArray[Double]
  /// Constant term of the objective.
  c0 : Double
  /// Constraint matrix (rows in the order of the ROWS section).
  a : @csc.CscMatrix
  /// Row bounds.
  cl : FixedArray[Double]
  cu : FixedArray[Double]
  /// Variable bounds.
  lb : FixedArray[Double]
  ub : FixedArray[Double]
}

///|
/// The problem in OSQP form `l <= [A; I] x <= u`: constraint rows first, then
/// one row per variable carrying its bounds (infinite where unbounded).
/// Returns `(P, q, A, l, u)`, sharing `self.p` and `self.q`. The objective
/// constant is available separately in `self.c0`.
/// Propagates `CscError::LengthMismatch` from `CscMatrix::vstack` if the
/// constraint matrix column count differs from the number of variables.
pub fn QpsProblem::to_osqp(
  self : QpsProblem,
) -> (
  @csc.CscMatrix,
  FixedArray[Double],
  @csc.CscMatrix,
  FixedArray[Double],
  FixedArray[Double],
) raise {
  let n = self.var_names.length()
  let m = self.con_names.length()
  let a = self.a.vstack(@csc.CscMatrix::diag(n, 1.0))
  let l = FixedArray::makei(m + n, i => {
    if i < m {
      self.cl[i]
    } else {
      self.lb[i - m]
    }
  })
  let u = FixedArray::makei(m + n, i => {
    if i < m {
      self.cu[i]
    } else {
      self.ub[i - m]
    }
  })
  (self.p, self.q, a, l, u)
}
