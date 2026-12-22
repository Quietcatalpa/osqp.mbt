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
/// Formats the reason for display: `println("\{error}")`.
pub impl Show for QpsError with fn output(self, logger) {
  match self {
    Syntax(line~, message~) | Unsupported(line~, message~) =>
      logger.write_string("line \{line}: \{message}")
    UnknownName(line~, name~) =>
      logger.write_string("line \{line}: unknown name \{name}")
  }
}

///|
/// A QP read from a QPS file.
pub struct QpsProblem {
  /// Problem name from the `NAME` header (empty if omitted).
  name : String
  /// Variable names in order of first appearance in `COLUMNS`.
  var_names : Array[String]
  /// Inequality/equality constraint row names in `ROWS` order (excluding `N` rows).
  con_names : Array[String]
  /// Upper triangle of Q (canonical CSC).
  p : @csc.CscMatrix
  /// Linear objective c.
  q : FixedArray[Double]
  /// Constant term of the objective.
  c0 : Double
  /// Constraint matrix (rows in the order of the ROWS section).
  a : @csc.CscMatrix
  /// Row lower bounds.
  cl : FixedArray[Double]
  /// Row upper bounds.
  cu : FixedArray[Double]
  /// Variable bounds.
  lb : FixedArray[Double]
  /// Variable upper bounds.
  ub : FixedArray[Double]
}

///|
/// Converts the parsed QPS problem to OSQP form `l <= [A; I] x <= u`.
///
/// Returns `(P, q, A, l, u)` with constraint rows first followed by one
/// identity row per variable carrying its bounds (using +/- infinity where
/// unbounded), sharing `self.p` and `self.q`. Add `self.c0` to the solver's
/// reported objective to recover the objective in the QPS file.
///
/// Errors:
/// - Propagates `@csc.CscError::LengthMismatch` from `CscMatrix::vstack` if
///   `self.a` column count differs from `self.var_names.length()`.
///
/// Example:
/// ```mbt check
/// test {
///   let text = "NAME TOY\nROWS\n N obj\n G c1\nCOLUMNS\n x obj 1.0 c1 1.0\nRHS\n rhs c1 2.0 obj -3.0\nQUADOBJ\n x x 2.0\nENDATA"
///   let prob = @qps.parse(text)
///   let (p, q, a, l, _u) = prob.to_osqp()
///   inspect("\{p.n}x\{a.m}", content="1x2")
///   inspect(q[0], content="1")
///   inspect(l[0], content="2")
///   inspect(prob.c0, content="3")
/// }
/// ```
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
