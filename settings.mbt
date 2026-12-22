// Solver settings, status codes and constants (OSQP v1.0.0,
// include/public/osqp_api_constants.h and src/util.c, Apache-2.0).
// Defaults are those of the OSQP 1.x Python interface.

///|
/// Magnitude (`1e30`) used for unbounded constraints.
///
/// Use `-@osqp.infty` for an absent lower bound and `@osqp.infty` for an
/// absent upper bound. Values beyond `[-infty, infty]` are clamped at setup
/// and vector updates.
///
/// Example:
/// ```mbt check
/// test {
///   let p = @csc.CscMatrix::diag(1, 2.0)
///   let a = @csc.CscMatrix::diag(1, 1.0)
///   let solver = @osqp.Solver::setup(p, [-2.0], a, [-@osqp.infty], [@osqp.infty])
///   solver.solve()
///   assert_true((solver.solution.x[0] - 1.0).abs() < 1.0e-3)
/// }
/// ```
pub let infty : Double = 1.0e30

///|
let rho_min : Double = 1.0e-6

///|
let rho_max : Double = 1.0e6

///|
let rho_tol : Double = 1.0e-4

///|
let rho_eq_over_rho_ineq : Double = 1.0e3

///|
let min_scaling : Double = 1.0e-4

///|
let max_scaling : Double = 1.0e4

///|
let division_tol : Double = 1.0e-30

///|
let zero_deadzone : Double = 1.0e-15

///|
let polish_not_run : Int32 = 0

///|
let polish_success : Int32 = 1

///|
let polish_rejected : Int32 = -1

///|
let polish_no_active_set : Int32 = 2

///|
let polish_factorization_failed : Int32 = -2

///|
/// When rho is re-estimated during the iterations.
#derive(Debug, Eq)
pub(all) enum AdaptiveRho {
  /// Keep rho fixed.
  Disabled
  /// Every `adaptive_rho_interval` iterations (OSQP's default).
  Iterations
  /// Every interval, but only when the KKT error dropped by
  /// `adaptive_rho_fraction` since the last update.
  KktError
}

///|
/// Solver settings.
///
/// Create with `Settings::new()` and adjust fields before passing `settings~`
/// to `Solver::setup`. Invalid ranges or `NaN` values raise
/// `OsqpError::InvalidSettings` at setup.
pub(all) struct Settings {
  /// ADMM penalty parameter (step size, must be `> 0`).
  mut rho : Double
  /// Regularisation added to the diagonal of `P` (must be `> 0`).
  mut sigma : Double
  /// Number of Ruiz equilibration passes (`0` disables scaling, must be `>= 0`).
  mut scaling : Int32
  /// Rule controlling when `rho` is re-estimated during ADMM.
  mut adaptive_rho : AdaptiveRho
  /// Iterations between `rho` adaptation checks (`0` chooses a default at setup; must be `>= 0`).
  mut adaptive_rho_interval : Int32
  /// A new `rho` is adopted only if it differs by at least this factor (`>= 1`).
  mut adaptive_rho_tolerance : Double
  /// Required relative KKT error reduction for `AdaptiveRho::KktError` (`> 0`).
  mut adaptive_rho_fraction : Double
  /// Maximum number of ADMM iterations (`> 0`).
  mut max_iter : Int32
  /// Absolute termination tolerance (`>= 0`, cannot both be `0` with `eps_rel`).
  mut eps_abs : Double
  /// Relative termination tolerance (`>= 0`, cannot both be `0` with `eps_abs`).
  mut eps_rel : Double
  /// Primal infeasibility tolerance (`> 0`).
  mut eps_prim_inf : Double
  /// Dual infeasibility tolerance (`> 0`).
  mut eps_dual_inf : Double
  /// Over-relaxation parameter strictly in `(0, 2)`.
  mut alpha : Double
  /// Use a separate `rho` for equality, inequality and free constraints.
  mut rho_is_vec : Bool
  /// Evaluate termination criteria on the scaled problem.
  mut scaled_termination : Bool
  /// Check termination every this many iterations (`0` checks only at the end; must be `>= 0`).
  mut check_termination : Int32
  /// Record termination checkpoints in `Info.iteration_history` (default off).
  mut record_history : Bool
  /// Also require a small duality gap to stop.
  mut check_dualgap : Bool
  /// Reuse iterates across `solve()` calls instead of resetting to zero.
  mut warm_starting : Bool
  /// Refine the solution by solving a reduced KKT system on the guessed active set.
  mut polishing : Bool
  /// Setup validates that this is `> 0`; polishing uses `sigma` for regularisation.
  mut delta : Double
  /// Number of iterative refinement steps during polishing (`>= 0`).
  mut polish_refine_iter : Int32
}

///|
/// Returns default solver settings matching the OSQP 1.x Python interface.
///
/// Example:
/// ```mbt check
/// test {
///   let s = @osqp.Settings::new()
///   s.polishing = true
///   s.eps_abs = 1.0e-6
///   s.eps_rel = 1.0e-6
///   inspect(s.max_iter, content="4000")
/// }
/// ```
pub fn Settings::new() -> Settings {
  {
    rho: 0.1,
    sigma: 1.0e-6,
    scaling: 10,
    adaptive_rho: Iterations,
    adaptive_rho_interval: 50,
    adaptive_rho_tolerance: 5.0,
    adaptive_rho_fraction: 0.4,
    max_iter: 4000,
    eps_abs: 1.0e-3,
    eps_rel: 1.0e-3,
    eps_prim_inf: 1.0e-4,
    eps_dual_inf: 1.0e-4,
    alpha: 1.6,
    rho_is_vec: true,
    scaled_termination: false,
    check_termination: 25,
    record_history: false,
    check_dualgap: true,
    warm_starting: true,
    polishing: false,
    delta: 1.0e-6,
    polish_refine_iter: 3,
  }
}

///|
/// Solve outcome stored in `Info.status`.
#derive(Debug, Eq)
pub(all) enum Status {
  /// Solved to the requested tolerances.
  Solved
  /// Solved to relaxed tolerances (e.g., at `max_iter`).
  SolvedInaccurate
  /// Problem is primal infeasible; `Solution.prim_inf_cert` holds a certificate.
  PrimalInfeasible
  /// Primal infeasibility detected at relaxed tolerances.
  PrimalInfeasibleInaccurate
  /// Problem is dual infeasible; `Solution.dual_inf_cert` holds a certificate.
  DualInfeasible
  /// Dual infeasibility detected at relaxed tolerances.
  DualInfeasibleInaccurate
  /// Iteration limit reached without meeting termination tolerances.
  MaxIterReached
  /// Problem is non-convex (KKT factorisation does not have the expected inertia).
  NonConvex
  /// Initial status before `solve()` or after problem data updates.
  Unsolved
}

///|
/// Returns OSQP's human-readable status string for `self`.
///
/// Example:
/// ```mbt check
/// test {
///   inspect(@osqp.Status::Solved.message(), content="solved")
///   inspect(@osqp.Status::PrimalInfeasible.message(), content="primal infeasible")
/// }
/// ```
pub fn Status::message(self : Status) -> String {
  match self {
    Solved => "solved"
    SolvedInaccurate => "solved inaccurate"
    PrimalInfeasible => "primal infeasible"
    PrimalInfeasibleInaccurate => "primal infeasible inaccurate"
    DualInfeasible => "dual infeasible"
    DualInfeasibleInaccurate => "dual infeasible inaccurate"
    MaxIterReached => "maximum iterations reached"
    NonConvex => "problem non convex"
    Unsolved => "unsolved"
  }
}

///|
/// Errors raised during solver setup, warm starting, data/rho updates or solving.
///
/// Setup validates dimensions, upper-triangular `P` storage, bounds and settings;
/// `warm_start`, `update_data_vec`, `update_data_mat` and `update_rho` check
/// their arguments before mutating problem data, and raise `NonConvexProblem`
/// if KKT factorisation fails.
#derive(Debug, Eq)
pub(all) suberror OsqpError {
  /// Inconsistent problem data, such as invalid dimensions, P storage,
  /// bounds or update indices.
  InvalidData(String)
  /// A setting is out of range.
  InvalidSettings(String)
  /// KKT factorisation failed or its factors are invalid.
  NonConvexProblem
}

///|
/// Formats the reason for display: `println("\{error}")`.
pub impl Show for OsqpError with fn output(self, logger) {
  match self {
    InvalidData(message) | InvalidSettings(message) =>
      logger.write_string(message)
    NonConvexProblem =>
      logger.write_string(
        "KKT factorisation failed: the problem seems to be non-convex",
      )
  }
}

///|
fn validate_settings(s : Settings) -> Unit raise OsqpError {
  if s.scaling < 0 {
    raise InvalidSettings("scaling must be >= 0")
  }
  if !(s.rho > 0.0) {
    raise InvalidSettings("rho must be positive")
  }
  if !(s.sigma > 0.0) {
    raise InvalidSettings("sigma must be positive")
  }
  if !(s.alpha > 0.0 && s.alpha < 2.0) {
    raise InvalidSettings("alpha must be in (0, 2)")
  }
  if s.adaptive_rho_interval < 0 {
    raise InvalidSettings("adaptive_rho_interval must be >= 0")
  }
  if !(s.adaptive_rho_fraction > 0.0) {
    raise InvalidSettings("adaptive_rho_fraction must be positive")
  }
  if !(s.adaptive_rho_tolerance >= 1.0) {
    raise InvalidSettings("adaptive_rho_tolerance must be >= 1")
  }
  if s.max_iter <= 0 {
    raise InvalidSettings("max_iter must be positive")
  }
  if !(s.eps_abs >= 0.0) {
    raise InvalidSettings("eps_abs must be >= 0")
  }
  if !(s.eps_rel >= 0.0) {
    raise InvalidSettings("eps_rel must be >= 0")
  }
  if s.eps_abs == 0.0 && s.eps_rel == 0.0 {
    raise InvalidSettings("eps_abs and eps_rel cannot both be zero")
  }
  if !(s.eps_prim_inf > 0.0) {
    raise InvalidSettings("eps_prim_inf must be positive")
  }
  if !(s.eps_dual_inf > 0.0) {
    raise InvalidSettings("eps_dual_inf must be positive")
  }
  if s.check_termination < 0 {
    raise InvalidSettings("check_termination must be >= 0")
  }
  if !(s.delta > 0.0) {
    raise InvalidSettings("delta must be positive")
  }
  if s.polish_refine_iter < 0 {
    raise InvalidSettings("polish_refine_iter must be >= 0")
  }
}
