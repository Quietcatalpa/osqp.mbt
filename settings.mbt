// Solver settings, status codes and constants (OSQP v1.0.0,
// include/public/osqp_api_constants.h and src/util.c, Apache-2.0).
// Defaults are those of the OSQP 1.x Python interface.

///|
/// Magnitude used for unbounded constraints. Use `-infty` for a missing lower
/// bound and `infty` for a missing upper bound.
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
/// Solver settings. Create with `Settings::new()` and change fields as
/// needed before `Solver::setup`.
pub(all) struct Settings {
  /// ADMM penalty parameter (step size).
  mut rho : Double
  /// Regularisation added to the diagonal of P.
  mut sigma : Double
  /// Number of Ruiz equilibration passes (0 disables scaling).
  mut scaling : Int32
  mut adaptive_rho : AdaptiveRho
  mut adaptive_rho_interval : Int32
  /// A new rho is adopted only if it differs by this factor.
  mut adaptive_rho_tolerance : Double
  mut adaptive_rho_fraction : Double
  mut max_iter : Int32
  mut eps_abs : Double
  mut eps_rel : Double
  mut eps_prim_inf : Double
  mut eps_dual_inf : Double
  /// Relaxation parameter in (0, 2).
  mut alpha : Double
  /// Use a different rho for equality, inequality and free constraints.
  mut rho_is_vec : Bool
  /// Check termination on the scaled problem.
  mut scaled_termination : Bool
  /// Check termination every this many iterations (0 = only at the end).
  mut check_termination : Int32
  /// Record termination checkpoints in `Info.iteration_history` (default off).
  mut record_history : Bool
  /// Also require a small duality gap to stop.
  mut check_dualgap : Bool
  mut warm_starting : Bool
  /// Refine the solution by solving a reduced KKT system at the end.
  mut polishing : Bool
  /// Setup validates that this is positive. Polishing uses `sigma` for
  /// regularisation.
  mut delta : Double
  mut polish_refine_iter : Int32
}

///|
/// Default settings (as in OSQP 1.x).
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
/// Outcome of a solve.
#derive(Debug, Eq)
pub(all) enum Status {
  Solved
  SolvedInaccurate
  PrimalInfeasible
  PrimalInfeasibleInaccurate
  DualInfeasible
  DualInfeasibleInaccurate
  MaxIterReached
  NonConvex
  Unsolved
}

///|
/// OSQP's status string.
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
/// Errors raised during solver setup, warm starting, updates or solving.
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
