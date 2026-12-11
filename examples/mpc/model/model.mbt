///|
/// Position in metres and velocity in metres per second.
pub struct State {
  /// Cart position in metres.
  position : Double
  /// Cart velocity in metres per second.
  velocity : Double
}

///|
/// Measured state and control diagnostics for one closed-loop MPC time step.
pub struct Step {
  /// Measured cart state before applying `acceleration`.
  state : State
  /// Clamped first control input applied to the cart simulation.
  acceleration : Double
  /// Raw first acceleration from the warm-started solver.
  warm_acceleration : Double
  /// Raw first acceleration from the cold-started solver on the same state.
  cold_acceleration : Double
  /// ADMM iterations taken by the warm-started solver.
  warm_iterations : Int32
  /// ADMM iterations taken by the cold-started solver.
  cold_iterations : Int32
}

///|
/// Closed-loop trajectory and warm- vs. cold-start iteration totals on the
/// same measured states.
pub struct Simulation {
  /// Per-step trajectory and iteration comparison.
  steps : Array[Step]
  /// Cart state after applying the final step's acceleration.
  final_state : State
  /// Cumulative ADMM iterations across all warm-started solves.
  warm_iterations : Int32
  /// Cumulative ADMM iterations across all cold-started solves.
  cold_iterations : Int32
}

///|
priv suberror SolveFailed {
  SolveFailed(String)
}

///|
let state_count : Int32 = 2 * (horizon + 1)

///|
let variable_count : Int32 = state_count + horizon

///|
let constraint_count : Int32 = state_count + 2 * horizon

///|
let half_dt_squared : Double = 0.5 * dt * dt

///|
fn constraint_matrix() -> @csc.CscMatrix raise {
  // Columns: (p0, v0, ..., pN, vN, a0, ..., a[N-1]).
  // Rows: initial state, dynamics, predicted velocities, accelerations.
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let values : Array[Double] = []
  let add = (row, col, value) => {
    rows.push(row)
    cols.push(col)
    values.push(value)
  }
  for i in 0..<state_count {
    add(i, i, 1.0)
  }
  for k in 0..<horizon {
    let position = 2 * k
    let velocity = position + 1
    let next_position = position + 2
    let next_velocity = next_position + 1
    let input = state_count + k
    // s[k+1] - F s[k] - B a[k] = 0.
    add(next_position, position, -1.0)
    add(next_position, velocity, -dt)
    add(next_position, input, -half_dt_squared)
    add(next_velocity, velocity, -1.0)
    add(next_velocity, input, -dt)
    add(state_count + k, next_velocity, 1.0)
    add(variable_count + k, input, 1.0)
  }
  @csc.CscMatrix::from_triplets(
    constraint_count, variable_count, rows, cols, values,
  )
}

///|
fn cost_matrix() -> @csc.CscMatrix raise {
  let weights = FixedArray::makei(variable_count, j => {
    if j >= state_count {
      input_weight
    } else if j % 2 == 0 {
      position_weight
    } else {
      velocity_weight
    }
  })
  @csc.CscMatrix::new(
    variable_count,
    variable_count,
    FixedArray::makei(variable_count + 1, j => j),
    FixedArray::makei(variable_count, j => j),
    weights,
  )
}

///|
fn set_initial_state(
  state : State,
  l : FixedArray[Double],
  u : FixedArray[Double],
) -> Unit {
  l[0] = state.position
  u[0] = state.position
  l[1] = state.velocity
  u[1] = state.velocity
}

///|
fn advance(state : State, acceleration : Double) -> State {
  {
    position: state.position +
    dt * state.velocity +
    half_dt_squared * acceleration,
    velocity: state.velocity + dt * acceleration,
  }
}

///|
fn solve_acceleration(
  solver : @osqp.Solver,
  step : Int32,
  mode : String,
) -> Double raise {
  solver.solve()
  guard solver.info.status == Solved else {
    raise SolveFailed(
      "step \{step + 1} (\{mode}): \{solver.info.status.message()}",
    )
  }
  solver.solution.x[state_count]
}

///|
/// Simulates the fixed one-dimensional cart MPC sample for 30 steps, running a
/// warm-started controller and a cold-started comparison on the same state
/// at each step.
///
/// Errors:
/// - Raises `@csc.CscError`, `@osqp.OsqpError`, or an internal `SolveFailed`
///   error if setup, bound update, or any step's solve fails.
///
/// Example:
/// ```mbt check
/// test {
///   let sim = @model.simulate()
///   inspect(sim.steps.length(), content="30")
///   assert_true(sim.warm_iterations < sim.cold_iterations)
/// }
/// ```
pub fn simulate() -> Simulation raise {
  let p = cost_matrix()
  let a = constraint_matrix()
  let q = FixedArray::make(variable_count, 0.0)
  let u = FixedArray::makei(constraint_count, i => {
    if i < state_count {
      0.0
    } else if i < variable_count {
      speed_limit
    } else {
      acceleration_limit
    }
  })
  let l = FixedArray::makei(constraint_count, i => {
    if i < state_count {
      0.0
    } else {
      -u[i]
    }
  })
  let mut state : State = {
    position: initial_position,
    velocity: initial_velocity,
  }
  set_initial_state(state, l, u)
  let settings = @osqp.Settings::new()
  settings.adaptive_rho = Disabled
  settings.rho = rho
  settings.eps_abs = tolerance
  settings.eps_rel = tolerance
  settings.check_termination = check_interval
  let warm = @osqp.Solver::setup(p, q, a, l, u, settings~)
  let cold = @osqp.Solver::setup(p, q, a, l, u, settings~)
  let steps = []
  let mut warm_iterations = 0
  let mut cold_iterations = 0
  for k in 0..<simulation_steps {
    if k > 0 {
      set_initial_state(state, l, u)
      warm.update_data_vec(l~, u~)
      cold.update_data_vec(l~, u~)
    }
    // Warm starting is enabled by default and retains the ADMM iterates.
    cold.cold_start()
    let warm_acceleration = solve_acceleration(warm, k, "warm")
    let cold_acceleration = solve_acceleration(cold, k, "cold")
    // Enforce the actuator limit even when the QP is at its solve tolerance.
    let acceleration = warm_acceleration
      .max(-acceleration_limit)
      .min(acceleration_limit)
    steps.push({
      state,
      acceleration,
      warm_acceleration,
      cold_acceleration,
      warm_iterations: warm.info.iter,
      cold_iterations: cold.info.iter,
    })
    state = advance(state, acceleration)
    warm_iterations += warm.info.iter
    cold_iterations += cold.info.iter
  }
  { steps, final_state: state, warm_iterations, cold_iterations, }
}
