///|
fn report(simulation : @model.Simulation) -> String {
  let out = StringBuilder()
  out.write_string(
    "step  position (m)  velocity (m/s)  acceleration (m/s^2)  warm iters  cold iters\n",
  )
  for i, step in simulation.steps {
    out.write_string(
      "\{i + 1}  \{step.state.position}  \{step.state.velocity}  \{step.acceleration}  \{step.warm_iterations}  \{step.cold_iterations}\n",
    )
  }
  let final_state = simulation.final_state
  out.write_string(
    "Final state: position=\{final_state.position} m, velocity=\{final_state.velocity} m/s\n",
  )
  out.write_string(
    "Total iterations: warm=\{simulation.warm_iterations}, cold=\{simulation.cold_iterations}, saved=\{simulation.cold_iterations - simulation.warm_iterations}",
  )
  out.to_string()
}
