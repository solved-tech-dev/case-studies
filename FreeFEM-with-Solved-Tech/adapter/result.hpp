#pragma once

// Shared layout between ffbench.so and gpu.so. All timings are in seconds.
struct Row {
  double analysis, setup, solve;
  int it, route, fallback, converged;
  double full_setup;
  int build_calls, apply_calls;
};
