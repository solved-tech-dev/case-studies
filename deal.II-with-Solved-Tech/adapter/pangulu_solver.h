// SPDX-License-Identifier: LGPL-2.1-or-later
#pragma once

#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/vector.h>

namespace solved_tech
{
  // Solve the assembled real, serial system on CUDA device 0. The caller
  // distributes finite-element constraints after the residual has been checked.
  void solve(const dealii::SparseMatrix<double> &matrix,
             const dealii::Vector<double> &rhs,
             dealii::Vector<double> &solution);
}
