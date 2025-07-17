#pragma once

#include <vector>
#include "grid.hpp"
#include "param_defs.hpp"

// Forward declarations
class Grid;

// Gradient computation functions
void ngrad(Grid& grid, int n_eq, int nvert, int nglen,
          const std::vector<int>& ielno, const std::vector<double>& snc,
          const std::vector<double>& array, std::vector<double>& grad_array);

void ngrad_initialize(int neq, int ndim, int nobj, int nel);
void ngrad_finalize();

// Helper functions
void gather_o(int nglen, int nnode, int n_eq, int ndim, int nvert, int mode,
             const std::vector<int>& ielno, const std::vector<double>& array,
             std::vector<std::vector<std::vector<double>>>& array_c_nv);

void grad(Grid& grid, int nglen, int n_eq, int nvert, int mode,
         const std::vector<std::vector<std::vector<double>>>& array_c_nv,
         const std::vector<double>& snc, std::vector<double>& volc,
         std::vector<std::vector<std::vector<double>>>& grad_array_c);

void scale(int mode, int size, std::vector<std::vector<std::vector<double>>>& array, double factor);

void scatter(int nglen, int nnode, int n_eq, int ndim, int nvert, int mode,
            const std::vector<int>& ielno,
            const std::vector<std::vector<std::vector<double>>>& array_c,
            std::vector<double>& array);

// Tensor computation
void cons_tens(int nnode, int n_eq, int ndim,
              const std::vector<double>& volninv,
              std::vector<double>& grad_array_in,
              std::vector<double>& grad_array_out); 