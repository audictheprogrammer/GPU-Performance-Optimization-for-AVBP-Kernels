#include <mpi.h>
#include "../include/ngrad.hpp"
#include "../include/grid.hpp"
#include "../include/param_defs.hpp"

using namespace params;

// Static module variables
static std::vector<std::vector<std::vector<double>>> array_c_nv;
static std::vector<std::vector<std::vector<double>>> grad_array_c;
static int nalloc = 0;
static bool first_call = true;

void ngrad(Grid& grid, int n_eq, int nvert, int nglen,
          const std::vector<int>& ielno, const std::vector<double>& snc,
          const std::vector<double>& array, std::vector<double>& grad_array) {
    
    double t1, t2;
    
    // Gather the array from nodes to cells
    t1 = MPI_Wtime();
    gather_o(nglen, grid.nnode, n_eq, 1, nvert, 0, ielno, array, array_c_nv);
    t2 = MPI_Wtime();
    grid.tgath += t2 - t1;
    
    // Compute gradients
    t1 = MPI_Wtime();
    std::vector<double> volc(nglen);
    grad(grid, nglen, n_eq, nvert, 0, array_c_nv, snc, volc, grad_array_c);
    t2 = MPI_Wtime();
    grid.tgrad += t2 - t1;
    
    // Scale and scatter cell gradients back to nodes
    double scale1 = ONE / nvert;
    t1 = MPI_Wtime();
    scale(0, nglen * n_eq * grid.ndim, grad_array_c, scale1);
    t2 = MPI_Wtime();
    grid.tscal += t2 - t1;
    
    t1 = MPI_Wtime();
    scatter(nglen, grid.nnode, n_eq, grid.ndim, nvert, 1, ielno, grad_array_c, grad_array);
    t2 = MPI_Wtime();
    grid.tscat += t2 - t1;
}

void ngrad_initialize(int neq, int ndim, int nobj, int nel) {
    if (first_call) {
        nalloc = neq;
        
        // Allocate arrays
        array_c_nv.resize(neq);
        for (auto& v1 : array_c_nv) {
            v1.resize(nobj);
            for (auto& v2 : v1) {
                v2.resize(nel);
            }
        }
        
        grad_array_c.resize(neq);
        for (auto& v1 : grad_array_c) {
            v1.resize(ndim);
            for (auto& v2 : v1) {
                v2.resize(nel);
            }
        }
        
        first_call = false;
    }
}

void ngrad_finalize() {
    if (!first_call) {
        nalloc = 0;
        array_c_nv.clear();
        grad_array_c.clear();
        first_call = true;
    }
}

void gather_o(int nglen, int nnode, int n_eq, int ndim, int nvert, int mode,
             const std::vector<int>& ielno, const std::vector<double>& array,
             std::vector<std::vector<std::vector<double>>>& array_c_nv) {
    // Gather tensor values to the vertices of a generalized element
    const int nproduct = n_eq * ndim;
    
    #pragma omp parallel for collapse(2)
    for (int n = 0; n < nglen; ++n) {
        for (int no = 0; no < nvert; ++no) {
            int ipoint = ielno[no * nglen + n] - 1;  // Convert to 0-based indexing
            for (int k = 0; k < nproduct; ++k) {
                array_c_nv[k][no][n] = array[k * nnode + ipoint];
            }
        }
    }
}

void grad(Grid& grid, int nglen, int n_eq, int nvert, int mode,
         const std::vector<std::vector<std::vector<double>>>& array_c_nv,
         const std::vector<double>& snc, std::vector<double>& volc,
         std::vector<std::vector<std::vector<double>>>& grad_array_c) {
    // Calculate element gradients in physical space
    #pragma omp parallel for collapse(2)
    for (int n = 0; n < nglen; ++n) {
        for (int k = 0; k < n_eq; ++k) {
            double sumx = ZERO;
            double sumy = ZERO;
            double sumz = ZERO;
            
            for (int nv = 0; nv < nvert; ++nv) {
                const int idx = (n * nvert + nv) * grid.ndim;
                sumx -= array_c_nv[k][nv][n] * snc[idx];
                sumy -= array_c_nv[k][nv][n] * snc[idx + 1];
                sumz -= array_c_nv[k][nv][n] * snc[idx + 2];
            }
            
            grad_array_c[k][0][n] = THIRD * sumx;
            grad_array_c[k][1][n] = THIRD * sumy;
            grad_array_c[k][2][n] = THIRD * sumz;
        }
    }
}

void scale(int mode, int size, std::vector<std::vector<std::vector<double>>>& array, double factor) {
    // Scale array by a constant factor
    #pragma omp parallel for
    for (int n = 0; n < size; ++n) {
        int k = n / 3;
        int d = n % 3;
        array[k][d][n / (3 * array.size())] *= factor;
    }
}

void scatter(int nglen, int nnode, int n_eq, int ndim, int nvert, int mode,
            const std::vector<int>& ielno,
            const std::vector<std::vector<std::vector<double>>>& array_c,
            std::vector<double>& array) {
    // Scatter and add tensor values from elements to nodes
    const int nproduct = n_eq * ndim;
    
    #pragma omp parallel for collapse(2)
    for (int n = 0; n < nglen; ++n) {
        for (int no = 0; no < nvert; ++no) {
            int ipoint = ielno[no * nglen + n] - 1;  // Convert to 0-based indexing
            for (int k = 0; k < nproduct; ++k) {
                #pragma omp atomic
                array[k * nnode + ipoint] += array_c[k / ndim][k % ndim][n];
            }
        }
    }
}

void cons_tens(int nnode, int n_eq, int ndim,
              const std::vector<double>& volninv,
              std::vector<double>& grad_array_in,
              std::vector<double>& grad_array_out) {
    // Compute conservative tensor
    #pragma omp parallel for collapse(2)
    for (int n = 0; n < nnode; ++n) {
        for (int k = 0; k < n_eq; ++k) {
            const double c = volninv[n];
            const int base_idx = (k * ndim * nnode) + (n * ndim);
            
            grad_array_out[base_idx] = c * grad_array_in[base_idx];
            grad_array_out[base_idx + 1] = c * grad_array_in[base_idx + 1];
            grad_array_out[base_idx + 2] = c * grad_array_in[base_idx + 2];
        }
    }
} 