#include <iostream>
#include <chrono>
#include <iomanip>
#include <string>
#include <mpi.h>
#include "../include/type_defs.hpp"
#include "../include/param_defs.hpp"
#include "../include/grid.hpp"
#include "../include/ngrad.hpp"

using namespace std::chrono;
using namespace params;

// Forward declarations
void initialization_test(int n_test);
void initialization(Grid& grid);
void finalization(Grid& grid);
void save_values(const std::string& type_test, int n_params, int n_test,
                double t_w, double t_w_spec, double t_pressure, double t_temperature,
                double t_gather, double t_grad, double t_scale, double t_scatter, double t_cons_tens);

int main() {
    constexpr int NBR_TESTS = 24;
    constexpr int NBR_REPET = 1000;
    
    for (int n_test = 23; n_test <= NBR_TESTS; ++n_test) {
        initialization_test(n_test);
        
        // Initialize timing variables
        double t1 = 0.0, t2 = 0.0, t3 = 0.0, t4 = 0.0;
        double t5 = 0.0, t6 = 0.0, t7 = 0.0, t8 = 0.0;
        double t9 = 0.0, t10 = 0.0;
        
        Grid grid;
        initialization(grid);
        
        for (int n_repet = 1; n_repet <= NBR_REPET; ++n_repet) {
            double t1prec = t1, t2prec = t2, t3prec = t3, t4prec = t4;
            double t5prec = t5, t6prec = t6, t7prec = t7, t8prec = t8;
            double t9prec = t9, t10prec = t10;
            
            t1 = MPI_Wtime();
            
            // Process each group
            for (int kgroup = 0; kgroup < grid.ngroup; ++kgroup) {
                int nvert = grid.nvert_max;
                int ng1 = grid.ngbegin[0][kgroup];
                int ng2 = grid.ngbegin[1][kgroup];
                int ng3 = grid.ngbegin[2][kgroup];
                int nglen = grid.nglength[kgroup];
                
                ngrad(grid, grid.neq, nvert, nglen, 
                      grid.ielno[ng2], grid.bnd.snc[ng3],
                      grid.data_n.w, grid.data_n.grad_w);
            }
            
            t2 = MPI_Wtime();
            t2 += t2prec - t1prec;
            t3 = MPI_Wtime();
            
            // Process species
            for (int kgroup = 0; kgroup < grid.ngroup; ++kgroup) {
                int nvert = grid.nvert_max;
                int ng1 = grid.ngbegin[0][kgroup];
                int ng2 = grid.ngbegin[1][kgroup];
                int ng3 = grid.ngbegin[2][kgroup];
                int nglen = grid.nglength[kgroup];
                
                ngrad(grid, grid.neqs, nvert, nglen,
                      grid.ielno[ng2], grid.bnd.snc[ng3],
                      grid.data_n.w_spec, grid.data_n.grad_w_spec);
            }
            
            t4 = MPI_Wtime();
            t4 += t4prec - t3prec;
            t5 = MPI_Wtime();
            
            // Process pressure
            for (int kgroup = 0; kgroup < grid.ngroup; ++kgroup) {
                int nvert = grid.nvert_max;
                int ng1 = grid.ngbegin[0][kgroup];
                int ng2 = grid.ngbegin[1][kgroup];
                int ng3 = grid.ngbegin[2][kgroup];
                int nglen = grid.nglength[kgroup];
                
                ngrad(grid, 1, nvert, nglen,
                      grid.ielno[ng2], grid.bnd.snc[ng3],
                      grid.data_n.pressure, grid.data_n.grad_pressure);
            }
            
            t6 = MPI_Wtime();
            t6 += t6prec - t5prec;
            t7 = MPI_Wtime();
            
            // Process temperature
            for (int kgroup = 0; kgroup < grid.ngroup; ++kgroup) {
                int nvert = grid.nvert_max;
                int ng1 = grid.ngbegin[0][kgroup];
                int ng2 = grid.ngbegin[1][kgroup];
                int ng3 = grid.ngbegin[2][kgroup];
                int nglen = grid.nglength[kgroup];
                
                ngrad(grid, 1, nvert, nglen,
                      grid.ielno[ng2], grid.bnd.snc[ng3],
                      grid.data_n.temperature, grid.data_n.grad_temperature);
            }
            
            t8 = MPI_Wtime();
            t8 += t8prec - t7prec;
            t9 = MPI_Wtime();
            
            // Process tensors
            cons_tens(grid.nnode, grid.neq, grid.ndim, grid.data_n.volninv,
                     grid.data_n.grad_w, grid.data_n.grad_w);
            cons_tens(grid.nnode, 1, grid.ndim, grid.data_n.volninv,
                     grid.data_n.grad_pressure, grid.data_n.grad_pressure);
            cons_tens(grid.nnode, 1, grid.ndim, grid.data_n.volninv,
                     grid.data_n.grad_temperature, grid.data_n.grad_temperature);
            cons_tens(grid.nnode, grid.neqs, grid.ndim, grid.data_n.volninv,
                     grid.data_n.grad_w_spec, grid.data_n.grad_w_spec);
            
            t10 = MPI_Wtime();
            t10 += t10prec - t9prec;
            
            // Print intermediate results every 10%
            if ((10 * (n_repet - 1)) % NBR_REPET == 0) {
                std::cout << "\n=============================================================\n\n";
                std::cout << "Number of repetitions (summed times): " << n_repet << "\n\n";
                
                std::cout << "ngrad time: " << t8-t7 + t6-t5 + t4-t3 + t2-t1 << "\n";
                std::cout << std::setw(21) << "for w           : " << t2-t1 << "\n";
                std::cout << std::setw(21) << "for w_spec      : " << t4-t3 << "\n";
                std::cout << std::setw(21) << "for pressure    : " << t6-t5 << "\n";
                std::cout << std::setw(21) << "for temperature : " << t8-t7 << "\n";
                std::cout << "cons_tens time: " << t10-t9 << "\n";
                std::cout << "total time: " << t10-t9 + t8-t7 + t6-t5 + t4-t3 + t2-t1 << "\n";
                std::cout << "\n=============================================================\n\n";
            }
        }
        
        finalization(grid);
        
        // Print final results
        std::cout << "\n\n=============================================================\n";
        std::cout << "=============================================================\n\n";
        std::cout << "Number of repetitions (summed times): " << NBR_REPET << "\n\n";
        
        std::cout << "ngrad time: " << t8-t7 + t6-t5 + t4-t3 + t2-t1 << "\n";
        std::cout << std::setw(21) << "for w           : " << t2-t1 << "\n";
        std::cout << std::setw(21) << "for w_spec      : " << t4-t3 << "\n";
        std::cout << std::setw(21) << "for pressure    : " << t6-t5 << "\n";
        std::cout << std::setw(21) << "for temperature : " << t8-t7 << "\n";
        std::cout << "cons_tens time: " << t10-t9 << "\n";
        std::cout << "total time: " << t10-t9 + t8-t7 + t6-t5 + t4-t3 + t2-t1 << "\n";
        std::cout << "\n=============================================================\n";
        std::cout << "=============================================================\n\n";
        
        save_values("sansfusion", 10, n_test, t2-t1, t4-t3, t6-t5, t8-t7,
                   grid.tgath, grid.tgrad, grid.tscal, grid.tscat, t10-t9);
    }
    
    return 0;
} 