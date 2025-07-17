#pragma once

#include <vector>
#include "param_defs.hpp"

// Data structure for node-based quantities
struct DataN {
    std::vector<std::vector<double>> w;                    // 2D array
    std::vector<std::vector<std::vector<double>>> grad_w;  // 3D array
    std::vector<std::vector<double>> w_spec;              // 2D array
    std::vector<std::vector<std::vector<double>>> grad_w_spec;  // 3D array
    std::vector<double> pressure;                         // 1D array
    std::vector<std::vector<double>> grad_pressure;       // 2D array
    std::vector<double> temperature;                      // 1D array
    std::vector<std::vector<double>> grad_temperature;    // 2D array
    std::vector<double> volninv;                         // 1D array

    // Constructor and destructor are handled automatically by std::vector
    
    // Clear all data
    void clear() {
        w.clear();
        grad_w.clear();
        w_spec.clear();
        grad_w_spec.clear();
        pressure.clear();
        grad_pressure.clear();
        temperature.clear();
        grad_temperature.clear();
        volninv.clear();
    }
};

// Boundary data structure
struct Bnd {
    std::vector<double> snc;  // Surface normal components

    // Clear data
    void clear() {
        snc.clear();
    }
}; 