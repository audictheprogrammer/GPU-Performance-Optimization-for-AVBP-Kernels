#pragma once

#include <vector>
#include "type_defs.hpp"
#include "param_defs.hpp"

class Grid {
public:
    // Grid dimensions and properties
    int nnode;          // Number of nodes
    int ndim;           // Number of dimensions
    int neq;           // Number of equations
    int neqs;          // Number of species equations
    int ngroup;        // Number of groups
    int nvert_max;     // Maximum number of vertices

    // Group information
    std::vector<std::vector<int>> ngbegin;    // Beginning indices for groups [3][ngroup]
    std::vector<int> nglength;                // Length of each group
    std::vector<std::vector<int>> ielno;      // Element-node connectivity

    // Boundary data
    Bnd bnd;

    // Node data
    DataN data_n;

    // Timing variables
    double tgath;      // Gather time
    double tgrad;      // Gradient computation time
    double tscal;      // Scaling time
    double tscat;      // Scatter time

    Grid() : 
        nnode(0), ndim(0), neq(0), neqs(0), ngroup(0), nvert_max(0),
        tgath(0.0), tgrad(0.0), tscal(0.0), tscat(0.0) {
        ngbegin.resize(3);  // 3 dimensions
    }

    ~Grid() = default;
}; 