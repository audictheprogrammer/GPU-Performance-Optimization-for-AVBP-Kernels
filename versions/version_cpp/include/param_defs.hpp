#pragma once

#include <cmath>
#include <limits>

namespace params {
    // File descriptors
    constexpr int LOG_FILE = 22;
    
    // Constants
    constexpr int NO = 0;
    constexpr int STR_LENGTH = 240;
    
    // Solver types
    constexpr int SOLVER_TYPE_NS = 1;
    
    // Maximum values
    constexpr int MAX_BND_PATCH = 200;
    constexpr int MAX_SPEC = 100;
    constexpr int MAX_FIC = 200;
    constexpr int MAX_REAC = 50;
    
    // Numeric constants
    constexpr double ZERO_D = 0.0;
    constexpr float ZERO_F = 0.0f;
    constexpr double ZERO = 0.0;
    constexpr double ONE = 1.0;
    constexpr double TWO = 2.0;
    constexpr double THREE = 3.0;
    constexpr double EPS13 = std::pow(0.1, 13);
    constexpr double EPS20 = std::pow(0.1, 20);
    constexpr double PERCENT = 0.01;
    constexpr double HALF = ONE/TWO;
    constexpr double THIRD = ONE/THREE;
    constexpr double PI = M_PI;

    // Type definitions for precision
    using RealType = double;  // Equivalent to SELECTED_REAL_KIND(15,307)
    using SinglePrecision = float;  // Equivalent to selected_real_kind(6,37)
} 