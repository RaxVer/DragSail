/*
 * damage_kernel.cuh
 * =================
 * Modular Post-Deployment Sail Tearing & Asymmetric Quadrant Damage Helper
 * for the Coupled 14-DOF H100 CUDA Solver (dgx_cuda_solver.cu).
 *
 * Quadrants in Body Frame (sail aft of CoM at x = -r_cp):
 *   Q0 : +Y_B quadrant
 *   Q1 : -Y_B quadrant
 *   Q2 : +Z_B quadrant
 *   Q3 : -Z_B quadrant
 *
 * When tear_time_sec >= 0.0 and t >= tear_time_sec, each quadrant retains
 * q_intact[q] = clamp(1.0 - quad_tear_frac[q], 0.0, 1.0).
 * Applying q_intact[q] directly inside both aerodynamic and SRP quadrant
 * loops shifts the true Center of Pressure (CoP) off-axis and drives coupled
 * precession, nutation, pinwheel spin-up, and slower orbital decay directly
 * through Euler's rotational equations.
 */

#ifndef DAMAGE_KERNEL_CUH
#define DAMAGE_KERNEL_CUH

#include <math.h>

__device__ __forceinline__ double compute_quad_intact_factors(
    double t, double tear_time_sec, const double quad_tear_frac[4], double q_intact[4])
{
    if (tear_time_sec >= 0.0 && t >= tear_time_sec) {
        double sum = 0.0;
        for (int q = 0; q < 4; ++q) {
            q_intact[q] = fmax(0.0, fmin(1.0, 1.0 - quad_tear_frac[q]));
            sum += q_intact[q];
        }
        return sum;
    }
    q_intact[0] = 1.0;
    q_intact[1] = 1.0;
    q_intact[2] = 1.0;
    q_intact[3] = 1.0;
    return 4.0;
}

#endif // DAMAGE_KERNEL_CUH
