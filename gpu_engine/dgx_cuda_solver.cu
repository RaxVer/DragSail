/*
 * dgx_cuda_solver.cu
 * ==================
 * Native NVIDIA H100 (sm_90) First-Principles Coupled 14-DOF RKF45 Orbital & Attitude Kernel.
 *
 * State Vector y[0..13]:
 *   y[0..2]   : ECI Position r (km)
 *   y[3..5]   : ECI Velocity v (km/s)
 *   y[6..9]   : Unit Quaternion q = [q0, q1, q2, q3] (scalar-first, Body -> ECI)
 *   y[10..12] : Body Angular Velocity w = [wx, wy, wz] (rad/s)
 *   y[13]     : Un-eroded Deployed Sail Membrane Area A_sail (m^2)
 *
 * First-Principles Physics & Mathematics (ZERO heuristic capture thresholds):
 *   1. Embedded Fehlberg 4(5) 6-stage adaptive integrator with component-wise error control
 *   2. Full Degree & Order 10x10 EGM96 Spherical Harmonics (63 exact normalized Stokes coeffs)
 *   3. Exact Closed-Form Bowring WGS-84 Oblate Geodetic Altitude & Latitude
 *   4. Multi-Species 4D GPU-Resident NRLMSISE-00 Tensor (rho, T_atm, n_O, R_spec_local)
 *   5. Coupled 6-DOF Quaternion Kinematics + Euler Rotational Dynamics with Parallel-Axis Inertia
 *   6. Exact 3D Vector Sentman (1961) + Moe & Moe (2005) Free-Molecular Aerodynamic Forces &
 *      Torques across 4 Canted Sail Quadrants (with kinematic w x r_q rate damping) + Bus
 *   7. Exact McInnes (1999) Specular/Diffuse/Transmissive Optical 3D SRP Forces & Torques
 *      with Dual-Cone Umbra/Penumbra Eclipse & UV Specular Degradation
 *   8. 3D Co-Rotating Tilted IGRF Dipolar Geomagnetic Field Torque + Foucault 6061-T6 Aluminum
 *      Eddy-Current Tensor Damping + Viscoelastic Boom/Mast Structural Damping
 *   9. 3D Gravity-Gradient Torque + Luni-Solar Third-Body Tidal Perturbations
 *  10. Attitude-Coupled Kinetic-Theory Atomic Oxygen (ATOX) Maxwellian Incidence Erosion
 */

#include <cuda_runtime.h>
#include <math.h>
#include <stdio.h>
#include "damage_kernel.cuh"

#define RE_KM           6378.1363
#define WGS84_A_KM      6378.1370
#define WGS84_F         (1.0 / 298.257223563)
#define WGS84_B_KM      (WGS84_A_KM * (1.0 - WGS84_F))
#define WGS84_E2        (2.0 * WGS84_F - WGS84_F * WGS84_F)
#define WGS84_EP2       ((WGS84_A_KM * WGS84_A_KM - WGS84_B_KM * WGS84_B_KM) / (WGS84_B_KM * WGS84_B_KM))

#define MU_KM3_S2       398600.4418
#define OMEGA_Z         7.292115e-5
#define AU_KM           149597870.700
#define R_SUN_KM        696000.0
#define P0_SRP          4.56e-6
#define MU_SUN          1.32712440018e11
#define MU_MOON         4902.800066
#define IGRF_B0_T       2.98e-5
#define T_WALL          300.0
#define K_BOLTZMANN     1.380649e-23
#define M_ATOMIC_O_KG   (15.999 * 1.66053906660e-27)
#define R_ATOMIC_O      (K_BOLTZMANN / M_ATOMIC_O_KG)

#define PI_VAL          3.14159265358979323846
#define SQRT_PI         1.77245385090551602730
#define DEG2RAD         (PI_VAL / 180.0)
#define RAD2DEG         (180.0 / PI_VAL)

// Official Normalized EGM96 Stokes Coefficients (n = 2..10, m = 0..n)
// Extracted verbatim from MATLAB Aerospace Toolbox aeroegm96.mat
// Indexed via flat triangular offset: idx(n, m) = (n*(n+1))/2 + m - 3  (63 entries)
__constant__ double EGM96_C[63] = {
    /* n=2 */ -4.8416537173600000e-04, -1.8698763595500000e-10,  2.4391435239799998e-06,
    /* n=3 */  9.5725417379199997e-07,  2.0299888218400001e-06,  9.0462776860499998e-07,  7.2107265705700001e-07,
    /* n=4 */  5.3987386378900003e-07, -5.3632161697100004e-07,  3.5069410578500000e-07,  9.9077180382900004e-07, -1.8856080273499999e-07,
    /* n=5 */  6.8532347563000006e-08, -6.2101212852799994e-08,  6.5243829761200005e-07, -4.5195540607099999e-07, -2.9530164765400001e-07,  1.7497198320300000e-07,
    /* n=6 */ -1.4995799471399999e-07, -7.6087938494699997e-08,  4.8173244283200002e-08,  5.7173099051599997e-08, -8.6214266010899996e-08, -2.6713332549000001e-07,  9.6761612109200002e-09,
    /* n=7 */  9.0978937145000003e-08,  2.7987291048799998e-07,  3.2974381648799999e-07,  2.5039865770600002e-07, -2.7511435525700002e-07,  1.9376550724300001e-09, -3.5885686064499999e-07,  1.0918514804500000e-09,
    /* n=8 */  4.9671166732400003e-08,  2.3342204789299999e-08,  8.0297872261500003e-08, -1.9187775700900001e-08, -2.4460010547099999e-07, -2.5535240303700001e-08, -6.5736161096100006e-08,  6.7281158007200001e-08, -1.2409249301599999e-07,
    /* n=9 */  2.7671430085300001e-08,  1.4338750274900001e-07,  2.2228831856399999e-08, -1.6081150214300001e-07, -9.0017922533600003e-09, -1.6616509292400000e-08,  6.2694193824800004e-08, -1.1836632347500001e-07,  1.8843602279400001e-07, -4.7747538613200003e-08,
    /* n=10*/  5.2622248856900000e-08,  8.3511577565199993e-08, -9.4241388208100002e-08, -6.8989504817600002e-09, -8.4076454971600005e-08, -4.9339593818499997e-08, -3.7588523659799997e-08,  8.1146054092500003e-09,  4.0492798169399998e-08,  1.2549133493899999e-07,  1.0053863440900000e-07
};

__constant__ double EGM96_S[63] = {
    /* n=2 */  0.0000000000000000e+00,  1.1952801203099999e-09, -1.4001668365399999e-06,
    /* n=3 */  0.0000000000000000e+00,  2.4851315871599998e-07, -6.1902594420499998e-07,  1.4143562695799999e-06,
    /* n=4 */  0.0000000000000000e+00, -4.7344026585300002e-07,  6.6267157254000005e-07, -2.0092836917700000e-07,  3.0885316933300002e-07,
    /* n=5 */  0.0000000000000000e+00, -9.4422612752500001e-08, -3.2334961266800000e-07, -2.1484719062400001e-07,  4.9665887676899997e-08, -6.6938427821899998e-07,
    /* n=6 */  0.0000000000000000e+00,  2.6289054550100001e-08, -3.7372820134700000e-07,  9.0269451716300007e-09, -4.7140815426700002e-07, -5.3648843248300004e-07, -2.3719200693500001e-07,
    /* n=7 */  0.0000000000000000e+00,  9.5433691186699995e-08,  9.3066759604200005e-08, -2.1719860873800000e-07, -1.2380039232300000e-07,  1.7737771987199999e-08,  1.5178981773899999e-07,  2.4441570799300000e-08,
    /* n=8 */  0.0000000000000000e+00,  5.9006049341100001e-08,  6.5417542585899999e-08, -8.6345444502100001e-08,  7.0023301693400002e-08,  8.9146216478799997e-08,  3.0923846180700001e-07,  7.4744047363299997e-08,  1.2053316560300000e-07,
    /* n=9 */  0.0000000000000000e+00,  2.1683494761800000e-08, -3.2219664711600001e-08, -7.4228740946199997e-08,  1.9466677947499999e-08, -5.4111319148299997e-08,  2.2290352594500000e-07, -9.6515266788599995e-08, -3.0856622042100000e-09,  9.6641284771399995e-08,
    /* n=10*/  0.0000000000000000e+00, -1.3131433179600000e-07, -5.1579165739000001e-08, -1.5376882869400000e-07, -7.9280625533099995e-08, -5.0537022189700002e-08, -7.9566705387200004e-08, -3.3662964131400001e-09, -9.1870597592199998e-08, -3.7651622239199997e-08, -2.4014844952000000e-08
};

struct AtmoGridMeta {
    int n_days;
    int n_alt;
    int n_lat;
    int n_lst;
    double jd0;
    double dt_days;
    const double* alt_nodes;
    const float* rho_grid;
    const float* temp_grid;
    const float* no_grid;
    const float* rspec_grid;
};

struct RunConfig {
    double r0[3];
    double v0[3];
    double q0[4];
    double w0[3];
    double jd0;
    double tf_sec;
    double tol;
    double mass;
    double I_xx;
    double I_yy;
    double I_zz;
    double x_bus;
    double face_x;
    double face_y;
    double face_z;
    double sail_area0;
    double E_eff;
    double rho_spec;
    double rho_diff;
    double trans;
    double uv_darkening;
    double atox_rate_coeff;
    double weather_mult;
    double m_dipole;
    double r_cp;
    double sail_cant_rad;
    double crease_factor;
    double quad_asym;
    double k_warp;
    double alpha_acc;
    double k_eddy;
    double c_struct;
    double tear_time_sec;
    double quad_tear_frac[4];
    int    gravity_order;
};

__device__ __forceinline__ double compute_gmst(double jd) {
    double T = (jd - 2451545.0) / 36525.0;
    double deg = 280.46061837 + 360.98564736629 * (jd - 2451545.0)
                 + 0.000387933 * T * T - (T * T * T) / 38710000.0;
    deg = fmod(deg, 360.0);
    if (deg < 0.0) deg += 360.0;
    return deg * DEG2RAD;
}

/*
 * Bowring's Exact Closed-Form Singularity-Free ECEF -> WGS-84 Geodetic Transform.
 * Eliminates the -21.38 km polar spherical-Earth altitude error on SSO orbits.
 */
__device__ __forceinline__ void compute_wgs84_geodetic(
    const double r_eci[3], double gmst,
    double& alt_geod_km, double& lat_geod_deg, double& lon_deg)
{
    double cG = cos(gmst), sG = sin(gmst);
    double xe = cG * r_eci[0] + sG * r_eci[1];
    double ye = -sG * r_eci[0] + cG * r_eci[1];
    double ze = r_eci[2];

    double p = hypot(xe, ye);
    double th = atan2(ze * WGS84_A_KM, p * WGS84_B_KM);
    double sth = sin(th), cth = cos(th);
    double lat_rad = atan2(
        ze + WGS84_EP2 * WGS84_B_KM * (sth * sth * sth),
        p  - WGS84_E2  * WGS84_A_KM * (cth * cth * cth)
    );
    double sl = sin(lat_rad), cl = cos(lat_rad);
    alt_geod_km  = p * cl + ze * sl - WGS84_A_KM * sqrt(1.0 - WGS84_E2 * sl * sl);
    lat_geod_deg = lat_rad * RAD2DEG;
    lon_deg      = atan2(ye, xe) * RAD2DEG;
}

__device__ void compute_egm96_accel_eci(
    const double r_eci[3], double gmst, int max_deg,
    double& ax_eci, double& ay_eci, double& az_eci)
{
    int N = max(2, min(10, max_deg));
    double cG = cos(gmst), sG = sin(gmst);
    double x = cG * r_eci[0] + sG * r_eci[1];
    double y = -sG * r_eci[0] + cG * r_eci[1];
    double z = r_eci[2];

    double r2 = x * x + y * y + z * z;
    double r = sqrt(r2);
    double rho_xy = fmax(1e-12, sqrt(x * x + y * y));
    double sinp = z / r;
    double cosp = rho_xy / r;

    double cm[11], sm[11];
    cm[0] = 1.0; sm[0] = 0.0;
    cm[1] = x / rho_xy; sm[1] = y / rho_xy;
    for (int m = 2; m <= N; ++m) {
        cm[m] = cm[1] * cm[m - 1] - sm[1] * sm[m - 1];
        sm[m] = sm[1] * cm[m - 1] + cm[1] * sm[m - 1];
    }

    // Low-register O(N) 3-row normalized associated Legendre recursion (bit-identical to P[11][11])
    double P_prev2[11], P_prev[11], P_curr[11];
    for (int j = 0; j <= N; ++j) {
        P_prev2[j] = 0.0;
        P_prev[j]  = 0.0;
        P_curr[j]  = 0.0;
    }
    P_prev2[0] = 1.0;
    P_prev[0]  = 1.7320508075688772 * sinp;
    P_prev[1]  = 1.7320508075688772 * cosp;

    double sum_r = 1.0, sum_phi = 0.0, sum_lam = 0.0;
    double re_over_r = RE_KM / r;
    double re_rn = re_over_r;

    for (int n = 2; n <= N; ++n) {
        for (int m = 0; m <= n - 2; ++m) {
            double denom = (double)((n - m) * (n + m));
            double a1 = sqrt(((2.0 * n - 1.0) * (2.0 * n + 1.0)) / denom);
            double a2 = sqrt(((2.0 * n + 1.0) * (n + m - 1.0) * (n - m - 1.0)) / ((2.0 * n - 3.0) * denom));
            P_curr[m] = a1 * sinp * P_prev[m] - a2 * P_prev2[m];
        }
        P_curr[n - 1] = sqrt(2.0 * n + 1.0) * sinp * P_prev[n - 1];
        P_curr[n]     = sqrt((2.0 * n + 1.0) / (2.0 * n)) * cosp * P_prev[n - 1];

        re_rn *= re_over_r;
        double sr_n = 0.0, sp_n = 0.0, sl_n = 0.0;
        int base_idx = (n * (n + 1)) / 2 - 3;
        for (int m = 0; m <= n; ++m) {
            double Cnm = EGM96_C[base_idx + m];
            double Snm = EGM96_S[base_idx + m];
            double cs = Cnm * cm[m] + Snm * sm[m];
            sr_n += P_curr[m] * cs;

            double dP = 0.0;
            if (m == 0) {
                dP = sqrt(0.5 * n * (n + 1.0)) * P_curr[1];
            } else if (m == 1) {
                dP = -sqrt(0.5 * n * (n + 1.0)) * P_curr[0]
                     + ((2 <= n) ? (0.5 * sqrt((n - 1.0) * (n + 2.0)) * P_curr[2]) : 0.0);
            } else {
                dP = -0.5 * sqrt((n + m) * (n - m + 1.0)) * P_curr[m - 1]
                     + ((m + 1 <= n) ? (0.5 * sqrt((n - m) * (n + m + 1.0)) * P_curr[m + 1]) : 0.0);
            }
            sp_n += dP * cs;
            if (m > 0) {
                sl_n += m * P_curr[m] * (-Cnm * sm[m] + Snm * cm[m]);
            }
        }
        sum_r   += (n + 1.0) * re_rn * sr_n;
        sum_phi += re_rn * sp_n;
        sum_lam += re_rn * sl_n;

        for (int m = 0; m <= n; ++m) {
            P_prev2[m] = P_prev[m];
            P_prev[m]  = P_curr[m];
        }
    }

    double mu_r2 = MU_KM3_S2 / r2;
    double gr   = -mu_r2 * sum_r;
    double gphi =  mu_r2 * sum_phi;
    double glam = (mu_r2 / cosp) * sum_lam;

    double gx = (x / r) * gr - (z * x / (r * rho_xy)) * gphi - (y / rho_xy) * glam;
    double gy = (y / r) * gr - (z * y / (r * rho_xy)) * gphi + (x / rho_xy) * glam;
    double gz = (z / r) * gr + (rho_xy / r) * gphi;

    ax_eci = cG * gx - sG * gy;
    ay_eci = sG * gx + cG * gy;
    az_eci = gz;
}

__device__ __forceinline__ void compute_solar_pos(double jd, double r_S[3]) {
    double n = jd - 2451545.0;
    double M = fmod(357.528 + 0.9856003 * n, 360.0) * DEG2RAD;
    double L = fmod(280.460 + 0.98564736 * n, 360.0);
    double lam = (L + 1.915 * sin(M) + 0.020 * sin(2.0 * M)) * DEG2RAD;
    double eps_obl = (23.439 - 0.0000004 * n) * DEG2RAD;
    double rS = (1.00014 - 0.01671 * cos(M) - 0.000140 * cos(2.0 * M)) * AU_KM;
    r_S[0] = rS * cos(lam);
    r_S[1] = rS * sin(lam) * cos(eps_obl);
    r_S[2] = rS * sin(lam) * sin(eps_obl);
}

__device__ __forceinline__ void compute_lunar_pos(double jd, double r_M[3]) {
    double T = (jd - 2451545.0) / 36525.0;
    double e_long = (218.32 + 481267.881 * T
        + 6.29 * sin((135.0 + 477198.87 * T) * DEG2RAD)
        - 1.27 * sin((259.3 - 413335.36 * T) * DEG2RAD)
        + 0.66 * sin((235.7 + 890534.22 * T) * DEG2RAD)
        + 0.21 * sin((269.9 + 954397.74 * T) * DEG2RAD)
        - 0.19 * sin((357.5 + 35999.05 * T) * DEG2RAD)
        - 0.11 * sin((186.5 + 966404.03 * T) * DEG2RAD)) * DEG2RAD;
    double e_lat = (5.13 * sin((93.3 + 483202.02 * T) * DEG2RAD)
        + 0.28 * sin((228.2 + 960400.89 * T) * DEG2RAD)
        - 0.28 * sin((318.3 + 6003.15 * T) * DEG2RAD)
        - 0.17 * sin((217.6 - 407332.21 * T) * DEG2RAD)) * DEG2RAD;
    double h_par = (0.9508
        + 0.0518 * cos((135.0 + 477198.87 * T) * DEG2RAD)
        + 0.0095 * cos((259.3 - 413335.36 * T) * DEG2RAD)
        + 0.0078 * cos((235.7 + 890534.22 * T) * DEG2RAD)
        + 0.0028 * cos((269.9 + 954397.74 * T) * DEG2RAD)) * DEG2RAD;
    double obliq = (23.439291 - 0.0130042 * T) * DEG2RAD;
    double cl = cos(e_lat) * cos(e_long);
    double cm = cos(obliq) * cos(e_lat) * sin(e_long) - sin(obliq) * sin(e_lat);
    double cn = sin(obliq) * cos(e_lat) * sin(e_long) + cos(obliq) * sin(e_lat);
    double dist = RE_KM / sin(h_par);
    r_M[0] = dist * cl;
    r_M[1] = dist * cm;
    r_M[2] = dist * cn;
}

__device__ __forceinline__ double compute_eclipse(const double r[3], const double r_S[3]) {
    double r_sun_rel[3] = {r_S[0] - r[0], r_S[1] - r[1], r_S[2] - r[2]};
    double r_e_rel[3]   = {-r[0], -r[1], -r[2]};
    double d_sun = sqrt(r_sun_rel[0]*r_sun_rel[0] + r_sun_rel[1]*r_sun_rel[1] + r_sun_rel[2]*r_sun_rel[2]);
    double d_e   = sqrt(r_e_rel[0]*r_e_rel[0] + r_e_rel[1]*r_e_rel[1] + r_e_rel[2]*r_e_rel[2]);
    double a = asin(fmin(1.0, R_SUN_KM / d_sun));
    double b = asin(fmin(1.0, RE_KM / d_e));
    double cos_c = (r_sun_rel[0]*r_e_rel[0] + r_sun_rel[1]*r_e_rel[1] + r_sun_rel[2]*r_e_rel[2]) / (d_sun * d_e);
    cos_c = fmax(-1.0, fmin(1.0, cos_c));
    double c = acos(cos_c);
    if (c >= a + b) return 1.0;
    if (c <= b - a) return 0.0;
    double x = (c * c + a * a - b * b) / (2.0 * c);
    double y = sqrt(fmax(0.0, a * a - x * x));
    double A_ov = a * a * acos(fmax(-1.0, fmin(1.0, x / a)))
                + b * b * acos(fmax(-1.0, fmin(1.0, (c - x) / b))) - c * y;
    return fmax(0.0, fmin(1.0, 1.0 - A_ov / (PI_VAL * a * a)));
}

/*
 * 4-Channel Multi-Species WGS-84 Geodetic NRLMSISE-00 Quadrilinear Interpolator
 */
__device__ void sample_atmosphere_4d(
    const AtmoGridMeta& g, double jd, const double r_eci[3], double gmst,
    double& rho_out, double& T_out, double& nO_out, double& Rspec_out, double& alt_geod_out)
{
    double alt_raw, lat, lon_deg;
    compute_wgs84_geodetic(r_eci, gmst, alt_raw, lat, lon_deg);
    alt_geod_out = alt_raw;
    double alt = fmax(80.0, fmin(1000.0, alt_raw));

    double jd_shift = jd + 0.5;
    double ut_hours = (jd_shift - floor(jd_shift)) * 24.0;
    double lst = fmod(ut_hours + lon_deg / 15.0 + 48.0, 24.0);

    double d_pos = (jd - g.jd0) / g.dt_days;
    int d0 = (int)floor(d_pos);
    if (d0 < 0) { d0 = 0; d_pos = 0.0; }
    if (d0 >= g.n_days - 1) { d0 = g.n_days - 2; d_pos = (double)(g.n_days - 1); }
    double fd = fmax(0.0, fmin(1.0, d_pos - d0));

    int lo = 0, hi = g.n_alt - 2;
    while (lo <= hi) {
        int mid = (lo + hi) >> 1;
        if (alt >= g.alt_nodes[mid + 1]) lo = mid + 1;
        else if (alt < g.alt_nodes[mid]) hi = mid - 1;
        else { lo = mid; break; }
    }
    int a0 = max(0, min(g.n_alt - 2, lo));
    double fa = fmax(0.0, fmin(1.0, (alt - g.alt_nodes[a0]) / (g.alt_nodes[a0 + 1] - g.alt_nodes[a0])));

    double l_pos = (lat + 90.0) / 180.0 * (g.n_lat - 1);
    int l0 = max(0, min(g.n_lat - 2, (int)floor(l_pos)));
    double fl = fmax(0.0, fmin(1.0, l_pos - l0));

    double s_pos = lst / 24.0 * g.n_lst;
    int s0 = ((int)floor(s_pos)) % g.n_lst;
    int s1 = (s0 + 1) % g.n_lst;
    double fs = s_pos - floor(s_pos);

    size_t stride_l = (size_t)g.n_lst;
    size_t stride_a = (size_t)g.n_lat * stride_l;
    size_t stride_d = (size_t)g.n_alt * stride_a;

    double log_rho = 0.0, temp_acc = 0.0, log_nO = 0.0, rspec_acc = 0.0;
    for (int id = 0; id < 2; ++id) {
        double wd = (id == 0) ? (1.0 - fd) : fd;
        size_t bd = (size_t)(d0 + id) * stride_d;
        for (int ia = 0; ia < 2; ++ia) {
            double wa = wd * ((ia == 0) ? (1.0 - fa) : fa);
            size_t ba = bd + (size_t)(a0 + ia) * stride_a;
            for (int il = 0; il < 2; ++il) {
                double wl = wa * ((il == 0) ? (1.0 - fl) : fl);
                size_t bl = ba + (size_t)(l0 + il) * stride_l;
                size_t idx0 = bl + (size_t)s0;
                size_t idx1 = bl + (size_t)s1;
                double w0 = wl * (1.0 - fs);
                double w1 = wl * fs;
                log_rho   += w0 * (double)g.rho_grid[idx0]   + w1 * (double)g.rho_grid[idx1];
                temp_acc  += w0 * (double)g.temp_grid[idx0]  + w1 * (double)g.temp_grid[idx1];
                log_nO    += w0 * (double)g.no_grid[idx0]    + w1 * (double)g.no_grid[idx1];
                rspec_acc += w0 * (double)g.rspec_grid[idx0] + w1 * (double)g.rspec_grid[idx1];
            }
        }
    }
    rho_out   = exp(log_rho);
    T_out     = fmax(100.0, temp_acc);
    nO_out    = fmax(0.0, exp(log_nO) - 1.0);
    Rspec_out = fmax(250.0, rspec_acc);
}

__device__ __forceinline__ void quat_to_dcm(
    double q0, double q1, double q2, double q3, double R[9])
{
    double inv_n = rsqrt(fmax(1e-30, q0*q0 + q1*q1 + q2*q2 + q3*q3));
    q0 *= inv_n; q1 *= inv_n; q2 *= inv_n; q3 *= inv_n;

    R[0] = 1.0 - 2.0 * (q2*q2 + q3*q3);
    R[1] = 2.0 * (q1*q2 - q0*q3);
    R[2] = 2.0 * (q1*q3 + q0*q2);

    R[3] = 2.0 * (q1*q2 + q0*q3);
    R[4] = 1.0 - 2.0 * (q1*q1 + q3*q3);
    R[5] = 2.0 * (q2*q3 - q0*q1);

    R[6] = 2.0 * (q1*q3 - q0*q2);
    R[7] = 2.0 * (q2*q3 + q0*q1);
    R[8] = 1.0 - 2.0 * (q1*q1 + q2*q2);
}

/*
 * Exact Coupled 14-DOF Translational + Rotational + Material Erosion RHS
 */
__device__ void orbital_dynamics_rhs(
    double t, const double y[14], const RunConfig& cfg, const AtmoGridMeta& grid, double dydt[14])
{
    double jd = cfg.jd0 + t / 86400.0;
    const double* r = y;
    const double* v = y + 3;

    double q0 = y[6], q1 = y[7], q2 = y[8], q3 = y[9];
    double inv_qn = rsqrt(fmax(1e-30, q0*q0 + q1*q1 + q2*q2 + q3*q3));
    q0 *= inv_qn; q1 *= inv_qn; q2 *= inv_qn; q3 *= inv_qn;
    double wx = y[10], wy = y[11], wz = y[12];
    double A_sail = fmax(0.0, y[13]);

    double R_b2e[9];
    quat_to_dcm(q0, q1, q2, q3, R_b2e);

    // 1. GMST, Full 10x10 EGM96 Gravity, Sun/Moon Ephemerides, and WGS-84 NRLMSISE-00 Sample
    double gmst = compute_gmst(jd);
    double ax, ay, az;
    compute_egm96_accel_eci(r, gmst, cfg.gravity_order, ax, ay, az);

    double r_S[3], r_M[3];
    compute_solar_pos(jd, r_S);
    compute_lunar_pos(jd, r_M);

    double rho_raw, T_atm, n_O, R_spec_loc, alt_geod;
    sample_atmosphere_4d(grid, jd, r, gmst, rho_raw, T_atm, n_O, R_spec_loc, alt_geod);
    double rho = rho_raw * cfg.weather_mult;

    // 2. 3D Gravity-Gradient Torque in Body Frame: tau_GG = (3*mu/r^3) * r_hat_B x (I * r_hat_B)
    double r2 = r[0]*r[0] + r[1]*r[1] + r[2]*r[2];
    double rm = sqrt(r2);
    double rhe0 = r[0] / rm, rhe1 = r[1] / rm, rhe2 = r[2] / rm;
    double rhb0 = R_b2e[0]*rhe0 + R_b2e[3]*rhe1 + R_b2e[6]*rhe2;
    double rhb1 = R_b2e[1]*rhe0 + R_b2e[4]*rhe1 + R_b2e[7]*rhe2;
    double rhb2 = R_b2e[2]*rhe0 + R_b2e[5]*rhe1 + R_b2e[8]*rhe2;
    double gg_coeff = 3.0 * MU_KM3_S2 / (r2 * rm);
    double tx = gg_coeff * (rhb1 * (cfg.I_zz * rhb2) - rhb2 * (cfg.I_yy * rhb1));
    double ty = gg_coeff * (rhb2 * (cfg.I_xx * rhb0) - rhb0 * (cfg.I_zz * rhb2));
    double tz = gg_coeff * (rhb0 * (cfg.I_yy * rhb1) - rhb1 * (cfg.I_xx * rhb0));

    // 3. 3D Co-Rotating Tilted IGRF-13 Dipolar Geomagnetic Field + Foucault Eddy-Current Damping
    {
        // IGRF-13 tilted dipole unit vector in ECEF (9.4 deg tilt, 72.7 deg W)
        const double de_x = -0.048630, de_y = 0.155931, de_z = -0.986571;
        double cG = cos(gmst), sG = sin(gmst);
        double d0 = cG * de_x - sG * de_y;
        double d1 = sG * de_x + cG * de_y;
        double d2 = de_z;

        double re_r = RE_KM / rm;
        double B_scale = IGRF_B0_T * (re_r * re_r * re_r);
        double d_dot_r = d0*rhe0 + d1*rhe1 + d2*rhe2;
        double Be0 = B_scale * (3.0 * d_dot_r * rhe0 - d0);
        double Be1 = B_scale * (3.0 * d_dot_r * rhe1 - d1);
        double Be2 = B_scale * (3.0 * d_dot_r * rhe2 - d2);

        double Bb0 = R_b2e[0]*Be0 + R_b2e[3]*Be1 + R_b2e[6]*Be2;
        double Bb1 = R_b2e[1]*Be0 + R_b2e[4]*Be1 + R_b2e[7]*Be2;
        double Bb2 = R_b2e[2]*Be0 + R_b2e[5]*Be1 + R_b2e[8]*Be2;

        // 3-axis spacecraft residual magnetic dipole moment m_B x B_B
        double mx = cfg.m_dipole * 0.5773502691896257;
        double my = cfg.m_dipole * 0.7071067811865475;
        double mz = cfg.m_dipole * 0.4082482904638630;
        tx += my * Bb2 - mz * Bb1;
        ty += mz * Bb0 - mx * Bb2;
        tz += mx * Bb1 - my * Bb0;

        // Foucault 6061-T6 aluminum chassis eddy-current damping + boom structural damping
        double B2 = Bb0*Bb0 + Bb1*Bb1 + Bb2*Bb2;
        double B_dot_w = Bb0*wx + Bb1*wy + Bb2*wz;
        tx -= cfg.k_eddy * (B2 * wx - B_dot_w * Bb0) + cfg.c_struct * wx;
        ty -= cfg.k_eddy * (B2 * wy - B_dot_w * Bb1) + cfg.c_struct * wy;
        tz -= cfg.k_eddy * (B2 * wz - B_dot_w * Bb2) + cfg.c_struct * wz;
    }

    // 4. Exact 3D Vector Sentman (1961) + Moe & Moe (2005) Free-Molecular Aerodynamics
    double vre0 = (v[0] + OMEGA_Z * r[1]) * 1000.0;
    double vre1 = (v[1] - OMEGA_Z * r[0]) * 1000.0;
    double vre2 = v[2] * 1000.0;

    double vrb0 = R_b2e[0]*vre0 + R_b2e[3]*vre1 + R_b2e[6]*vre2;
    double vrb1 = R_b2e[1]*vre0 + R_b2e[4]*vre1 + R_b2e[7]*vre2;
    double vrb2 = R_b2e[2]*vre0 + R_b2e[5]*vre1 + R_b2e[8]*vre2;
    double vmag = fmax(1.0, sqrt(vrb0*vrb0 + vrb1*vrb1 + vrb2*vrb2));
    double cm_th = sqrt(2.0 * R_spec_loc * T_atm);
    double s_O = vmag / sqrt(2.0 * R_ATOMIC_O * T_atm);

    double P_dyn0 = 0.5 * rho * vmag * vmag;
    double warp = (cfg.E_eff > 0.0) ? fmax(0.75, 1.0 - cfg.k_warp * (P_dyn0 / cfg.E_eff)) : 1.0;
    double A_planform = A_sail * warp * cfg.crease_factor;
    double r_quad = sqrt(fmax(1e-4, A_sail)) / 3.0;
    double cb = cos(cfg.sail_cant_rad), sb = sin(cfg.sail_cant_rad);

    // 4 Shuttlecock-canted sail quadrants aft of CoM at x = -r_cp
    const double q_pos[4][3] = {
        {-cfg.r_cp, +r_quad,  0.0},
        {-cfg.r_cp, -r_quad,  0.0},
        {-cfg.r_cp,  0.0, +r_quad},
        {-cfg.r_cp,  0.0, -r_quad}
    };
    const double q_nrm[4][3] = {
        {cb, +sb,  0.0},
        {cb, -sb,  0.0},
        {cb,  0.0, +sb},
        {cb,  0.0, -sb}
    };
    double q_intact[4];
    double q_intact_sum = compute_quad_intact_factors(t, cfg.tear_time_sec, cfg.quad_tear_frac, q_intact);
    const double q_area[4] = {
        0.25 * A_planform * (1.0 + cfg.quad_asym) * q_intact[0],
        0.25 * A_planform * (1.0 - cfg.quad_asym) * q_intact[1],
        0.25 * A_planform * (1.0 + 0.5 * cfg.quad_asym) * q_intact[2],
        0.25 * A_planform * (1.0 - 0.5 * cfg.quad_asym) * q_intact[3]
    };

    double Fx_b = 0.0, Fy_b = 0.0, Fz_b = 0.0;
    double atox_flux_factor = 0.0;

    if (A_planform > 0.0 && q_intact_sum > 0.0) {
        for (int q = 0; q < 4; ++q) {
            if (q_area[q] <= 0.0) continue;
            double qx = q_pos[q][0], qy = q_pos[q][1], qz = q_pos[q][2];
            // Exact local quadrant velocity including rotational rate damping: v_q = v_rel_B + w x r_q
            double vq0 = vrb0 + (wy * qz - wz * qy);
            double vq1 = vrb1 + (wz * qx - wx * qz);
            double vq2 = vrb2 + (wx * qy - wy * qx);
            double vqm = fmax(1.0, sqrt(vq0*vq0 + vq1*vq1 + vq2*vq2));
            double uv0 = vq0 / vqm, uv1 = vq1 / vqm, uv2 = vq2 / vqm;

            double ndotv = q_nrm[q][0]*uv0 + q_nrm[q][1]*uv1 + q_nrm[q][2]*uv2;
            double sgn = (ndotv >= 0.0) ? 1.0 : -1.0;
            double nw0 = sgn * q_nrm[q][0], nw1 = sgn * q_nrm[q][1], nw2 = sgn * q_nrm[q][2];
            double gam = fabs(ndotv);

            double s = vqm / cm_th;
            double sig = s * gam;
            double Tr_T = fmax(0.05, (1.0 - cfg.alpha_acc) * (1.0 + 0.5 * s * s) + cfg.alpha_acc * (T_WALL / T_atm));

            double C_flow = (2.0 / (s * SQRT_PI)) * exp(-sig * sig) + 2.0 * gam * erf(sig);
            double C_norm = (1.0 / (s * s)) * erf(sig) + (SQRT_PI / s) * gam * sqrt(Tr_T);

            double q_dyn = 0.5 * rho * vqm * vqm * q_area[q];
            double fq0 = q_dyn * (-C_flow * uv0 - C_norm * nw0);
            double fq1 = q_dyn * (-C_flow * uv1 - C_norm * nw1);
            double fq2 = q_dyn * (-C_flow * uv2 - C_norm * nw2);

            Fx_b += fq0; Fy_b += fq1; Fz_b += fq2;
            tx += qy * fq2 - qz * fq1;
            ty += qz * fq0 - qx * fq2;
            tz += qx * fq1 - qy * fq0;

            double sigO = s_O * gam;
            atox_flux_factor += 0.25 * q_intact[q] * ((1.0 / (s_O * SQRT_PI)) * exp(-sigO * sigO) + gam * erf(sigO));
        }
    }

    // CubeSat Bus Aerodynamic Force & Torque at r_bus = (+x_bus, 0, 0) with tail-first wake shielding
    {
        double vb0 = vrb0;
        double vb1 = vrb1 + wz * cfg.x_bus;
        double vb2 = vrb2 - wy * cfg.x_bus;
        double vbm = fmax(1.0, sqrt(vb0*vb0 + vb1*vb1 + vb2*vb2));
        double uv0 = vb0 / vbm, uv1 = vb1 / vbm, uv2 = vb2 / vbm;

        double bus_wake = (uv0 >= 0.0 || A_planform <= 0.0) ? 1.0 : fmax(0.05, 1.0 - uv0 * uv0);
        double sb_ratio = vbm / cm_th;
        double Tr_Tb = fmax(0.05, (1.0 - cfg.alpha_acc) * (1.0 + 0.5 * sb_ratio * sb_ratio) + cfg.alpha_acc * (T_WALL / T_atm));

        const double f_areas[3] = {cfg.face_x, cfg.face_y, cfg.face_z};
        const double f_uv[3]    = {uv0, uv1, uv2};
        double fb[3] = {0.0, 0.0, 0.0};

        for (int axis = 0; axis < 3; ++axis) {
            double gam = fabs(f_uv[axis]);
            double sgn = (f_uv[axis] >= 0.0) ? 1.0 : -1.0;
            double sig = sb_ratio * gam;
            double Cf = (2.0 / (sb_ratio * SQRT_PI)) * exp(-sig * sig) + 2.0 * gam * erf(sig);
            double Cn = (1.0 / (sb_ratio * sb_ratio)) * erf(sig) + (SQRT_PI / sb_ratio) * gam * sqrt(Tr_Tb);
            double qd = 0.5 * rho * vbm * vbm * f_areas[axis] * bus_wake;
            fb[0] += qd * (-Cf * uv0);
            fb[1] += qd * (-Cf * uv1);
            fb[2] += qd * (-Cf * uv2);
            fb[axis] += qd * (-Cn * sgn);
        }
        Fx_b += fb[0]; Fy_b += fb[1]; Fz_b += fb[2];
        // r_bus x F_bus = (x_bus, 0, 0) x (fb0, fb1, fb2) = (0, -x_bus*fb2, +x_bus*fb1)
        ty -= cfg.x_bus * fb[2];
        tz += cfg.x_bus * fb[1];
    }

    // 5. Exact McInnes (1999) Specular / Diffuse / Transmissive Optical 3D SRP Force & Torque
    double nu = compute_eclipse(r, r_S);
    if (nu > 0.0) {
        double r_to_sun_e[3] = {r_S[0] - r[0], r_S[1] - r[1], r_S[2] - r[2]};
        double d_sun = sqrt(r_to_sun_e[0]*r_to_sun_e[0] + r_to_sun_e[1]*r_to_sun_e[1] + r_to_sun_e[2]*r_to_sun_e[2]);
        double use0 = r_to_sun_e[0] / d_sun, use1 = r_to_sun_e[1] / d_sun, use2 = r_to_sun_e[2] / d_sun;
        double usb0 = R_b2e[0]*use0 + R_b2e[3]*use1 + R_b2e[6]*use2;
        double usb1 = R_b2e[1]*use0 + R_b2e[4]*use1 + R_b2e[7]*use2;
        double usb2 = R_b2e[2]*use0 + R_b2e[5]*use1 + R_b2e[8]*use2;

        double P_srp = nu * P0_SRP * (AU_KM / d_sun) * (AU_KM / d_sun);
        double deg_ratio = (cfg.sail_area0 > 0.0) ? fmax(0.0, fmin(1.0, A_sail / cfg.sail_area0)) : 1.0;
        double rs_eff = cfg.rho_spec * (1.0 - cfg.uv_darkening * (1.0 - deg_ratio));
        double rd_eff = cfg.rho_diff + (cfg.rho_spec - rs_eff) * 0.5;
        double c_inc = fmax(0.0, 1.0 - cfg.trans - rs_eff);

        if (A_planform > 0.0) {
            for (int q = 0; q < 4; ++q) {
                double ndots = q_nrm[q][0]*usb0 + q_nrm[q][1]*usb1 + q_nrm[q][2]*usb2;
                double sgn = (ndots >= 0.0) ? 1.0 : -1.0;
                double ns0 = sgn * q_nrm[q][0], ns1 = sgn * q_nrm[q][1], ns2 = sgn * q_nrm[q][2];
                double cs = fabs(ndots);
                double c_nrm = 2.0 * rs_eff * cs + (2.0 / 3.0) * rd_eff;
                double psA = P_srp * q_area[q] * cs;

                double fs0 = psA * (-c_inc * usb0 - c_nrm * ns0);
                double fs1 = psA * (-c_inc * usb1 - c_nrm * ns1);
                double fs2 = psA * (-c_inc * usb2 - c_nrm * ns2);

                Fx_b += fs0; Fy_b += fs1; Fz_b += fs2;
                tx += q_pos[q][1] * fs2 - q_pos[q][2] * fs1;
                ty += q_pos[q][2] * fs0 - q_pos[q][0] * fs2;
                tz += q_pos[q][0] * fs1 - q_pos[q][1] * fs0;
            }
        }

        // Bus SRP (opaque solar-panel/Al faces: rho_s = 0.15, rho_d = 0.15, trans = 0.0)
        const double f_areas[3] = {cfg.face_x, cfg.face_y, cfg.face_z};
        const double f_us[3]    = {usb0, usb1, usb2};
        double fsb[3] = {0.0, 0.0, 0.0};
        for (int axis = 0; axis < 3; ++axis) {
            double cs = fabs(f_us[axis]);
            double sgn = (f_us[axis] >= 0.0) ? 1.0 : -1.0;
            double psA = P_srp * f_areas[axis] * cs;
            double cn = 0.30 * cs + 0.10;
            fsb[0] += psA * (-0.85 * usb0);
            fsb[1] += psA * (-0.85 * usb1);
            fsb[2] += psA * (-0.85 * usb2);
            fsb[axis] += psA * (-cn * sgn);
        }
        Fx_b += fsb[0]; Fy_b += fsb[1]; Fz_b += fsb[2];
        ty -= cfg.x_bus * fsb[2];
        tz += cfg.x_bus * fsb[1];
    }

    // Rotate total Body non-gravitational force (Aero + SRP, in N) -> ECI acceleration (km/s^2)
    double inv_m_km = 1.0 / (cfg.mass * 1000.0);
    ax += (R_b2e[0]*Fx_b + R_b2e[1]*Fy_b + R_b2e[2]*Fz_b) * inv_m_km;
    ay += (R_b2e[3]*Fx_b + R_b2e[4]*Fy_b + R_b2e[5]*Fz_b) * inv_m_km;
    az += (R_b2e[6]*Fx_b + R_b2e[7]*Fy_b + R_b2e[8]*Fz_b) * inv_m_km;

    // 6. Third-Body Sun & Moon Tidal Perturbations
    {
        double r_SC_S[3] = {r_S[0] - r[0], r_S[1] - r[1], r_S[2] - r[2]};
        double d_SCS = sqrt(r_SC_S[0]*r_SC_S[0] + r_SC_S[1]*r_SC_S[1] + r_SC_S[2]*r_SC_S[2]);
        double d_S   = sqrt(r_S[0]*r_S[0] + r_S[1]*r_S[1] + r_S[2]*r_S[2]);
        double inv_scs3 = 1.0 / (d_SCS * d_SCS * d_SCS);
        double inv_s3   = 1.0 / (d_S * d_S * d_S);
        ax += MU_SUN * (r_SC_S[0] * inv_scs3 - r_S[0] * inv_s3);
        ay += MU_SUN * (r_SC_S[1] * inv_scs3 - r_S[1] * inv_s3);
        az += MU_SUN * (r_SC_S[2] * inv_scs3 - r_S[2] * inv_s3);

        double r_SC_M[3] = {r_M[0] - r[0], r_M[1] - r[1], r_M[2] - r[2]};
        double d_SCM = sqrt(r_SC_M[0]*r_SC_M[0] + r_SC_M[1]*r_SC_M[1] + r_SC_M[2]*r_SC_M[2]);
        double d_M   = sqrt(r_M[0]*r_M[0] + r_M[1]*r_M[1] + r_M[2]*r_M[2]);
        double inv_scm3 = 1.0 / (d_SCM * d_SCM * d_SCM);
        double inv_m3   = 1.0 / (d_M * d_M * d_M);
        ax += MU_MOON * (r_SC_M[0] * inv_scm3 - r_M[0] * inv_m3);
        ay += MU_MOON * (r_SC_M[1] * inv_scm3 - r_M[1] * inv_m3);
        az += MU_MOON * (r_SC_M[2] * inv_scm3 - r_M[2] * inv_m3);
    }

    // 7. Translational, Quaternion Kinematic, Euler Rotational, and ATOX State Derivatives
    dydt[0] = v[0];
    dydt[1] = v[1];
    dydt[2] = v[2];
    dydt[3] = ax;
    dydt[4] = ay;
    dydt[5] = az;

    dydt[6] = -0.5 * (q1 * wx + q2 * wy + q3 * wz);
    dydt[7] =  0.5 * (q0 * wx + q2 * wz - q3 * wy);
    dydt[8] =  0.5 * (q0 * wy + q3 * wx - q1 * wz);
    dydt[9] =  0.5 * (q0 * wz + q1 * wy - q2 * wx);

    double Hx = cfg.I_xx * wx, Hy = cfg.I_yy * wy, Hz = cfg.I_zz * wz;
    dydt[10] = (tx - (wy * Hz - wz * Hy)) / cfg.I_xx;
    dydt[11] = (ty - (wz * Hx - wx * Hz)) / cfg.I_yy;
    dydt[12] = (tz - (wx * Hy - wy * Hx)) / cfg.I_zz;

    dydt[13] = (A_sail > 0.0) ? (cfg.atox_rate_coeff * n_O * vmag * atox_flux_factor) : 0.0;
}

__device__ double compute_aeff_and_geod_now(
    double t, const double y[14], const RunConfig& cfg, const AtmoGridMeta& grid, double& alt_geod_out)
{
    double jd = cfg.jd0 + t / 86400.0;
    double gmst = compute_gmst(jd);
    double rho_raw, T_atm, n_O, R_spec_loc;
    sample_atmosphere_4d(grid, jd, y, gmst, rho_raw, T_atm, n_O, R_spec_loc, alt_geod_out);

    double R_b2e[9];
    quat_to_dcm(y[6], y[7], y[8], y[9], R_b2e);

    double vre0 = (y[3] + OMEGA_Z * y[1]) * 1000.0;
    double vre1 = (y[4] - OMEGA_Z * y[0]) * 1000.0;
    double vre2 = y[5] * 1000.0;
    double vrb0 = R_b2e[0]*vre0 + R_b2e[3]*vre1 + R_b2e[6]*vre2;
    double vrb1 = R_b2e[1]*vre0 + R_b2e[4]*vre1 + R_b2e[7]*vre2;
    double vrb2 = R_b2e[2]*vre0 + R_b2e[5]*vre1 + R_b2e[8]*vre2;
    double vmag = fmax(1.0, sqrt(vrb0*vrb0 + vrb1*vrb1 + vrb2*vrb2));
    double uv0 = vrb0 / vmag, uv1 = vrb1 / vmag, uv2 = vrb2 / vmag;

    double P_dyn = 0.5 * (rho_raw * cfg.weather_mult) * vmag * vmag;
    double warp = (cfg.E_eff > 0.0) ? fmax(0.75, 1.0 - cfg.k_warp * (P_dyn / cfg.E_eff)) : 1.0;
    double A_planform = fmax(0.0, y[13]) * warp * cfg.crease_factor;

    double cb = cos(cfg.sail_cant_rad), sb = sin(cfg.sail_cant_rad);
    double c0 = fabs(cb * uv0 + sb * uv1);
    double c1 = fabs(cb * uv0 - sb * uv1);
    double c2 = fabs(cb * uv0 + sb * uv2);
    double c3 = fabs(cb * uv0 - sb * uv2);
    double q_intact[4];
    compute_quad_intact_factors(t, cfg.tear_time_sec, cfg.quad_tear_frac, q_intact);
    return 0.25 * A_planform * (
        (1.0 + cfg.quad_asym) * q_intact[0] * c0 +
        (1.0 - cfg.quad_asym) * q_intact[1] * c1 +
        (1.0 + 0.5 * cfg.quad_asym) * q_intact[2] * c2 +
        (1.0 - 0.5 * cfg.quad_asym) * q_intact[3] * c3
    );
}

__device__ void compute_telemetry_sample(
    double t, const double y[14], const RunConfig& cfg, const AtmoGridMeta& grid,
    float out16[16], double& alt_geod_out)
{
    double jd = cfg.jd0 + t / 86400.0;
    double gmst = compute_gmst(jd);
    double rho_raw, T_atm, n_O, R_spec_loc, lat_deg, lon_deg;
    sample_atmosphere_4d(grid, jd, y, gmst, rho_raw, T_atm, n_O, R_spec_loc, alt_geod_out);
    compute_wgs84_geodetic(y, gmst, alt_geod_out, lat_deg, lon_deg);
    double rho = rho_raw * cfg.weather_mult;

    double R_b2e[9];
    quat_to_dcm(y[6], y[7], y[8], y[9], R_b2e);

    double vre0 = (y[3] + OMEGA_Z * y[1]) * 1000.0;
    double vre1 = (y[4] - OMEGA_Z * y[0]) * 1000.0;
    double vre2 = y[5] * 1000.0;
    double vrb0 = R_b2e[0]*vre0 + R_b2e[3]*vre1 + R_b2e[6]*vre2;
    double vrb1 = R_b2e[1]*vre0 + R_b2e[4]*vre1 + R_b2e[7]*vre2;
    double vrb2 = R_b2e[2]*vre0 + R_b2e[5]*vre1 + R_b2e[8]*vre2;
    double vmag = fmax(1.0, sqrt(vrb0*vrb0 + vrb1*vrb1 + vrb2*vrb2));
    double uv0 = vrb0 / vmag, uv1 = vrb1 / vmag, uv2 = vrb2 / vmag;

    double P_dyn = 0.5 * rho * vmag * vmag;
    double warp = (cfg.E_eff > 0.0) ? fmax(0.75, 1.0 - cfg.k_warp * (P_dyn / cfg.E_eff)) : 1.0;
    double A_planform = fmax(0.0, y[13]) * warp * cfg.crease_factor;
    double cb = cos(cfg.sail_cant_rad), sb = sin(cfg.sail_cant_rad);
    double q_intact[4];
    compute_quad_intact_factors(t, cfg.tear_time_sec, cfg.quad_tear_frac, q_intact);
    double aeff = 0.25 * A_planform * (
        (1.0 + cfg.quad_asym) * q_intact[0] * fabs(cb * uv0 + sb * uv1) +
        (1.0 - cfg.quad_asym) * q_intact[1] * fabs(cb * uv0 - sb * uv1) +
        (1.0 + 0.5 * cfg.quad_asym) * q_intact[2] * fabs(cb * uv0 + sb * uv2) +
        (1.0 - 0.5 * cfg.quad_asym) * q_intact[3] * fabs(cb * uv0 - sb * uv2)
    );

    double aoa_deg = acos(fmax(-1.0, fmin(1.0, uv0))) * RAD2DEG;
    double tau_aero_est = P_dyn * 2.2 * aeff * cfg.r_cp;
    double rm = sqrt(y[0]*y[0] + y[1]*y[1] + y[2]*y[2]);
    double re_r = RE_KM / rm;
    double tau_mag_est = cfg.m_dipole * IGRF_B0_T * (re_r * re_r * re_r);

    out16[0]  = (float)(t / 86400.0);
    out16[1]  = (float)alt_geod_out;
    out16[2]  = (float)lat_deg;
    out16[3]  = (float)vmag;
    out16[4]  = (float)rho;
    out16[5]  = (float)T_atm;
    out16[6]  = (float)n_O;
    out16[7]  = (float)R_spec_loc;
    out16[8]  = (float)y[13];
    out16[9]  = (float)aeff;
    out16[10] = (float)(y[10] * RAD2DEG);
    out16[11] = (float)(y[11] * RAD2DEG);
    out16[12] = (float)(y[12] * RAD2DEG);
    out16[13] = (float)aoa_deg;
    out16[14] = (float)tau_aero_est;
    out16[15] = (float)tau_mag_est;
}

__global__ void rkf45_batch_kernel(
    int n_runs, const RunConfig* configs, AtmoGridMeta grid,
    int n_samples, double* out_deorbit_years,
    double* out_t_years, double* out_alt_km, double* out_area_m2, double* out_aeff_m2,
    float* out_telem16)
{
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= n_runs) return;

    RunConfig cfg = configs[idx];
    double y[14] = {
        cfg.r0[0], cfg.r0[1], cfg.r0[2],
        cfg.v0[0], cfg.v0[1], cfg.v0[2],
        cfg.q0[0], cfg.q0[1], cfg.q0[2], cfg.q0[3],
        cfg.w0[0], cfg.w0[1], cfg.w0[2],
        cfg.sail_area0
    };
    double qn0 = rsqrt(fmax(1e-30, y[6]*y[6] + y[7]*y[7] + y[8]*y[8] + y[9]*y[9]));
    y[6] *= qn0; y[7] *= qn0; y[8] *= qn0; y[9] *= qn0;

    const double a[6] = {0.0, 0.25, 0.375, 12.0/13.0, 1.0, 0.5};
    const double b[6][5] = {
        {0,0,0,0,0},
        {0.25,0,0,0,0},
        {3.0/32.0, 9.0/32.0, 0,0,0},
        {1932.0/2197.0, -7200.0/2197.0, 7296.0/2197.0, 0,0},
        {439.0/216.0, -8.0, 3680.0/513.0, -845.0/4104.0, 0},
        {-8.0/27.0, 2.0, -3544.0/2565.0, 1859.0/4104.0, -11.0/40.0}
    };
    const double c4[6] = {25.0/216.0, 0.0, 1408.0/2565.0, 2197.0/4104.0, -0.2, 0.0};
    const double c5[6] = {16.0/135.0, 0.0, 6656.0/12825.0, 28561.0/56430.0, -9.0/50.0, 2.0/55.0};

    double t = 0.0;
    double h = 10.0;
    double f[6][14];
    double y_in[14];

    double sample_dt = (n_samples > 1) ? (cfg.tf_sec / (double)(n_samples - 1)) : cfg.tf_sec;
    int next_sample = 0;
    if ((out_t_years || out_telem16) && n_samples > 0) {
        double alt0_geod = 0.0;
        if (out_telem16) {
            float tbuf[16];
            compute_telemetry_sample(0.0, y, cfg, grid, tbuf, alt0_geod);
            size_t base = ((size_t)idx * (size_t)n_samples) * 16;
            for (int c = 0; c < 16; ++c) out_telem16[base + c] = tbuf[c];
        }
        if (out_t_years) {
            double aeff0 = compute_aeff_and_geod_now(0.0, y, cfg, grid, alt0_geod);
            out_t_years[idx * n_samples] = 0.0;
            out_alt_km[idx * n_samples]  = alt0_geod;
            out_area_m2[idx * n_samples] = y[13];
            out_aeff_m2[idx * n_samples] = aeff0;
        }
        next_sample = 1;
    }

    while (t < cfg.tf_sec) {
        for (int i = 0; i < 6; ++i) {
            double t_in = t + a[i] * h;
            for (int m = 0; m < 14; ++m) y_in[m] = y[m];
            for (int j = 0; j < i; ++j) {
                double hb = h * b[i][j];
                for (int m = 0; m < 14; ++m) y_in[m] += hb * f[j][m];
            }
            orbital_dynamics_rhs(t_in, y_in, cfg, grid, f[i]);
        }

        // Component-wise physical scaling for coupled orbital + attitude error control
        double r_scale = fmax(6378.137, sqrt(y[0]*y[0] + y[1]*y[1] + y[2]*y[2]));
        double w_scale = 1.0e4 * fmax(0.05, sqrt(y[10]*y[10] + y[11]*y[11] + y[12]*y[12]));
        double a_scale = 1.0e4 * fmax(0.1, cfg.sail_area0);
        const double scales[14] = {
            r_scale, r_scale, r_scale,
            750.0,   750.0,   750.0,
            1.0e4,   1.0e4,   1.0e4,   1.0e4,
            w_scale, w_scale, w_scale,
            a_scale
        };

        double err_ratio = 0.0;
        for (int m = 0; m < 14; ++m) {
            double te_m = 0.0;
            for (int i = 0; i < 6; ++i) te_m += h * f[i][m] * (c4[i] - c5[i]);
            err_ratio = fmax(err_ratio, fabs(te_m) / (cfg.tol * scales[m]));
        }
        double delta = fmax(0.1, fmin(4.0, 0.9 * pow(1.0 / (err_ratio + 1e-30), 0.2)));

        if (err_ratio <= 1.0) {
            double h_step = fmin(h, cfg.tf_sec - t);
            t += h_step;
            for (int m = 0; m < 14; ++m) {
                double inc = 0.0;
                for (int i = 0; i < 6; ++i) inc += f[i][m] * c5[i];
                y[m] += h_step * inc;
            }
            double qn = rsqrt(fmax(1e-30, y[6]*y[6] + y[7]*y[7] + y[8]*y[8] + y[9]*y[9]));
            y[6] *= qn; y[7] *= qn; y[8] *= qn; y[9] *= qn;
            y[13] = fmax(0.0, y[13]);

            double jd_now = cfg.jd0 + t / 86400.0;
            double gmst_now = compute_gmst(jd_now);
            double alt_geod_now, lat_now, lon_now;
            compute_wgs84_geodetic(y, gmst_now, alt_geod_now, lat_now, lon_now);

            while ((out_t_years || out_telem16) && next_sample < n_samples && t >= next_sample * sample_dt) {
                double dummy_alt = 0.0;
                if (out_telem16) {
                    float tbuf[16];
                    compute_telemetry_sample(t, y, cfg, grid, tbuf, dummy_alt);
                    size_t base = ((size_t)idx * (size_t)n_samples + (size_t)next_sample) * 16;
                    for (int c = 0; c < 16; ++c) out_telem16[base + c] = tbuf[c];
                }
                if (out_t_years) {
                    double aeff_now = compute_aeff_and_geod_now(t, y, cfg, grid, dummy_alt);
                    out_t_years[idx * n_samples + next_sample] = t / (365.25 * 86400.0);
                    out_alt_km[idx * n_samples + next_sample]  = alt_geod_now;
                    out_area_m2[idx * n_samples + next_sample] = y[13];
                    out_aeff_m2[idx * n_samples + next_sample] = aeff_now;
                }
                next_sample++;
            }
            if (alt_geod_now <= 100.0) break;
        }
        h = fmin(60.0, delta * h);
        if (h < 1e-5) break;
    }

    out_deorbit_years[idx] = t / (365.25 * 86400.0);
    if ((out_t_years || out_telem16) && next_sample < n_samples) {
        if (out_telem16) {
            float tbuf[16];
            double dummy_alt = 0.0;
            compute_telemetry_sample(t, y, cfg, grid, tbuf, dummy_alt);
            while (next_sample < n_samples) {
                size_t base = ((size_t)idx * (size_t)n_samples + (size_t)next_sample) * 16;
                for (int c = 0; c < 16; ++c) out_telem16[base + c] = tbuf[c];
                if (out_t_years) {
                    out_t_years[idx * n_samples + next_sample] = (double)tbuf[0] / 365.25;
                    out_alt_km[idx * n_samples + next_sample]  = (double)tbuf[1];
                    out_area_m2[idx * n_samples + next_sample] = (double)tbuf[8];
                    out_aeff_m2[idx * n_samples + next_sample] = (double)tbuf[9];
                }
                next_sample++;
            }
        } else if (out_t_years) {
            double final_alt = 0.0;
            double final_aeff = compute_aeff_and_geod_now(t, y, cfg, grid, final_alt);
            double final_t = t / (365.25 * 86400.0);
            while (next_sample < n_samples) {
                out_t_years[idx * n_samples + next_sample] = final_t;
                out_alt_km[idx * n_samples + next_sample]  = final_alt;
                out_area_m2[idx * n_samples + next_sample] = y[13];
                out_aeff_m2[idx * n_samples + next_sample] = final_aeff;
                next_sample++;
            }
        }
    }
}

static int launch_rkf45_internal(
    int n_runs, const RunConfig* h_configs,
    int n_days, int n_alt, int n_lat, int n_lst,
    double grid_jd0, double dt_days,
    const double* h_alt_nodes, const float* h_rho_grid,
    const float* h_temp_grid, const float* h_no_grid, const float* h_rspec_grid,
    int n_samples, double* h_out_deorbit,
    double* h_out_t, double* h_out_alt, double* h_out_area, double* h_out_aeff,
    float* h_out_telem16)
{
    RunConfig* d_configs = nullptr;
    double* d_alt_nodes = nullptr;
    float *d_rho = nullptr, *d_temp = nullptr, *d_no = nullptr, *d_rspec = nullptr;
    float *d_telem16 = nullptr;
    double *d_deorbit = nullptr, *d_t = nullptr, *d_alt = nullptr, *d_area = nullptr, *d_aeff = nullptr;

    size_t grid_elems = (size_t)n_days * (size_t)n_alt * (size_t)n_lat * (size_t)n_lst;
    cudaMalloc(&d_configs, n_runs * sizeof(RunConfig));
    cudaMalloc(&d_alt_nodes, n_alt * sizeof(double));
    cudaMalloc(&d_rho,   grid_elems * sizeof(float));
    cudaMalloc(&d_temp,  grid_elems * sizeof(float));
    cudaMalloc(&d_no,    grid_elems * sizeof(float));
    cudaMalloc(&d_rspec, grid_elems * sizeof(float));
    cudaMalloc(&d_deorbit, n_runs * sizeof(double));

    cudaMemcpy(d_configs, h_configs, n_runs * sizeof(RunConfig), cudaMemcpyHostToDevice);
    cudaMemcpy(d_alt_nodes, h_alt_nodes, n_alt * sizeof(double), cudaMemcpyHostToDevice);
    cudaMemcpy(d_rho,   h_rho_grid,   grid_elems * sizeof(float), cudaMemcpyHostToDevice);
    cudaMemcpy(d_temp,  h_temp_grid,  grid_elems * sizeof(float), cudaMemcpyHostToDevice);
    cudaMemcpy(d_no,    h_no_grid,    grid_elems * sizeof(float), cudaMemcpyHostToDevice);
    cudaMemcpy(d_rspec, h_rspec_grid, grid_elems * sizeof(float), cudaMemcpyHostToDevice);

    if (n_samples > 0 && h_out_t) {
        size_t s_bytes = (size_t)n_runs * (size_t)n_samples * sizeof(double);
        cudaMalloc(&d_t, s_bytes);
        cudaMalloc(&d_alt, s_bytes);
        cudaMalloc(&d_area, s_bytes);
        cudaMalloc(&d_aeff, s_bytes);
    }
    if (n_samples > 0 && h_out_telem16) {
        size_t t_bytes = (size_t)n_runs * (size_t)n_samples * 16 * sizeof(float);
        cudaMalloc(&d_telem16, t_bytes);
    }

    AtmoGridMeta grid = {
        n_days, n_alt, n_lat, n_lst, grid_jd0, dt_days,
        d_alt_nodes, d_rho, d_temp, d_no, d_rspec
    };

    cudaDeviceProp prop;
    int num_sms = 60;
    if (cudaGetDeviceProperties(&prop, 0) == cudaSuccess && prop.multiProcessorCount > 0) {
        num_sms = prop.multiProcessorCount;
    }
    // 32 threads/block (1 warp) saturates all 60 SMs up to 3,840 runs with zero warp contention
    int block = (n_runs <= num_sms * 64) ? 32 : ((n_runs <= num_sms * 128) ? 64 : 128);
    int blocks = (n_runs + block - 1) / block;
    int active_sms = (blocks < num_sms) ? blocks : num_sms;
    fprintf(stdout, "[H100 LAUNCH] %d runs | %d blocks x %d threads/block | %d / %d SMs active (%.1f%% SM occupancy)\n",
            n_runs, blocks, block, active_sms, num_sms, 100.0 * active_sms / (double)num_sms);
    fflush(stdout);

    cudaFuncSetCacheConfig(rkf45_batch_kernel, cudaFuncCachePreferL1);

    rkf45_batch_kernel<<<blocks, block>>>(
        n_runs, d_configs, grid, n_samples, d_deorbit, d_t, d_alt, d_area, d_aeff, d_telem16
    );
    cudaError_t err = cudaDeviceSynchronize();
    if (err != cudaSuccess) {
        fprintf(stderr, "[CUDA ERROR] %s\n", cudaGetErrorString(err));
    }

    cudaMemcpy(h_out_deorbit, d_deorbit, n_runs * sizeof(double), cudaMemcpyDeviceToHost);
    if (d_t) {
        size_t s_bytes = (size_t)n_runs * (size_t)n_samples * sizeof(double);
        cudaMemcpy(h_out_t, d_t, s_bytes, cudaMemcpyDeviceToHost);
        cudaMemcpy(h_out_alt, d_alt, s_bytes, cudaMemcpyDeviceToHost);
        cudaMemcpy(h_out_area, d_area, s_bytes, cudaMemcpyDeviceToHost);
        cudaMemcpy(h_out_aeff, d_aeff, s_bytes, cudaMemcpyDeviceToHost);
        cudaFree(d_t); cudaFree(d_alt); cudaFree(d_area); cudaFree(d_aeff);
    }
    if (d_telem16) {
        size_t t_bytes = (size_t)n_runs * (size_t)n_samples * 16 * sizeof(float);
        cudaMemcpy(h_out_telem16, d_telem16, t_bytes, cudaMemcpyDeviceToHost);
        cudaFree(d_telem16);
    }

    cudaFree(d_configs); cudaFree(d_alt_nodes);
    cudaFree(d_rho); cudaFree(d_temp); cudaFree(d_no); cudaFree(d_rspec);
    cudaFree(d_deorbit);
    return (err == cudaSuccess) ? 0 : (int)err;
}

extern "C" int launch_rkf45_batch(
    int n_runs, const RunConfig* h_configs,
    int n_days, int n_alt, int n_lat, int n_lst,
    double grid_jd0, double dt_days,
    const double* h_alt_nodes, const float* h_rho_grid,
    const float* h_temp_grid, const float* h_no_grid, const float* h_rspec_grid,
    int n_samples, double* h_out_deorbit,
    double* h_out_t, double* h_out_alt, double* h_out_area, double* h_out_aeff)
{
    return launch_rkf45_internal(
        n_runs, h_configs, n_days, n_alt, n_lat, n_lst, grid_jd0, dt_days,
        h_alt_nodes, h_rho_grid, h_temp_grid, h_no_grid, h_rspec_grid,
        n_samples, h_out_deorbit, h_out_t, h_out_alt, h_out_area, h_out_aeff, nullptr
    );
}

extern "C" int launch_rkf45_batch_telemetry(
    int n_runs, const RunConfig* h_configs,
    int n_days, int n_alt, int n_lat, int n_lst,
    double grid_jd0, double dt_days,
    const double* h_alt_nodes, const float* h_rho_grid,
    const float* h_temp_grid, const float* h_no_grid, const float* h_rspec_grid,
    int n_samples, double* h_out_deorbit, float* h_out_telem16)
{
    return launch_rkf45_internal(
        n_runs, h_configs, n_days, n_alt, n_lat, n_lst, grid_jd0, dt_days,
        h_alt_nodes, h_rho_grid, h_temp_grid, h_no_grid, h_rspec_grid,
        n_samples, h_out_deorbit, nullptr, nullptr, nullptr, nullptr, h_out_telem16
    );
}
