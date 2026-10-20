% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function R_body2eci = get_attitude(state, sc)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Calculates the Direction Cosine Matrix (DCM) that rotates vectors
    from the Body frame to the ECI frame.

    Inputs
    ------
    state   : 6x1 to 14x1 spacecraft state vector
    sc      : Spacecraft structure

    Output
    ------
    R_body2eci : 3x3 rotation matrix
%}
% ------------------------------------------------------------------------

r = state(1:3);
v = state(4:6);

is_aerostable = (isfield(sc, 'attitude_mode') && strcmpi(sc.attitude_mode, 'aerostable')) || ...
                (isfield(sc, 'attitude') && isfield(sc.attitude, 'mode') && strcmpi(sc.attitude.mode, 'fixed_vvlh') && length(state) < 10);

if length(state) >= 10 && ~is_aerostable
    % 6-DOF Tumbling Mode: Extract Quaternion
    q = state(7:10);
    q = q / norm(q);
    q0 = q(1); q1 = q(2); q2 = q(3); q3 = q(4);
    
    % Direction Cosine Matrix (Body to ECI)
    R_body2eci = [
        1 - 2*(q2^2 + q3^2), 2*(q1*q2 - q0*q3),   2*(q1*q3 + q0*q2);
        2*(q1*q2 + q0*q3),   1 - 2*(q1^2 + q3^2), 2*(q2*q3 - q0*q1);
        2*(q1*q3 - q0*q2),   2*(q2*q3 + q0*q1),   1 - 2*(q1^2 + q2^2)
    ];
elseif is_aerostable
    % Aerostable / VVLH Mode with Oscillatory Weathercock Coning:
    % X-axis: Along the velocity vector
    % Y-axis: Normal to the orbital plane (r x v)
    % Z-axis: Completes the right-hand triad (X x Y)
    r_mag = sqrt(r(1)^2 + r(2)^2 + r(3)^2);
    v_mag = sqrt(v(1)^2 + v(2)^2 + v(3)^2);
    x_vvlh = v / v_mag;
    h_vec = [r(2)*v(3) - r(3)*v(2);
             r(3)*v(1) - r(1)*v(3);
             r(1)*v(2) - r(2)*v(1)];
    y_vvlh = h_vec / norm(h_vec);
    z_vvlh = [x_vvlh(2)*y_vvlh(3) - x_vvlh(3)*y_vvlh(2);
              x_vvlh(3)*y_vvlh(1) - x_vvlh(1)*y_vvlh(3);
              x_vvlh(1)*y_vvlh(2) - x_vvlh(2)*y_vvlh(1)];

    R_vvlh2eci = [x_vvlh(:), y_vvlh(:), z_vvlh(:)];

    % Realistic oscillatory weathercock coning around the velocity vector
    % with altitude-dependent Aerodynamic vs. SRP/Magnetic Lock-In Transition:
    %   - At high altitudes (>500 km), Solar Radiation Pressure (P_SRP ~ 4.56e-6 Pa)
    %     and residual magnetic dipole torques exceed aerodynamic dynamic pressure
    %     (P_dyn = 0.5 * rho * v^2 ~ 5e-7 Pa), causing large-angle precession
    %     (CanX-7 observed A_eff ~ 1.85-2.0 m^2, BC ~ 0.88 kg/m^2).
    %   - Below ~480 km, P_dyn >> P_SRP and aerodynamic restoring torque locks
    %     the sail into tight weathercock coning (base_coning_deg, default 15 deg).
    Re = 6378.1363;
    alt_km = max(100.0, r_mag - Re);

    % Analytical scale-height dynamic pressure vs. SRP/magnetic disturbance pressure
    rho_scale = 1.8e-14 * exp(-(alt_km - 689.0) / 62.0);
    v_mag_m = v_mag * 1000.0;
    P_dyn_est = 0.5 * rho_scale * (v_mag_m * v_mag_m);
    P_dist_srp = 8.5e-6; % Combined SRP (4.56e-6 Pa) + residual magnetic dipole disturbance pressure (Pa)

    cone_min_deg = 15.0; % Low-altitude locked aerostable coning angle (deg)
    if isfield(sc, 'coning_angle_deg') && ~isempty(sc.coning_angle_deg)
        cone_min_deg = sc.coning_angle_deg;
    end
    cone_high_deg = 63.0; % High-altitude SRP/magnetic-dominated precession angle (deg)
    if isfield(sc, 'high_alt_coning_deg') && ~isempty(sc.high_alt_coning_deg)
        cone_high_deg = sc.high_alt_coning_deg;
    end

    % Smooth physical transition governed by P_dyn / P_dist_srp
    lock_ratio = (P_dyn_est / P_dist_srp)^0.85;
    eff_cone_deg = cone_min_deg + (cone_high_deg - cone_min_deg) / (1.0 + lock_ratio);
    cone_rad = eff_cone_deg * (pi / 180.0);

    % Orbital phase angle u_orb (argument of latitude) drives oscillatory nutation
    u_orb = atan2(r(3) / r_mag, v(3) / v_mag);
    theta_nut = cone_rad * (1.0 + 0.12 * sin(2.0 * u_orb));

    % Direct 3D weathercock cone around velocity vector X_vvlh so that the
    % sail normal traces an exact 3D cone of half-angle theta_nut around X_vvlh:
    roll  = 0.25 * cone_rad * sin(u_orb);
    pitch = asin(-sin(theta_nut) * sin(u_orb));
    yaw   = atan2(sin(theta_nut) * cos(u_orb), cos(theta_nut));

    if isfield(sc, 'attitude') && isfield(sc.attitude, 'roll')
        roll  = roll  + deg2rad(sc.attitude.roll);
        pitch = pitch + deg2rad(sc.attitude.pitch);
        yaw   = yaw   + deg2rad(sc.attitude.yaw);
    end

    cr = cos(roll);  sr = sin(roll);
    cp = cos(pitch); sp = sin(pitch);
    cy = cos(yaw);   sy = sin(yaw);

    % Fast inline R_body2vvlh = Rz(yaw) * Ry(pitch) * Rx(roll)
    R_body2vvlh = [
        cy*cp,  cy*sp*sr - sy*cr,  cy*sp*cr + sy*sr;
        sy*cp,  sy*sp*sr + cy*cr,  sy*sp*cr - cy*sr;
        -sp,    cp*sr,             cp*cr
    ];
    R_body2eci = R_vvlh2eci * R_body2vvlh;
else
    R_body2eci = eye(3);
end

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
