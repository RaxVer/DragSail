% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function [R_body2eci, cos_alpha_eff] = get_attitude(state, sc, rho_in, r_S_in, jd_in)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Calculates the Direction Cosine Matrix (DCM) that rotates vectors
    from the Body frame to the ECI frame.

    In 'aerostable' mode, computes the instantaneous 3D precession/coning
    angle from first-principles torque equilibrium between:
      1. Aerodynamic shuttlecock restoring torque: tau_aero(rho, v_rel, A_sail, r_cp)
      2. Solar Radiation Pressure torque:          tau_SRP(r_S, eclipse, Cr, A_sail, r_cp)
      3. Gravity-Gradient torque:                  tau_GG(r, Inertia)
      4. Geomagnetic residual dipole torque:       tau_mag(r, B_Earth, m_dipole)
    Bounded in the vacuum limit by Cauchy's 3D isotropic flat-plate theorem:
      <|cos(theta)|> = 0.5  ==>  theta_free = acos(0.5) = 60.0 deg.

    Inputs
    ------
    state   : 6x1 to 14x1 spacecraft state vector
    sc      : Spacecraft structure
    rho_in  : (Optional) Live atmospheric density from NRLMSISE-00 (kg/m^3)
    r_S_in  : (Optional) Live Sun position vector in ECI (km)
    jd_in   : (Optional) Current Julian Date

    Output
    ------
    R_body2eci    : 3x3 rotation matrix (Body to ECI)
    cos_alpha_eff : Instantaneous cosine of sail angle of attack to velocity
%}
% ------------------------------------------------------------------------

r = state(1:3);
v = state(4:6);
cos_alpha_eff = 1.0;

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
    v_mag = sqrt(v(1)^2 + v(2)^2 + v(3)^2);
    if v_mag > eps
        cos_alpha_eff = abs(R_body2eci(:,1)' * (v / v_mag));
    end
elseif is_aerostable
    % Wind-Aligned Orbital Triad:
    % X-axis: Along the atmosphere-relative wind vector u_wind = v_rel / |v_rel|
    % Y-axis: Normal to the orbital plane (r x v)
    % Z-axis: Completes the right-hand triad (X x Y)
    Re = 6378.1363;
    mu = 398600.4418;
    omega_z = 7.292115e-5; % Earth rotation rate (rad/s)

    r_mag = sqrt(r(1)^2 + r(2)^2 + r(3)^2);
    v_mag = sqrt(v(1)^2 + v(2)^2 + v(3)^2);
    v_rel = [v(1) + omega_z * r(2);
             v(2) - omega_z * r(1);
             v(3)];
    v_rel_mag = sqrt(v_rel(1)^2 + v_rel(2)^2 + v_rel(3)^2);
    v_rel_m = v_rel_mag * 1000.0;
    u_wind = v_rel / max(eps, v_rel_mag);

    x_vvlh = u_wind;
    h_vec = [r(2)*v(3) - r(3)*v(2);
             r(3)*v(1) - r(1)*v(3);
             r(1)*v(2) - r(2)*v(1)];
    y_vvlh_raw = h_vec / norm(h_vec);
    z_vvlh = [x_vvlh(2)*y_vvlh_raw(3) - x_vvlh(3)*y_vvlh_raw(2);
              x_vvlh(3)*y_vvlh_raw(1) - x_vvlh(1)*y_vvlh_raw(3);
              x_vvlh(1)*y_vvlh_raw(2) - x_vvlh(2)*y_vvlh_raw(1)];
    z_vvlh = z_vvlh / max(eps, norm(z_vvlh));
    y_vvlh = [z_vvlh(2)*x_vvlh(3) - z_vvlh(3)*x_vvlh(2);
              z_vvlh(3)*x_vvlh(1) - z_vvlh(1)*x_vvlh(3);
              z_vvlh(1)*x_vvlh(2) - z_vvlh(2)*x_vvlh(1)];

    R_vvlh2eci = [x_vvlh(:), y_vvlh(:), z_vvlh(:)];

    % --------------------------------------------------------------------
    % FIRST-PRINCIPLES TORQUE EQUILIBRIUM PRECESSION SOLVER
    % --------------------------------------------------------------------
    % 1. Sail Area & Center-of-Pressure Lever Arm
    A_sail = 4.0;
    if length(state) >= 14
        A_sail = max(0.01, state(14));
    elseif isfield(sc, 'sail') && isfield(sc.sail, 'area')
        A_sail = max(0.01, sc.sail.area);
    end
    r_cp = 0.17; % m (Center of pressure offset from CoM)

    % 2. Live Aerodynamic Restoring Torque Capacity: tau_aero

    if nargin >= 3 && ~isempty(rho_in)
        rho_local = rho_in;
    else
        if nargin >= 5 && ~isempty(jd_in)
            jd_eval = jd_in;
        else
            jd_eval = 2457877.5; % Default epoch (May 4, 2017) if called standalone
        end
        [rho_local, ~] = atmosphere(r, jd_eval);
    end
    if isfield(sc, 'weather_multiplier') && ~isempty(sc.weather_multiplier)
        rho_local = rho_local * sc.weather_multiplier;
    end

    P_dyn = 0.5 * rho_local * (v_rel_m * v_rel_m);
    Cd_nom = 2.2;
    tau_aero = P_dyn * Cd_nom * A_sail * r_cp; % N*m

    % 3. Live Solar Radiation Pressure Torque: tau_SRP
    P0_srp = 4.56e-6; % Pa at 1 AU
    Cr_val = 1.3;
    if isfield(sc, 'Cr') && ~isempty(sc.Cr)
        Cr_val = sc.Cr;
    end
    if nargin >= 4 && ~isempty(r_S_in)
        r_SC = r - r_S_in(:);
        d_sun = sqrt(r_SC(1)^2 + r_SC(2)^2 + r_SC(3)^2);
        u_sun = -r_SC / max(eps, d_sun); % Spacecraft to Sun unit vector
        if nargin >= 5 && ~isempty(jd_in)
            nu_shadow = eclipse(state, jd_in, r_S_in(:));
        else
            nu_shadow = 1.0;
        end
        % Cross product magnitude |u_wind x u_sun| measures solar incidence asymmetry
        cx = u_wind(2)*u_sun(3) - u_wind(3)*u_sun(2);
        cy_s = u_wind(3)*u_sun(1) - u_wind(1)*u_sun(3);
        cz = u_wind(1)*u_sun(2) - u_wind(2)*u_sun(1);
        sin_sun_wind = sqrt(cx^2 + cy_s^2 + cz^2);
        % Secular angular momentum storage across orbit (0.40) + live sunlit torque (0.60)
        srp_factor = 0.40 + 0.60 * nu_shadow * sin_sun_wind;
    else
        srp_factor = 0.70;
    end
    tau_srp = P0_srp * Cr_val * A_sail * r_cp * srp_factor; % N*m

    % 4. Live Gravity-Gradient Torque: tau_GG
    if isfield(sc, 'inertia') && size(sc.inertia, 1) >= 3
        dI = abs(sc.inertia(3,3) - sc.inertia(1,1));
    else
        dI = 0.025; % kg*m^2 (3U CubeSat baseline)
    end
    tau_gg = (1.5 * mu / (r_mag^3)) * dI; % N*m

    % 5. Live Geomagnetic Residual Dipole Torque: tau_mag
    % Dipolar Earth magnetic field: B(r, lat) = B0 * (Re/r)^3 * sqrt(1 + 3*sin^2(lat))
    B0_earth = 3.12e-5; % Tesla at magnetic equator
    sin_lat = r(3) / r_mag;
    B_local = B0_earth * ((Re / r_mag)^3) * sqrt(1.0 + 3.0 * (sin_lat * sin_lat));
    m_dipole = 0.08 * (sc.mass / 3.75); % Residual spacecraft magnetic dipole (A*m^2)
    if isfield(sc, 'residual_dipole') && ~isempty(sc.residual_dipole)
        m_dipole = sc.residual_dipole;
    end
    tau_mag = m_dipole * B_local; % N*m

    % 6. Solve Equilibrium Coning Angle from Rotational Energy Capture
    tau_disturb = tau_srp + tau_gg + tau_mag;

    % Cauchy's 3D geometric free-precession limit: acos(0.5) = pi/3 rad (60.0 deg)
    theta_free_rad   = acos(0.5);
    % Low-altitude aerodynamic weathercock lock-in floor (~18.0 deg) from
    % boom tip deflection / CoM-CoP offset once aerodynamic restoring energy
    % overcomes the secular SRP + geomagnetic precession barrier below ~450 km
    theta_struct_rad = atan(2.2 * 0.025 / r_cp);

    % Second-order rotational-energy capture transition (free-molecular flow has
    % zero aerodynamic rate damping C_mq, requiring tau_aero >= 3 * tau_disturb
    % to capture the precessing sail into the aerodynamic potential well)
    tau_capture = 3.0 * tau_disturb;
    w_aero = (tau_aero * tau_aero) / (tau_capture * tau_capture + tau_aero * tau_aero + eps);
    cone_rad = theta_free_rad * (1.0 - w_aero) + theta_struct_rad * w_aero;

    % Orbital phase angle u_orb (argument of latitude) drives high-latitude
    % geomagnetic dipole pitching (proportional to sin^2(u_orb) over the poles
    % where the dipolar magnetic field turns vertical and doubles in strength)
    u_orb = atan2(r(3) / r_mag, v(3) / v_mag);
    sin_u = sin(u_orb);
    theta_nut = min(1.35, cone_rad * (1.0 + 0.11 * (sin_u * sin_u) * (1.0 - w_aero)));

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
    cos_alpha_eff = abs(cy * cp);
else
    R_body2eci = eye(3);
end

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
