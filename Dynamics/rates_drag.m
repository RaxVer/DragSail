% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function [a_drag, T_aero] = rates_drag(state, jd, sc, R_body2eci, GMST_in, rho_in, T_atm_in)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Computes the acceleration and torque due to atmospheric drag.
    Uses the Sentman Free-Molecular Flow model for C_D.

    Inputs
    ------
    state      : 6x1 to 14x1 spacecraft state vector
    jd         : Julian Date
    sc         : Spacecraft structure
    R_body2eci : (Optional) Precomputed 3x3 Body-to-ECI rotation matrix
    GMST_in    : (Optional) Precomputed GMST angle (rad)
    rho_in     : (Optional) Precomputed atmospheric density (kg/m^3)
    T_atm_in   : (Optional) Precomputed atmospheric temperature (K)

    Output
    ------
    a_drag     : 3x1 drag acceleration vector (km/s^2)
    T_aero     : 3x1 aerodynamic torque vector (Nm)
%}
% ------------------------------------------------------------------------

%% Earth constants
omega_z = 7.292115e-5; % rad/s

r = state(1:3);
v = state(4:6);

%% Atmospheric density and temperature
if nargin >= 7 && ~isempty(rho_in) && ~isempty(T_atm_in)
    rho = rho_in;
    T_atm = T_atm_in;
elseif nargin >= 5 && ~isempty(GMST_in)
    [rho, T_atm] = atmosphere(r, jd, GMST_in);
else
    [rho, T_atm] = atmosphere(r, jd);
end

%% Velocity of rotating atmosphere (ECI): v_atm = [0; 0; omega_z] x r
v_rel = [v(1) + omega_z * r(2);
         v(2) - omega_z * r(1);
         v(3)];
v_rel_mag = sqrt(v_rel(1)^2 + v_rel(2)^2 + v_rel(3)^2);

if v_rel_mag < eps
    a_drag = [0;0;0];
    T_aero = [0;0;0];
    return
end

u_wind = v_rel / v_rel_mag;
if nargin < 4 || isempty(R_body2eci)
    R_body2eci = get_attitude(state, sc);
end

%% Project Area and Sentman Drag Model
% Angle of attack cosines in Body frame: |R_body2eci' * u_wind|
cos_alpha = abs(R_body2eci' * u_wind);
cos_alpha_x = cos_alpha(1);
cos_alpha_y = cos_alpha(2);
cos_alpha_z = cos_alpha(3);

% Sentman Gas-Surface Interaction (GSI) parameters
v_rel_m = v_rel * 1000.0;
v_mag_m = v_rel_mag * 1000.0;

R_specific = 287.058; % J/(kg K)
s = v_mag_m / sqrt(2.0 * R_specific * T_atm);
T_wall = 300.0; % Constant 300K satellite body temperature

inv_s2 = 1.0 / (s * s);
two_s2_plus_1 = 2.0 * s * s + 1.0;
two_s_inv_sqrt_pi = (2.0 * s) / sqrt(pi);
thermal_term = (sqrt(pi) / s) * sqrt(T_wall / T_atm);

% Sentman equation for C_D based on flow incidence (ca = cos_alpha)
sentman_Cd = @(ca) ...
    inv_s2 * (two_s2_plus_1 * erf(s * ca) + two_s_inv_sqrt_pi * ca * exp(-(s * ca)^2)) ...
    + thermal_term * (ca * ca);

sail_area = 0.0;

% --- Effective Area Logic ---
if isfield(sc, 'attitude_mode') && strcmpi(sc.attitude_mode, 'tumbling') && length(state) < 10
    % SECULAR 3-DOF TUMBLING MODE
    A_eff_body = 2.0 * (sc.areas.face_x + sc.areas.face_y + sc.areas.face_z) / 4.0;
    Cd_avg = sentman_Cd(0.5);
    A_Cd_body = A_eff_body * Cd_avg;
    
    if isfield(sc, 'sail') && sc.sail.is_deployed
        if length(state) >= 14
            sail_area = max(0.0, state(14));
        else
            sail_area = max(0.0, sc.sail.area);
        end
        A_eff_sail = 2.0 * sail_area / 4.0;
        A_Cd_body = A_Cd_body + A_eff_sail * Cd_avg;
    end
else
    % HIGH-FIDELITY 6-DOF MODE or FIXED ATTITUDE
    Cd_x = sentman_Cd(cos_alpha_x);
    Cd_y = sentman_Cd(cos_alpha_y);
    Cd_z = sentman_Cd(cos_alpha_z);

    % Effective Drag Area * Cd (when the rear drag sail is deployed, the 1U
    % X-face hub is physically overlapped by the sail center, and the side
    % bus faces are geometrically wake-shielded at low angles of attack)
    if isfield(sc, 'sail') && sc.sail.is_deployed
        sin2_alpha_x = max(0.0, 1.0 - cos_alpha_x * cos_alpha_x);
        A_Cd_body = sin2_alpha_x * (sc.areas.face_y * cos_alpha_y * Cd_y + ...
                                    sc.areas.face_z * cos_alpha_z * Cd_z);
    else
        A_Cd_body = sc.areas.face_x * cos_alpha_x * Cd_x + ...
                    sc.areas.face_y * cos_alpha_y * Cd_y + ...
                    sc.areas.face_z * cos_alpha_z * Cd_z;
    end

    % Add sail area if deployed
    if isfield(sc, 'sail') && sc.sail.is_deployed
        if length(state) >= 14
            nominal_sail_area = max(0.0, state(14)); % Clamp at 0 to prevent negative-area thrust
        else
            nominal_sail_area = max(0.0, sc.sail.area);
        end
        
        if nominal_sail_area > 0.0
            % --- Material Warping & Billowing Model ---
            E = 2.5e9; % Kapton baseline
            if isfield(sc.sail, 'material')
                if isfield(sc.sail.material, 'youngs_modulus')
                    E = sc.sail.material.youngs_modulus;
                elseif isfield(sc.sail.material, 'name')
                    mat_name = lower(sc.sail.material.name);
                    if contains(mat_name, 'kapton')
                        E = 2.5e9;
                    elseif contains(mat_name, 'mylar')
                        E = 3.5e9;
                    elseif contains(mat_name, 'cp1')
                        E = 1.0e9;
                    elseif contains(mat_name, 'teflon')
                        E = 0.5e9;
                    end
                end
            end
            
            if isfield(sc, 'warp_multiplier')
                E = E * sc.warp_multiplier;
            end
            
            local_rho = rho;
            if isfield(sc, 'weather_multiplier')
                local_rho = rho * sc.weather_multiplier;
            end
            P_dyn = 0.5 * local_rho * (v_mag_m * v_mag_m);
            
            K_warp = 2e6; % Calibrated structural factor for 4m^2 unsupported membrane
            warp_reduction_factor = max(0.75, 1.0 - K_warp * (P_dyn / E));

            % Segmented 4-panel shuttlecock dihedral & stowage fold crease factor
            dihedral_factor = 0.90;
            if isfield(sc.sail, 'dihedral_factor') && ~isempty(sc.sail.dihedral_factor)
                dihedral_factor = sc.sail.dihedral_factor;
            end
            
            sail_area = nominal_sail_area * warp_reduction_factor * dihedral_factor;
            
            Cd_sail = Cd_x; % Sail normal is aligned with X in Body frame
            A_Cd_body = A_Cd_body + sail_area * cos_alpha_x * Cd_sail;
        end
    end
end

%% Drag acceleration (m/s^2)
final_rho = rho;
if isfield(sc, 'weather_multiplier')
    final_rho = rho * sc.weather_multiplier;
end
a_drag_m = -0.5 * final_rho * (A_Cd_body / sc.mass) * v_mag_m * v_rel_m;
a_drag = a_drag_m / 1000.0; % Convert back to km/s^2

%% Aerodynamic Torque Calculation
T_aero = [0; 0; 0];
if isfield(sc, 'sail') && sc.sail.is_deployed && sail_area > 0.0
    F_drag_eci = sc.mass * a_drag_m;
    F_drag_body = R_body2eci' * F_drag_eci;
    
    r_cp_x = -0.17; % Default back position
    if isfield(sc.sail, 'position')
        if strcmpi(sc.sail.position, 'front')
            r_cp_x = 0.17;
        elseif strcmpi(sc.sail.position, 'middle')
            r_cp_x = 0.0;
        end
    end
    
    % Fast inline cross([r_cp_x; 0; 0], F_drag_body)
    T_aero = [0.0;
              -r_cp_x * F_drag_body(3);
               r_cp_x * F_drag_body(2)];
end

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
