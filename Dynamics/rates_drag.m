% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function [a_drag, T_aero] = rates_drag(state, jd, sc)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Computes the acceleration and torque due to atmospheric drag.
    Uses the Sentman Free-Molecular Flow model for C_D.

    Inputs
    ------
    state   : 6x1 to 14x1 spacecraft state vector
    jd      : Julian Date
    sc      : Spacecraft structure

    Output
    ------
    a_drag  : 3x1 drag acceleration vector (km/s^2)
    T_aero  : 3x1 aerodynamic torque vector (Nm)
%}
% ------------------------------------------------------------------------

%% Earth constants
Re = 6378.1363;              % km
omega = [0;0;7.292115e-5];  % rad/s

r = state(1:3);
v = state(4:6);

%% Atmospheric density and temperature
[rho, T_atm] = atmosphere(r, jd);

%% Velocity of rotating atmosphere (ECI)
v_atm = cross(omega, r);     
v_rel = v - v_atm;
v_rel_mag = norm(v_rel);

if v_rel_mag < eps
    a_drag = [0;0;0];
    T_aero = [0;0;0];
    return
end

u_wind = v_rel / v_rel_mag;
R_body2eci = get_attitude(state, sc);

%% Project Area and Sentman Drag Model
% Body frame face normals
n_x = [1; 0; 0]; n_y = [0; 1; 0]; n_z = [0; 0; 1];

% Rotate normals to ECI
N_x = R_body2eci * n_x; 
N_y = R_body2eci * n_y; 
N_z = R_body2eci * n_z;

% Angle of attack (cosine of angle between normal and wind)
% Flow hitting the face means dot product is > 0
cos_alpha_x = abs(dot(N_x, u_wind));
cos_alpha_y = abs(dot(N_y, u_wind));
cos_alpha_z = abs(dot(N_z, u_wind));

% Sentman Gas-Surface Interaction (GSI) parameters
v_rel_m = v_rel * 1000;
v_mag_m = v_rel_mag * 1000;

R_specific = 287.058; % J/(kg K)
s = v_mag_m / sqrt(2 * R_specific * T_atm);
T_wall = 300; % Assume constant 300K satellite body temperature

% Sentman equation for C_D based on flow incidence (cos_alpha)
% Note: In literature, theta is angle to surface, so sin(theta) = cos(alpha)
sentman_Cd = @(cos_alpha) ...
    (1 / s^2) * ((2*s^2 + 1)*erf(s*cos_alpha) + (2*s*cos_alpha/sqrt(pi))*exp(-s^2*cos_alpha^2)) ...
    + (sqrt(pi)/s)*cos_alpha^2*sqrt(T_wall/T_atm);

% --- Effective Area Logic ---
if isfield(sc, 'attitude_mode') && strcmpi(sc.attitude_mode, 'tumbling') && length(state) < 10
    % SECULAR 3-DOF TUMBLING MODE
    % For secular engine, wobble isn't resolved. We use Cauchy's spherical average area.
    A_eff_body = 2 * (sc.areas.face_x + sc.areas.face_y + sc.areas.face_z) / 4;
    Cd_avg = sentman_Cd(0.5); % Spherical average equivalent for random incidence
    
    A_Cd_body = A_eff_body * Cd_avg;
    
    if isfield(sc, 'sail') && sc.sail.is_deployed
        if length(state) >= 14
            sail_area = state(14); 
        else
            sail_area = sc.sail.area;
        end
        % Sail has two sides, total surface area is 2 * sail_area. Average is 2 * sail_area / 4.
        A_eff_sail = 2 * sail_area / 4;
        A_Cd_body = A_Cd_body + A_eff_sail * Cd_avg;
    end
else
    % HIGH-FIDELITY 6-DOF MODE or FIXED ATTITUDE
    Cd_x = sentman_Cd(cos_alpha_x);
    Cd_y = sentman_Cd(cos_alpha_y);
    Cd_z = sentman_Cd(cos_alpha_z);

    % Effective Drag Area * Cd
    A_Cd_body = sc.areas.face_x * cos_alpha_x * Cd_x + ...
                sc.areas.face_y * cos_alpha_y * Cd_y + ...
                sc.areas.face_z * cos_alpha_z * Cd_z;

    % Add sail area if deployed
    if isfield(sc, 'sail') && sc.sail.is_deployed
        % Sail normal is aligned with X in Body frame
        if length(state) >= 14
            nominal_sail_area = state(14); % True area from degradation
        else
            nominal_sail_area = sc.sail.area;
        end
        
        % --- Material Warping & Billowing Model ---
        % Young's modulus (E) in Pascals
        E = 2.5e9; % Kapton baseline
        if isfield(sc.sail, 'material') && isfield(sc.sail.material, 'name')
            mat_name = lower(sc.sail.material.name);
            if contains(mat_name, 'kapton')
                E = 2.5e9; % 2.5 GPa
            elseif contains(mat_name, 'mylar')
                E = 3.5e9; % 3.5 GPa (stiffer, but CTE issues exist)
            elseif contains(mat_name, 'cp1')
                E = 1.0e9; % 1.0 GPa (low stiffness, prone to massive warpage)
            elseif contains(mat_name, 'teflon')
                E = 0.5e9; % 0.5 GPa (very soft)
            end
        end
        
        % Apply Monte Carlo stiffness uncertainty if present
        if isfield(sc, 'warp_multiplier')
            E = E * sc.warp_multiplier;
        end
        
        % Calculate Dynamic Pressure (P_dyn) in N/m^2
        % Apply Monte Carlo weather uncertainty to atmospheric density
        local_rho = rho;
        if isfield(sc, 'weather_multiplier')
            local_rho = rho * sc.weather_multiplier;
        end
        P_dyn = 0.5 * local_rho * v_mag_m^2; 
        
        % Empirical billowing factor (K_warp)
        % Sail bowls backward under pressure, reducing frontal projected area.
        % Reduces area inversely proportional to material stiffness (E).
        K_warp = 2e6; % Calibrated structural factor for 4m^2 unsupported membrane
        warp_reduction_factor = max(0.75, 1 - K_warp * (P_dyn / E)); 
        
        % Effective sail area after warping
        sail_area = nominal_sail_area * warp_reduction_factor;
        
        % Assume both sides of sail interact
        Cd_sail = sentman_Cd(cos_alpha_x);
        A_Cd_body = A_Cd_body + sail_area * cos_alpha_x * Cd_sail;
    end
end

%% Drag acceleration (m/s^2)
% Apply weather multiplier to final drag acceleration as well
final_rho = rho;
if isfield(sc, 'weather_multiplier')
    final_rho = rho * sc.weather_multiplier;
end
a_drag_m = -0.5 * final_rho * A_Cd_body / sc.mass * v_mag_m * v_rel_m;
a_drag = a_drag_m / 1000; % Convert back to km/s^2

%% Aerodynamic Torque Calculation
T_aero = [0; 0; 0];
if isfield(sc, 'sail') && sc.sail.is_deployed
    % ECI Drag Force vector (Newtons)
    F_drag_eci = sc.mass * a_drag_m;
    
    % Rotate force into the satellite's Body Frame
    F_drag_body = R_body2eci' * F_drag_eci;
    
    % Center of Pressure (r_cp) relative to Center of Mass
    r_cp = [-0.17; 0; 0]; % Default back position
    if isfield(sc.sail, 'position')
        if strcmpi(sc.sail.position, 'front')
            r_cp = [0.17; 0; 0];
        elseif strcmpi(sc.sail.position, 'middle')
            r_cp = [0; 0; 0];
        end
    end
    
    % Aerodynamic Torque (Nm) = r_cp x F_drag
    T_aero = cross(r_cp, F_drag_body);
end

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
