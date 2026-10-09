% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function [a_SRP, T_SRP] = rates_SRP(state, jd, sc)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Computes the acceleration and torque due to Solar Radiation Pressure (SRP)
    using dynamic projected areas based on satellite attitude.

    Inputs
    ------
    state   : 6x1 to 14x1 spacecraft state vector
    jd      : Julian Date
    sc      : Spacecraft structure

    Output
    ------
    a_SRP   : 3x1 Solar Radiation Pressure acceleration (km/s^2)
    T_SRP   : 3x1 Solar Radiation Pressure torque (Nm)
%}
% ------------------------------------------------------------------------

%% Check for Earth's shadow (Fractional Illumination)
nu = eclipse(state, jd);

if nu == 0
    a_SRP = [0;0;0];
    T_SRP = [0;0;0];
    return
end

%% Solar radiation pressure at 1 AU
P0 = 4.56e-6;                 % N/m^2

%% Sun position
r = state(1:3);
[~,~,r_S] = solar_position(jd);
r_S = r_S(:);
r_SC = r - r_S;
d = norm(r_SC);
u = r_SC / d;

%% Calculate Dynamic Projected Area
% Direction vector of the sunlight (ECI)
u_sun = -u; % Vector pointing from spacecraft TO sun

R_body2eci = get_attitude(state, sc);

n_x = [1; 0; 0]; n_y = [0; 1; 0]; n_z = [0; 0; 1];
N_x = R_body2eci * n_x; N_y = R_body2eci * n_y; N_z = R_body2eci * n_z;

proj_x = abs(dot(N_x, u_sun));
proj_y = abs(dot(N_y, u_sun));
proj_z = abs(dot(N_z, u_sun));

A_eff = sc.areas.face_x * proj_x + sc.areas.face_y * proj_y + sc.areas.face_z * proj_z;

if isfield(sc, 'sail') && sc.sail.is_deployed
    if length(state) >= 14
        sail_area = state(14);
    else
        sail_area = sc.sail.area;
    end
    % Sail is perpendicular to X axis, so it projects via proj_x
    A_eff = A_eff + sail_area * proj_x;
end

%% Astronomical Unit
AU = 149597870.700;           % km

%% Thermal-Optical Degradation Model
% As Kapton/Mylar degrade in LEO via UV and ATOX, they darken.
% Absorptivity (\alpha) increases, meaning Reflectivity decreases.
% This reduces the effective SRP momentum transfer coefficient (C_R).
Cr_dynamic = sc.Cr;
if isfield(sc, 'sail') && sc.sail.is_deployed && length(state) >= 14
    degradation_ratio = state(14) / sc.sail.area;
    
    % Optical darkening coefficient based on material
    darkening_factor = 0.15; % Base 15% reduction in reflectivity over lifetime
    if isfield(sc.sail, 'material') && isfield(sc.sail.material, 'name')
        mat_name = lower(sc.sail.material.name);
        if contains(mat_name, 'kapton')
            darkening_factor = 0.20; % Kapton darkens more aggressively under UV
        elseif contains(mat_name, 'mylar')
            darkening_factor = 0.10; % Mylar maintains optical properties slightly better
        end
    end
    
    % Reflectivity decreases as the sail erodes (proxy for UV exposure time)
    Cr_dynamic = sc.Cr * (1 - darkening_factor * (1 - degradation_ratio));
end

%% Solar radiation pressure at spacecraft
P = P0 * (AU/d)^2;

%% SRP acceleration (m/s^2)
a_SRP_m = nu * P * Cr_dynamic * A_eff / sc.mass * u;

%% Convert to km/s^2
a_SRP = a_SRP_m / 1000;

%% SRP Torque Calculation
T_SRP = [0; 0; 0];
if isfield(sc, 'sail') && sc.sail.is_deployed
    % ECI SRP Force vector (Newtons)
    F_SRP_eci = sc.mass * a_SRP_m;
    
    % Rotate force into the satellite's Body Frame
    F_SRP_body = R_body2eci' * F_SRP_eci;
    
    % Center of Pressure (r_cp)
    r_cp = [-0.17; 0; 0]; % Default back position
    if isfield(sc.sail, 'position')
        if strcmpi(sc.sail.position, 'front')
            r_cp = [0.17; 0; 0];
        elseif strcmpi(sc.sail.position, 'middle')
            r_cp = [0; 0; 0];
        end
    end
    
    % SRP Torque (Nm) = r_cp x F_SRP
    T_SRP = cross(r_cp, F_SRP_body);
end

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
