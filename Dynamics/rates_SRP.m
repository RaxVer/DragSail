% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function [a_SRP, T_SRP] = rates_SRP(state, jd, sc, R_body2eci, r_S_in)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Computes the acceleration and torque due to Solar Radiation Pressure (SRP)
    using dynamic projected areas based on satellite attitude.

    Inputs
    ------
    state      : 6x1 to 14x1 spacecraft state vector
    jd         : Julian Date
    sc         : Spacecraft structure
    R_body2eci : (Optional) Precomputed 3x3 Body-to-ECI rotation matrix
    r_S_in     : (Optional) Precomputed 3x1 Sun position vector in ECI (km)

    Output
    ------
    a_SRP      : 3x1 Solar Radiation Pressure acceleration (km/s^2)
    T_SRP      : 3x1 Solar Radiation Pressure torque (Nm)
%}
% ------------------------------------------------------------------------

%% Sun position
if nargin >= 5 && ~isempty(r_S_in)
    r_S = r_S_in(:);
else
    [~,~,r_S] = solar_position(jd);
    r_S = r_S(:);
end

%% Check for Earth's shadow (Fractional Illumination)
nu = eclipse(state, jd, r_S);

if nu == 0
    a_SRP = [0;0;0];
    T_SRP = [0;0;0];
    return
end

%% Solar radiation pressure at 1 AU
P0 = 4.56e-6;                 % N/m^2

r = state(1:3);
r_SC = r - r_S;
d = norm(r_SC);
u = r_SC / d;

%% Calculate Dynamic Projected Area
u_sun = -u; % Vector pointing from spacecraft TO sun

if nargin < 4 || isempty(R_body2eci)
    R_body2eci = get_attitude(state, sc);
end

proj = abs(R_body2eci' * u_sun);
proj_x = proj(1);
proj_y = proj(2);
proj_z = proj(3);

A_eff = sc.areas.face_x * proj_x + sc.areas.face_y * proj_y + sc.areas.face_z * proj_z;

sail_area = 0.0;
if isfield(sc, 'sail') && sc.sail.is_deployed
    if length(state) >= 14
        sail_area = max(0.0, state(14));
    else
        sail_area = max(0.0, sc.sail.area);
    end
    A_eff = A_eff + sail_area * proj_x;
end

%% Astronomical Unit
AU = 149597870.700;           % km

%% Thermal-Optical Degradation Model
Cr_dynamic = sc.Cr;
if isfield(sc, 'sail') && sc.sail.is_deployed && length(state) >= 14 && sc.sail.area > 0
    degradation_ratio = max(0.0, min(1.0, sail_area / sc.sail.area));
    
    darkening_factor = 0.15; % Base 15% reduction in reflectivity over lifetime
    if isfield(sc.sail, 'material')
        if isfield(sc.sail.material, 'uv_darkening')
            darkening_factor = sc.sail.material.uv_darkening;
        elseif isfield(sc.sail.material, 'name')
            mat_name = lower(sc.sail.material.name);
            if contains(mat_name, 'kapton')
                darkening_factor = 0.20;
            elseif contains(mat_name, 'mylar')
                darkening_factor = 0.10;
            elseif contains(mat_name, 'teflon')
                darkening_factor = 0.05;
            end
        end
    end
    
    Cr_dynamic = sc.Cr * (1.0 - darkening_factor * (1.0 - degradation_ratio));
end

%% Solar radiation pressure at spacecraft
P = P0 * (AU / d)^2;

%% SRP acceleration (m/s^2)
a_SRP_m = (nu * P * Cr_dynamic * A_eff / sc.mass) * u;

%% Convert to km/s^2
a_SRP = a_SRP_m / 1000.0;

%% SRP Torque Calculation
T_SRP = [0; 0; 0];
if isfield(sc, 'sail') && sc.sail.is_deployed && sail_area > 0.0
    F_SRP_eci = sc.mass * a_SRP_m;
    F_SRP_body = R_body2eci' * F_SRP_eci;
    
    r_cp_x = -0.17; % Default back position
    if isfield(sc.sail, 'position')
        if strcmpi(sc.sail.position, 'front')
            r_cp_x = 0.17;
        elseif strcmpi(sc.sail.position, 'middle')
            r_cp_x = 0.0;
        end
    end
    
    T_SRP = [0.0;
             -r_cp_x * F_SRP_body(3);
              r_cp_x * F_SRP_body(2)];
end

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
