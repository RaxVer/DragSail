% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function a_SRP = rates_SRP(state, jd, sc)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Computes the acceleration due to Solar Radiation Pressure (SRP)
    using dynamic projected areas based on satellite attitude.

    Inputs
    ------
    state   : 6x1 spacecraft state vector
              [x; y; z; vx; vy; vz]

    jd      : Julian Date

    sc      : Spacecraft structure containing mass, Cr, and geometry

    Output
    ------
    a_SRP   : 3x1 Solar Radiation Pressure acceleration (km/s^2)

    Notes
    -----
    - Uses Curtis solar_position.m
    - Uses the Cannonball spacecraft model
    - Automatically accounts for Earth's cylindrical shadow
      using eclipse.m

    Units
    -----
    Position      : km
    Velocity      : km/s
    Acceleration  : km/s^2
%}
% ------------------------------------------------------------------------

%% Check for Earth's shadow (Fractional Illumination)

nu = eclipse(state, jd);

if nu == 0

    a_SRP = [0;0;0];
    return

end

%% Solar radiation pressure at 1 AU

P0 = 4.56e-6;                 % N/m^2

%% Spacecraft position

r = state(1:3);

%% Sun position

[~,~,r_S] = solar_position(jd);
r_S = r_S(:);

%% Vector from Sun to spacecraft

r_SC = r - r_S;

%% Distance from Sun

d = norm(r_SC);

%% Unit vector from Sun to spacecraft

u = r_SC / d;

%% Calculate Dynamic Projected Area

% Direction vector of the sunlight (ECI)
u_sun = -u; % Vector pointing from spacecraft TO sun

attitude_mode = 'stable';
if isfield(sc, 'sail') && sc.sail.is_deployed
    attitude_mode = 'aerostable';
end
if isfield(sc, 'attitude_mode')
    attitude_mode = sc.attitude_mode;
end

if strcmpi(attitude_mode, 'tumbling')
    % Cauchy's Theorem for random tumbling
    total_surface_area = 2 * (sc.areas.face_x + sc.areas.face_y + sc.areas.face_z);
    if isfield(sc, 'sail') && sc.sail.is_deployed
        total_surface_area = total_surface_area + 2 * sc.sail.area;
    end
    A_eff = total_surface_area / 4;
else
    % Default body attitude
    R_body2eci = get_attitude(state, sc);
    
    % Original projection logic
    if strcmpi(attitude_mode, 'aerostable')
        % Assumes it's velocity-aligned, not sun-aligned
        v_rel = state(4:6); % simplified for SRP projection
        x_vvlh = v_rel / norm(v_rel);
        h_vec = cross(state(1:3), state(4:6));
        y_vvlh = h_vec / norm(h_vec);
        z_vvlh = cross(x_vvlh, y_vvlh);
        R_body2eci = [x_vvlh(:), y_vvlh(:), z_vvlh(:)];
    end

    n_x = [1; 0; 0]; n_y = [0; 1; 0]; n_z = [0; 0; 1];
    N_x = R_body2eci * n_x; N_y = R_body2eci * n_y; N_z = R_body2eci * n_z;

    proj_x = abs(dot(N_x, u_sun));
    proj_y = abs(dot(N_y, u_sun));
    proj_z = abs(dot(N_z, u_sun));

    A_eff = sc.areas.face_x * proj_x + sc.areas.face_y * proj_y + sc.areas.face_z * proj_z;
    
    if isfield(sc, 'sail') && sc.sail.is_deployed && strcmpi(attitude_mode, 'aerostable')
        % Sail is perpendicular to X axis, so it projects via proj_x
        A_eff = A_eff + sc.sail.area * proj_x;
    end
end

%% Astronomical Unit

AU = 149597870.700;           % km

%% Solar radiation pressure at spacecraft

P = P0 * (AU/d)^2;

%% SRP acceleration (m/s^2)

% Scale the final force by the fractional illumination (nu)
a_SRP_m = nu * P * sc.Cr * A_eff / sc.mass * u;

%% Convert to km/s^2

a_SRP = a_SRP_m / 1000;

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
