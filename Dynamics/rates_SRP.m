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

%% Check for Earth's shadow

if eclipse(state, jd)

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

% Get rotation matrix from Body to ECI
R_body2eci = get_attitude(state, sc);

% Body frame face normals
n_x = [1; 0; 0];
n_y = [0; 1; 0];
n_z = [0; 0; 1];

% Rotate normals to ECI
N_x = R_body2eci * n_x;
N_y = R_body2eci * n_y;
N_z = R_body2eci * n_z;

% Calculate projection (cosine component) of sun vector against each face
proj_x = abs(dot(N_x, u_sun));
proj_y = abs(dot(N_y, u_sun));
proj_z = abs(dot(N_z, u_sun));

% Effective cross-sectional area
A_eff = sc.areas.face_x * proj_x + ...
        sc.areas.face_y * proj_y + ...
        sc.areas.face_z * proj_z;

%% Astronomical Unit

AU = 149597870.691;           % km

%% Solar radiation pressure at spacecraft

P = P0 * (AU/d)^2;

%% SRP acceleration (m/s^2)

a_SRP_m = P * sc.Cr * A_eff / sc.mass * u;

%% Convert to km/s^2

a_SRP = a_SRP_m / 1000;

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
