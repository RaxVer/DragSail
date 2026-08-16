% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function a_drag = rates_drag(state, jd, sc)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Computes the acceleration due to atmospheric drag.

    Inputs
    ------
    state   : 6x1 spacecraft state vector
              [x; y; z; vx; vy; vz]

    sc      : Spacecraft structure containing mass, Cd, and geometry

    Output
    ------
    a_drag  : 3x1 drag acceleration vector (km/s^2)

    Notes
    -----
    - Computes ONLY atmospheric drag.
    - Uses the Curtis atmosphere() function.
    - Accounts for Earth's rotation by using the spacecraft
      velocity relative to the rotating atmosphere.

    Units
    -----
    Position      : km
    Velocity      : km/s
    Acceleration  : km/s^2
%}
% ------------------------------------------------------------------------

%% Earth constants

Re = 6378.1363;              % km
omega = [0;0;7.292115e-5];  % rad/s

%% Extract position and velocity

r = state(1:3);
v = state(4:6);

%% Altitude above Earth's surface

h = norm(r) - Re;

%% Atmospheric density

rho = atmosphere(r, jd);         % kg/m^3

%% Velocity of rotating atmosphere (ECI)

v_atm = cross(omega, r);     % km/s

%% Relative velocity

v_rel = v - v_atm;

v_rel_mag = norm(v_rel);

%% Avoid division by zero

if v_rel_mag < eps
    a_drag = [0;0;0];
    return
end

%% Calculate Dynamic Projected Area

% Direction vector of the relative wind (ECI)
u_wind = v_rel / v_rel_mag;

% Get rotation matrix from Body to ECI
R_body2eci = get_attitude(state, sc);

% Determine attitude mode (default to aerostable if drag sail is deployed)
attitude_mode = 'stable';
if isfield(sc, 'sail') && sc.sail.is_deployed
    attitude_mode = 'aerostable';
end
if isfield(sc, 'attitude_mode')
    attitude_mode = sc.attitude_mode; % e.g., 'tumbling', 'aerostable', 'nadir_pointing'
end

if strcmpi(attitude_mode, 'tumbling')
    % For a randomly tumbling convex object, the average projected area
    % is 1/4 of its total surface area (Cauchy's Theorem)
    total_surface_area = 2 * (sc.areas.face_x + sc.areas.face_y + sc.areas.face_z);
    if isfield(sc, 'sail') && sc.sail.is_deployed
        total_surface_area = total_surface_area + 2 * sc.sail.area;
    end
    A_eff = total_surface_area / 4;
else
    % Default body attitude
    R_body2eci = get_attitude(state, sc);
    
    % Original projection logic
    % If drag sails are deployed and aerostable, override the attitude
    if strcmpi(attitude_mode, 'aerostable')
        % VVLH frame aligns X-axis directly with the wind (v_rel)
        x_vvlh = v_rel / v_rel_mag;
        h_vec = cross(r, v);
        y_vvlh = h_vec / norm(h_vec);
        z_vvlh = cross(x_vvlh, y_vvlh);
        R_body2eci = [x_vvlh(:), y_vvlh(:), z_vvlh(:)];
    end

    % Body frame face normals
    n_x = [1; 0; 0]; n_y = [0; 1; 0]; n_z = [0; 0; 1];

    % Rotate normals to ECI
    N_x = R_body2eci * n_x; N_y = R_body2eci * n_y; N_z = R_body2eci * n_z;

    % Calculate projection
    proj_x = abs(dot(N_x, u_wind));
    proj_y = abs(dot(N_y, u_wind));
    proj_z = abs(dot(N_z, u_wind));

    % Effective cross-sectional area
    A_eff = sc.areas.face_x * proj_x + sc.areas.face_y * proj_y + sc.areas.face_z * proj_z;

    % Add sail area if deployed (perpendicular to wind)
    if isfield(sc, 'sail') && sc.sail.is_deployed && strcmpi(attitude_mode, 'aerostable')
        A_eff = A_eff + sc.sail.area;
    end
end

%% Unit conversions

v_rel_m = v_rel * 1000;      % km/s -> m/s

%% Drag acceleration (m/s^2)

a_drag_m = ...
    -0.5 * rho * sc.Cd * A_eff / sc.mass * ...
    v_rel_mag * 1000 * v_rel_m;

%% Aerodynamic Torque Calculation (Version 3.0)
% Calculate the restoring torque based on the physical position of the drag sail.

if isfield(sc, 'sail') && sc.sail.is_deployed
    % ECI Drag Force vector (Newtons)
    F_drag_eci = sc.mass * a_drag_m;
    
    % Rotate force into the satellite's Body Frame
    F_drag_body = R_body2eci' * F_drag_eci;
    
    % Center of Pressure (r_cp) relative to Center of Mass
    % For a 6U CubeSat (length ~34cm = 0.34m)
    % Center of Mass is at [0, 0, 0]
    
    switch lower(sc.sail.position)
        case 'back'
            r_cp = [-0.17; 0; 0]; % Meters
        case 'front'
            r_cp = [0.17; 0; 0];
        case 'middle'
            r_cp = [0; 0; 0];
        otherwise
            r_cp = [0; 0; 0];
    end
    
    % Aerodynamic Torque (Nm) = r_cp x F_drag
    T_aero = cross(r_cp, F_drag_body);
    
    % Store globally for plotting/logging if needed
    global Torque_Log;
    if isempty(Torque_Log)
        Torque_Log = [];
    end
    Torque_Log = [Torque_Log; norm(T_aero)];
end

%% Convert back to km/s^2

a_drag = a_drag_m / 1000;

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
