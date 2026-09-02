% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function sc = CubeSat_6U()
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    6U CubeSat Digital Twin

    Version: 1.0 (Extended Rigid Body Model)
    
    Description:
    Models a standard 6U CubeSat based on the CubeSat Design
    Specification (CDS). In this version, the satellite is modeled 
    as a randomly tumbling rigid body in free-molecular flow, 
    utilizing Cauchy's average area theorem (A_avg = A_total / 4).

    Units
    -----
    Mass      : kg
    Length    : m
    Area      : m^2
%}
% ------------------------------------------------------------------------

%% General Information

sc.name = '6U CubeSat';

%% Mass Properties

sc.mass = 12.0;          % kg

%% Geometric Properties (6U CubeSat)

% Dimensions (m)
sc.body.length = 0.3405; % 340.5 mm
sc.body.width  = 0.2263; % 226.3 mm
sc.body.height = 0.1000; % 100.0 mm

% Moment of Inertia (kg*m^2) assuming uniform cuboid
I_xx = (1/12) * sc.mass * (sc.body.width^2 + sc.body.height^2);
I_yy = (1/12) * sc.mass * (sc.body.length^2 + sc.body.height^2);
I_zz = (1/12) * sc.mass * (sc.body.length^2 + sc.body.width^2);
sc.inertia = diag([I_xx, I_yy, I_zz]);

% Face Areas
sc.areas.face_x = sc.body.width * sc.body.height;
sc.areas.face_y = sc.body.length * sc.body.height;
sc.areas.face_z = sc.body.length * sc.body.width;

% Total Surface Area
sc.areas.total = 2 * (sc.areas.face_x + sc.areas.face_y + sc.areas.face_z);

% Tumbling Average Area (Cauchy's Theorem for convex bodies)
sc.areas.average = sc.areas.total / 4;

%% Aerodynamic Properties

% Standard tumbling drag coefficient
sc.Cd = 2.20;

%% Material & Optical Properties (Bare Aluminum)

sc.material = 'Aluminum';

sc.optics.absorptivity = 0.15;
sc.optics.specular = 0.80;
sc.optics.diffuse = 0.05;

% Placeholder for SRP Reflectivity Coefficient (Cr)
% Roughly: Cr = 1 + diffuse + 2/3 * specular
sc.Cr = 1 + sc.optics.diffuse + (2/3) * sc.optics.specular;

%% Effective Simulation Areas
% ---------------------------------------------------------------
% These static fields are no longer used by the dynamic physics engine
% in Version 2.0, but are kept for legacy compatibility.
% ---------------------------------------------------------------

sc.A_drag = sc.areas.average;
sc.A_SRP = sc.areas.average;

%% Attitude Profile (Version 2.0 Dummy)

% Baseline orientation relative to Velocity Vector (VVLH)
sc.attitude.mode = 'fixed_vvlh';

% Dummy attitude angles (degrees)
sc.attitude.roll = 0;
sc.attitude.pitch = 0;
sc.attitude.yaw = 0;

%% Drag Sail Profile (Version 3.0)

% Sail dimensions scaled for a 6U CubeSat
sc.sail.area = 4.0; % square meters

% Sail physical position on the satellite body
% Options: 'back', 'middle', 'front'
sc.sail.position = 'back'; 

% Deployment status
sc.sail.is_deployed = false;

% Drag Sail Material Profile
% Options: Aluminized_Kapton(), Aluminized_Mylar(), CP1_Polyimide(), Teflon_FEP()
sc.sail.material = Aluminized_Kapton();


end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
