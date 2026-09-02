% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function nu = eclipse(state, jd)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Determines the fractional illumination of the spacecraft by the Sun,
    accounting for both Umbra (total eclipse) and Penumbra (partial eclipse)
    using a dual-cone geometric model.

    Inputs
    ------
    state   : 6x1 spacecraft state vector [x; y; z; vx; vy; vz] (km, km/s)
    jd      : Julian Date

    Output
    ------
    nu      : Fractional illumination [0.0 to 1.0]
              1.0 -> Spacecraft is fully illuminated
              0.0 -> Spacecraft is in total Umbra
              (0, 1) -> Spacecraft is in Penumbra
%}
% ------------------------------------------------------------------------

%% Earth and Sun Physical Parameters
Re = 6378.1363;      % km (Earth equatorial radius)
Rs = 696000;         % km (Sun radius)

%% Spacecraft and Sun position
r = state(1:3);      % Spacecraft position vector from Earth (km)
[~,~,r_S] = solar_position(jd);
r_S = r_S(:);        % Sun position vector from Earth (km)

%% Relative Vectors
r_sun_rel = r_S - r; % Vector from Spacecraft to Sun
r_earth_rel = -r;    % Vector from Spacecraft to Earth

%% Distances
d_sun = norm(r_sun_rel);
d_earth = norm(r_earth_rel); % which is just norm(r)

%% Apparent Angular Radii (from Spacecraft)
a = asin(Rs / d_sun);     % Apparent radius of the Sun disk
b = asin(Re / d_earth);   % Apparent radius of the Earth disk

%% Apparent Separation Angle between centers
cos_c = dot(r_sun_rel, r_earth_rel) / (d_sun * d_earth);
% Protect against floating point precision errors causing acos to fail
cos_c = max(-1, min(1, cos_c)); 
c = acos(cos_c);

%% Fractional Illumination (nu) Calculation
if c >= a + b
    % Disks do not overlap: Full Sunlight
    nu = 1.0;
elseif c <= b - a
    % Sun disk is completely occluded by Earth: Total Umbra
    % (Assumes b > a, which is always true in LEO/MEO)
    nu = 0.0;
else
    % Partial Overlap: Penumbra Transit
    x = (c^2 + a^2 - b^2) / (2 * c);
    y = sqrt(max(0, a^2 - x^2)); % Protect against precision issues
    
    A_overlap = a^2 * acos(max(-1, min(1, x/a))) + ...
                b^2 * acos(max(-1, min(1, (c-x)/b))) - ...
                c * y;
                
    nu = 1.0 - (A_overlap / (pi * a^2));
    
    % Clamp between 0 and 1 just in case
    nu = max(0, min(1, nu));
end

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
