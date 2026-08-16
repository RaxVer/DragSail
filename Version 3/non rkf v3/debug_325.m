% debug_325.m
addpath(genpath(pwd));
alt0 = 325;
sc = CubeSat_6U();
sc.sail.is_deployed = true;
sc.sail.area = 4.0;
effects = {'Drag', 'SRP', 'J2', 'Sun', 'Moon'};
Re = 6378.1363;
mu = 398600.4415;
r0 = [Re + alt0, 0, 0];
v_circ = sqrt(mu / (Re + alt0));
v0 = [0, v_circ*cosd(51.6), v_circ*sind(51.6)];

[t, state] = fast_forward_orbit(r0, v0, [0 150*365.25*86400], sc, effects);
disp('Done');
