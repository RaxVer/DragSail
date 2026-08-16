% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function lla = ecef_to_geodetic(state_ecef)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Converts ECEF state history into Geodetic Coordinates
    using the WGS-84 reference ellipsoid.

    Input
    -----

        state_ecef      Nx6 matrix

                        Columns

                        1   x (km)
                        2   y (km)
                        3   z (km)

    Output
    ------

        lla             Nx3 matrix

                        Column 1 : Latitude  (deg)
                        Column 2 : Longitude (deg)
                        Column 3 : Altitude  (km)

%}
% ------------------------------------------------------------------------

%% WGS-84 Constants

a = 6378.137;                 % km

f = 1/298.257223563;

e2 = f*(2-f);

%% Number of States

N = size(state_ecef,1);

lla = zeros(N,3);

%% Convert Every State

for k = 1:N

    x = state_ecef(k,1);
    y = state_ecef(k,2);
    z = state_ecef(k,3);

    %% Longitude

    lon = atan2(y,x);

    %% Distance from Z-axis

    rho = hypot(x,y);

    %% Initial Latitude Guess

    lat = atan2(z,rho);

    %% Iterative Solution

    for iter = 1:5

        Nphi = a/sqrt(1-e2*sin(lat)^2);

        h = rho/cos(lat)-Nphi;

        lat = atan2( ...
            z, ...
            rho*(1-e2*Nphi/(Nphi+h)));

    end

    %% Final Altitude

    Nphi = a/sqrt(1-e2*sin(lat)^2);

    h = rho/cos(lat)-Nphi;

    %% Store

    lla(k,:) = [ ...
        rad2deg(lat), ...
        rad2deg(lon), ...
        h];

end

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
