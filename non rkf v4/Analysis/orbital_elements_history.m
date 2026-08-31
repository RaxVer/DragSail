% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function coe = orbital_elements_history(state, mu)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Computes the complete orbital element history from a propagated
    spacecraft state history.

    Inputs
    ------

    state       Nx6 propagated state matrix

                Columns

                1   x
                2   y
                3   z
                4   vx
                5   vy
                6   vz

    mu          Gravitational parameter
                (km^3/s^2)

    Output
    ------

    coe         Nx6 orbital element history

                Columns

                1   Semi-major Axis (km)
                2   Eccentricity
                3   Inclination (deg)
                4   RAAN (deg)
                5   Argument of Perigee (deg)
                6   True Anomaly (deg)

    Requires
    --------

        coe_from_sv.m

%}
% ------------------------------------------------------------------------

%% Number of States

N = size(state,1);

%% Allocate Memory

coe = zeros(N,6);

%% Compute Orbital Elements

for k = 1:N

    r = state(k,1:3)';
    v = state(k,4:6)';

    elements = coe_from_sv(r,v,mu);

    %-------------------------------------------------------------
    % coe_from_sv returns:
    %
    % [h e RA incl omega TA a]
    %-------------------------------------------------------------

    coe(k,1) = elements(7);              % Semi-major axis (km)

    coe(k,2) = elements(2);              % Eccentricity

    coe(k,3) = rad2deg(elements(4));     % Inclination

    coe(k,4) = rad2deg(elements(3));     % RAAN

    coe(k,5) = rad2deg(elements(5));     % Argument of Perigee

    coe(k,6) = rad2deg(elements(6));     % True Anomaly

end

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
