% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function a_sun = rates_sun(state, jd, r_S_in)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Computes the third-body gravitational acceleration due to the Sun.

    Inputs
    ------
    state   : 6x1 spacecraft state vector [x; y; z; vx; vy; vz]
    jd      : Julian Date
    r_S_in  : (Optional) Precomputed 3x1 Sun position vector in ECI (km)

    Output
    ------
    a_sun   : 3x1 Sun gravitational acceleration (km/s^2)
%}
% ------------------------------------------------------------------------

%% Sun gravitational parameter
mu_sun = 1.32712440018e11;      % km^3/s^2

%% Spacecraft position
r = state(1:3);

%% Sun position (Earth -> Sun)
if nargin >= 3 && ~isempty(r_S_in)
    r_S = r_S_in(:);
else
    [~,~,r_S] = solar_position(jd);
    r_S = r_S(:);
end

%% Vector from spacecraft to Sun
r_SC_Sun = r_S - r;

%% Third-body acceleration
a_sun = mu_sun * ( ...
    r_SC_Sun / norm(r_SC_Sun)^3 ...
    - r_S      / norm(r_S)^3 );

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
