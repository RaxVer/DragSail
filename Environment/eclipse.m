% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function in_eclipse = eclipse(state, jd)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Determines whether the spacecraft is inside Earth's cylindrical shadow.

    Inputs
    ------
    state       : 6x1 spacecraft state vector
                  [x; y; z; vx; vy; vz]

    jd          : Julian Date

    Output
    ------
    in_eclipse  : Logical variable
                  true  -> Spacecraft is in Earth's shadow
                  false -> Spacecraft is illuminated

    Notes
    -----
    Uses a cylindrical shadow model.

    Assumptions
    -----------
    - Sun rays are parallel.
    - Earth casts an infinite cylindrical shadow.
    - Penumbra is neglected.

    Units
    -----
    Position : km
%}
% ------------------------------------------------------------------------

%% Earth radius

Re = 6378.1363;      % km

%% Spacecraft position

r = state(1:3);

%% Sun position

[~,~,r_S] = solar_position(jd);
r_S = r_S(:);

%% Unit vector toward the Sun

u_S = r_S / norm(r_S);

%% Projection of spacecraft onto Sun direction

s = dot(r, u_S);

%% Spacecraft must be behind Earth

if s > 0
    in_eclipse = false;
    return
end

%% Perpendicular distance from shadow axis

d = norm(r - s*u_S);

%% Eclipse test

if d < Re
    in_eclipse = true;
else
    in_eclipse = false;
end

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
