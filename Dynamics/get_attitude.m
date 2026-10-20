% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function R_body2eci = get_attitude(state, sc)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Calculates the Direction Cosine Matrix (DCM) that rotates vectors
    from the Body frame to the ECI frame.

    Inputs
    ------
    state   : 6x1 to 14x1 spacecraft state vector
    sc      : Spacecraft structure

    Output
    ------
    R_body2eci : 3x3 rotation matrix
%}
% ------------------------------------------------------------------------

r = state(1:3);
v = state(4:6);

is_aerostable = (isfield(sc, 'attitude_mode') && strcmpi(sc.attitude_mode, 'aerostable')) || ...
                (isfield(sc, 'attitude') && isfield(sc.attitude, 'mode') && strcmpi(sc.attitude.mode, 'fixed_vvlh') && length(state) < 10);

if length(state) >= 10 && ~is_aerostable
    % 6-DOF Tumbling Mode: Extract Quaternion
    q = state(7:10);
    q = q / norm(q);
    q0 = q(1); q1 = q(2); q2 = q(3); q3 = q(4);
    
    % Direction Cosine Matrix (Body to ECI)
    R_body2eci = [
        1 - 2*(q2^2 + q3^2), 2*(q1*q2 - q0*q3),   2*(q1*q3 + q0*q2);
        2*(q1*q2 + q0*q3),   1 - 2*(q1^2 + q3^2), 2*(q2*q3 - q0*q1);
        2*(q1*q3 - q0*q2),   2*(q2*q3 + q0*q1),   1 - 2*(q1^2 + q2^2)
    ];
elseif is_aerostable
    % Aerostable / VVLH Mode with Oscillatory Weathercock Coning:
    % X-axis: Along the velocity vector
    % Y-axis: Normal to the orbital plane (r x v)
    % Z-axis: Completes the right-hand triad (X x Y)
    r_mag = sqrt(r(1)^2 + r(2)^2 + r(3)^2);
    v_mag = sqrt(v(1)^2 + v(2)^2 + v(3)^2);
    x_vvlh = v / v_mag;
    h_vec = [r(2)*v(3) - r(3)*v(2);
             r(3)*v(1) - r(1)*v(3);
             r(1)*v(2) - r(2)*v(1)];
    y_vvlh = h_vec / norm(h_vec);
    z_vvlh = [x_vvlh(2)*y_vvlh(3) - x_vvlh(3)*y_vvlh(2);
              x_vvlh(3)*y_vvlh(1) - x_vvlh(1)*y_vvlh(3);
              x_vvlh(1)*y_vvlh(2) - x_vvlh(2)*y_vvlh(1)];

    R_vvlh2eci = [x_vvlh(:), y_vvlh(:), z_vvlh(:)];

    % Realistic oscillatory weathercock coning around the velocity vector
    % Driven by orbital phase angle u_orb (argument of latitude):
    %   - Pitch oscillates at 2*u_orb (twice-per-orbit gravity-gradient / magnetic libration)
    %   - Yaw oscillates at 1*u_orb (once-per-orbit diurnal cross-wind / SRP libration)
    %   - Roll oscillates gently at 0.5x amplitude
    u_orb = atan2(r(3) / r_mag, v(3) / v_mag);

    cone_deg = 15.0; % Default CanX-7 aerostable coning amplitude (deg)
    if isfield(sc, 'coning_angle_deg') && ~isempty(sc.coning_angle_deg)
        cone_deg = sc.coning_angle_deg;
    end
    cone_rad = cone_deg * (pi / 180.0);

    roll  = 0.5 * cone_rad * sin(u_orb);
    pitch = cone_rad * sin(2.0 * u_orb);
    yaw   = cone_rad * cos(u_orb);

    if isfield(sc, 'attitude') && isfield(sc.attitude, 'roll')
        roll  = roll  + deg2rad(sc.attitude.roll);
        pitch = pitch + deg2rad(sc.attitude.pitch);
        yaw   = yaw   + deg2rad(sc.attitude.yaw);
    end

    cr = cos(roll);  sr = sin(roll);
    cp = cos(pitch); sp = sin(pitch);
    cy = cos(yaw);   sy = sin(yaw);

    % Fast inline R_body2vvlh = Rz(yaw) * Ry(pitch) * Rx(roll)
    R_body2vvlh = [
        cy*cp,  cy*sp*sr - sy*cr,  cy*sp*cr + sy*sr;
        sy*cp,  sy*sp*sr + cy*cr,  sy*sp*cr - cy*sr;
        -sp,    cp*sr,             cp*cr
    ];
    R_body2eci = R_vvlh2eci * R_body2vvlh;
else
    R_body2eci = eye(3);
end

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
