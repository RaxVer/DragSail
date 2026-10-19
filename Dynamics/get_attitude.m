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
    % Aerostable / VVLH Mode:
    % X-axis: Along the velocity vector
    % Y-axis: Normal to the orbital plane (r x v)
    % Z-axis: Completes the right-hand triad (X x Y)
    x_vvlh = v / norm(v);
    h_vec = [r(2)*v(3) - r(3)*v(2);
             r(3)*v(1) - r(1)*v(3);
             r(1)*v(2) - r(2)*v(1)];
    y_vvlh = h_vec / norm(h_vec);
    z_vvlh = [x_vvlh(2)*y_vvlh(3) - x_vvlh(3)*y_vvlh(2);
              x_vvlh(3)*y_vvlh(1) - x_vvlh(1)*y_vvlh(3);
              x_vvlh(1)*y_vvlh(2) - x_vvlh(2)*y_vvlh(1)];

    R_vvlh2eci = [x_vvlh(:), y_vvlh(:), z_vvlh(:)];

    if isfield(sc, 'attitude') && isfield(sc.attitude, 'roll')
        roll  = deg2rad(sc.attitude.roll);
        pitch = deg2rad(sc.attitude.pitch);
        yaw   = deg2rad(sc.attitude.yaw);

        Rx = [1, 0, 0; 0, cos(roll), -sin(roll); 0, sin(roll), cos(roll)];
        Ry = [cos(pitch), 0, sin(pitch); 0, 1, 0; -sin(pitch), 0, cos(pitch)];
        Rz = [cos(yaw), -sin(yaw), 0; sin(yaw), cos(yaw), 0; 0, 0, 1];
        R_body2vvlh = Rz * Ry * Rx;
        R_body2eci = R_vvlh2eci * R_body2vvlh;
    else
        R_body2eci = R_vvlh2eci;
    end
else
    R_body2eci = eye(3);
end

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
