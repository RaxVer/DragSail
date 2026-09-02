% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function R_body2eci = get_attitude(state, sc)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Calculates the Direction Cosine Matrix (DCM) that rotates vectors
    from the Body frame to the ECI frame.

    Inputs
    ------
    state   : 6x1 spacecraft state vector [x; y; z; vx; vy; vz] (km, km/s)
    sc      : Spacecraft structure with sc.attitude

    Output
    ------
    R_body2eci : 3x3 rotation matrix
%}
% ------------------------------------------------------------------------

r = state(1:3);
v = state(4:6);

if length(state) >= 10
    % 6-DOF Mode: Extract Quaternion
    q = state(7:10);
    q = q / norm(q);
    q0 = q(1); q1 = q(2); q2 = q(3); q3 = q(4);
    
    % Direction Cosine Matrix (Body to ECI)
    R_body2eci = [
        1 - 2*(q2^2 + q3^2), 2*(q1*q2 - q0*q3),   2*(q1*q3 + q0*q2);
        2*(q1*q2 + q0*q3),   1 - 2*(q1^2 + q3^2), 2*(q2*q3 - q0*q1);
        2*(q1*q3 - q0*q2),   2*(q2*q3 + q0*q1),   1 - 2*(q1^2 + q2^2)
    ];
elseif strcmpi(sc.attitude.mode, 'fixed_vvlh')
    % Define the Velocity-Vector Local Horizontal (VVLH) frame
    % X-axis: Along the velocity vector
    % Y-axis: Normal to the orbital plane (r x v)
    % Z-axis: Completes the right-hand triad (X x Y)

    x_vvlh = v / norm(v);
    
    h_vec = cross(r, v);
    y_vvlh = h_vec / norm(h_vec);
    
    z_vvlh = cross(x_vvlh, y_vvlh);

    % Rotation matrix from VVLH to ECI
    R_vvlh2eci = [x_vvlh(:), y_vvlh(:), z_vvlh(:)];

    % Extract dummy Euler angles (degrees to radians)
    roll  = deg2rad(sc.attitude.roll);
    pitch = deg2rad(sc.attitude.pitch);
    yaw   = deg2rad(sc.attitude.yaw);

    % Rotation matrices (1-2-3 sequence: Roll, Pitch, Yaw)
    Rx = [1, 0, 0; 0, cos(roll), -sin(roll); 0, sin(roll), cos(roll)];
    Ry = [cos(pitch), 0, sin(pitch); 0, 1, 0; -sin(pitch), 0, cos(pitch)];
    Rz = [cos(yaw), -sin(yaw), 0; sin(yaw), cos(yaw), 0; 0, 0, 1];

    % Rotation from Body to VVLH
    R_body2vvlh = Rz * Ry * Rx;

    % Total Rotation from Body to ECI
    R_body2eci = R_vvlh2eci * R_body2vvlh;

else
    % Default fallback: Inertially fixed (Body = ECI)
    R_body2eci = eye(3);
end

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
