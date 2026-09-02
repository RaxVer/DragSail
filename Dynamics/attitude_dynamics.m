function [dq, dw] = attitude_dynamics(q, w, torques, inertia)
% Calculates the derivatives of quaternions and angular velocity
%
% Inputs:
%   q       : 4x1 quaternion [q0; q1; q2; q3] where q0 is scalar
%   w       : 3x1 angular velocity in body frame (rad/s)
%   torques : 3x1 total external torque in body frame (Nm)
%   inertia : 3x3 inertia matrix (kg*m^2)
%
% Outputs:
%   dq      : 4x1 derivative of quaternion
%   dw      : 3x1 derivative of angular velocity

    % Normalize quaternion to prevent numerical drift
    q = q / norm(q);

    % Quaternion kinematics (Scalar first)
    % dq = 0.5 * Omega * q
    Omega = [ 0,    -w(1), -w(2), -w(3);
              w(1),  0,     w(3), -w(2);
              w(2), -w(3),  0,     w(1);
              w(3),  w(2), -w(1),  0];
    
    dq = 0.5 * Omega * q;
    
    % Euler's rigid body equations
    % I * dw + w x (I * w) = torques
    % dw = inv(I) * (torques - cross(w, I * w))
    dw = inertia \ (torques - cross(w, inertia * w));

end
