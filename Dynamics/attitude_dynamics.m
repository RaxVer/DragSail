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

    % Quaternion kinematics (Scalar first): dq = 0.5 * Omega * q
    wx = w(1); wy = w(2); wz = w(3);
    q0 = q(1); q1 = q(2); q2 = q(3); q3 = q(4);

    dq = 0.5 * [ -wx*q1 - wy*q2 - wz*q3;
                  wx*q0 + wz*q2 - wy*q3;
                  wy*q0 - wz*q1 + wx*q3;
                  wz*q0 + wy*q1 - wx*q2 ];
    
    % Euler's rigid body equations with passive magnetic hysteresis / eddy-current damping
    % Prevents unphysical runaway pinwheel spin-up during multi-year tumbling runs
    c_damp = 1.5e-5; % Passive hysteresis damping coefficient (N*m*s/rad)
    Iw = inertia * w;
    w_cross_Iw = [ wy*Iw(3) - wz*Iw(2);
                   wz*Iw(1) - wx*Iw(3);
                   wx*Iw(2) - wy*Iw(1) ];
    rhs = (torques - c_damp * w) - w_cross_Iw;

    if inertia(1,2) == 0 && inertia(1,3) == 0 && inertia(2,3) == 0
        dw = [ rhs(1) / inertia(1,1);
               rhs(2) / inertia(2,2);
               rhs(3) / inertia(3,3) ];
    else
        dw = inertia \ rhs;
    end

end
