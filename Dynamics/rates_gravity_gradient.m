function T_gg = rates_gravity_gradient(state, sc, R_body2eci)
% Calculates the Gravity Gradient Torque acting on the spacecraft
%
% Inputs:
%   state      : Spacecraft state vector (13x1 or 14x1)
%   sc         : Spacecraft structure (with sc.inertia)
%   R_body2eci : (Optional) Precomputed 3x3 Body-to-ECI rotation matrix
%
% Outputs:
%   T_gg       : 3x1 Gravity Gradient Torque vector in body frame (Nm)

    mu_m = 398600.4418 * 1e9;  % m^3/s^2
    
    r_eci = state(1:3);
    r_norm = norm(r_eci);
    r_norm_m = r_norm * 1000.0;
    
    % Direction Cosine Matrix (Body to ECI)
    if nargin < 3 || isempty(R_body2eci)
        R_body2eci = get_attitude(state, sc);
    end
    
    % Unit position vector in Body Frame
    r_hat = (R_body2eci' * r_eci) / r_norm;
    Ir = sc.inertia * r_hat;
    
    % Fast inline cross(r_hat, Ir) * (3 * mu_m / r_norm_m^3)
    coeff = (3.0 * mu_m) / (r_norm_m^3);
    T_gg = coeff * [r_hat(2)*Ir(3) - r_hat(3)*Ir(2);
                    r_hat(3)*Ir(1) - r_hat(1)*Ir(3);
                    r_hat(1)*Ir(2) - r_hat(2)*Ir(1)];

end
