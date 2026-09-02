function T_gg = rates_gravity_gradient(state, sc)
% Calculates the Gravity Gradient Torque acting on the spacecraft
%
% Inputs:
%   state : Spacecraft state vector (13x1 or 14x1)
%   sc    : Spacecraft structure (with sc.inertia)
%
% Outputs:
%   T_gg  : 3x1 Gravity Gradient Torque vector in body frame (Nm)

    mu = 398600.4415; % km^3/s^2
    mu_m = mu * 1e9;  % m^3/s^2
    
    r_eci = state(1:3);
    r_norm = norm(r_eci);
    r_norm_m = r_norm * 1000;
    
    % Direction Cosine Matrix (Body to ECI)
    R_body2eci = get_attitude(state, sc);
    
    % Position vector in Body Frame
    r_body = R_body2eci' * r_eci;
    r_hat = r_body / r_norm;
    
    % T_gg = (3 * mu / r^3) * (r_hat x (I * r_hat))
    T_gg = (3 * mu_m / r_norm_m^3) * cross(r_hat, sc.inertia * r_hat);

end
