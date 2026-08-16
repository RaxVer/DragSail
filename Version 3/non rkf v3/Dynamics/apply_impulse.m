function state_new = apply_impulse(state, delta_v)
% APPLY_IMPULSE Applies a retrograde delta-v impulse to the spacecraft state.
% 
% Inputs:
%   state   - 6x1 or 1x6 state vector [r; v] in km and km/s
%   delta_v - magnitude of retrograde impulse in m/s
%
% Outputs:
%   state_new - updated state vector after impulse

    r = state(1:3);
    v = state(4:6);
    
    v_mag = norm(v);
    if v_mag > eps
        u_v = v / v_mag;
        v_new = v - u_v * (delta_v / 1000); % convert m/s to km/s
    else
        v_new = v;
    end
    
    % Return in same shape as input
    if size(state, 1) > size(state, 2)
        state_new = [r(:); v_new(:)];
    else
        state_new = [r(:)', v_new(:)'];
    end
end
