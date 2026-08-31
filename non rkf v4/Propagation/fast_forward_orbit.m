function [t_out, state_out] = fast_forward_orbit(r0, v0, t_span, sc, active_effects)
% Uses a Secular / Fast-Forward integration to rapidly propagate orbital decay.
% Integrates Dynamic Time-Stepping to speed up high-altitude (vacuum) computations.

    mu = 398600.4415;
    Re = 6378.1363;
    
    t_start = t_span(1);
    t_end = t_span(end);
    
    % Initialize Julian Date for ephemeris
    jd0 = juliandate(datetime('now','TimeZone','UTC'));
    
    N_max = 50000; % Max steps
    t_out = zeros(N_max, 1);
    state_out = zeros(N_max, 6);
    
    t_out(1) = t_start;
    state_out(1, :) = [r0(:)', v0(:)'];
    
    current_state = state_out(1, :);
    
    % Convert initial state to coe
    coe = coe_from_sv(current_state(1:3), current_state(4:6), mu);
    
    i = 1;
    while t_out(i) < t_end && i < N_max
        % --- DYNAMIC TIME STEPPER ---
        alt = coe(7) * (1 - coe(2)) - Re;
        
        if alt > 700
            dt_days = 15;
        elseif alt > 600
            dt_days = 10;
        elseif alt > 500
            dt_days = 5;
        elseif alt > 400
            dt_days = 1;
        else
            dt_days = 0.1; % Very fine resolution in dense atmosphere
        end
        
        dt = dt_days * 86400;
        if t_out(i) + dt > t_end
            dt = t_end - t_out(i);
        end
        
        delta_t = dt;
        
        i = i + 1;
        t_out(i) = t_out(i-1) + dt;
        
        h = coe(1); e = coe(2); RA = coe(3); incl = coe(4); w = coe(5); a = coe(7);
        
        % Discretize the orbit to find average energy and momentum loss
        num_samples = 20;
        E_loss_rate_sum = 0;
        
        for j = 1:num_samples
            % Sample Mean Anomaly
            M = 2 * pi * (j - 1) / num_samples;
            
            % Solve Kepler's equation for Eccentric Anomaly (E)
            E_anom = M;
            for iter = 1:10
                E_anom = E_anom - (E_anom - e * sin(E_anom) - M) / (1 - e * cos(E_anom));
            end
            
            % True Anomaly
            TA = 2 * atan(sqrt((1+e)/(1-e)) * tan(E_anom/2));
            if TA < 0
                TA = TA + 2*pi;
            end
            
            % Get state vector at this point in the orbit
            temp_coe = [h, e, RA, incl, w, TA, a];
            [r_sample, v_sample] = sv_from_coe(temp_coe, mu);
            
            temp_state_col = [r_sample(:); v_sample(:)];
            jd_sample = jd0 + t_out(i-1)/86400;
            
            % Calculate Total Perturbative Acceleration
            a_pert = [0;0;0];
            
            %% High-Order Gravity (EGM96) - Replaces Two-Body and J2
            % gravitysphericalharmonic includes the central body term, so we
            % don't need rates_twobody anymore.
            if any(strcmpi(active_effects, 'J2'))
                a_grav = rates_gravity_spherical(temp_state_col, jd_sample);
                a_pert = a_grav - rates_twobody(temp_state_col, mu); % Just to get the perturbation if needed, or simply set a_total
            else
                % Actually, let's keep it simple. Two-body is already handled outside a_pert usually?
                % Wait, fast_forward_orbit doesn't use two-body? Yes, Gauss variational equations are used.
                % Gauss equations require the PERTURBING acceleration (a_pert).
                % So a_pert = a_grav_total - a_twobody
                a_grav = rates_gravity_spherical(temp_state_col, jd_sample);
                a_twobody = rates_twobody(temp_state_col, mu);
                a_pert = a_grav - a_twobody;
            end
            
            % If J2 wasn't selected but we want no pert gravity, we just leave it 0
            if ~any(strcmpi(active_effects, 'J2'))
                a_pert = [0;0;0];
            end
            
            if any(strcmpi(active_effects, 'Drag'))
                a_pert = a_pert + rates_drag(temp_state_col, jd_sample, sc);
            end
            
            if any(strcmpi(active_effects, 'SRP'))
                a_pert = a_pert + rates_SRP(temp_state_col, jd_sample, sc);
            end
            
            if any(strcmpi(active_effects, 'Sun'))
                a_pert = a_pert + rates_sun(temp_state_col, jd_sample);
            end
            
            if any(strcmpi(active_effects, 'Moon'))
                a_pert = a_pert + rates_moon(temp_state_col, jd_sample);
            end
            
            % Energy loss rate (v dot a_pert)
            E_loss_rate_sum = E_loss_rate_sum + dot(v_sample, a_pert);
        end
        
        % Average energy loss rate
        E_loss_rate_avg = E_loss_rate_sum / num_samples;
        
        % Energy is epsilon = -mu / (2a) => d(epsilon) = (mu / 2a^2) da
        % So da/dt = (2 a^2 / mu) * E_loss_rate_avg
        da_dt = (2 * a^2 / mu) * E_loss_rate_avg;
        
        % Update semi-major axis
        a_new = a + da_dt * delta_t;
        
        % Assume circularization: keeping e constant for this secular model
        e_new = e;
        
        % Check for immediate deorbit before calculating J2 to prevent complex numbers
        alt_perigee = a_new * (1 - e_new) - Re;
        if alt_perigee < 100
            % Deorbited! Record terminal state at surface to trigger decay logic
            t_out = t_out(1:i);
            state_out = state_out(1:i, :);
            % Just scale position down to surface for the final point
            surf_pos = current_state(1:3) / norm(current_state(1:3)) * Re;
            state_out(i, :) = [surf_pos, current_state(4:6)];
            break;
        end
        
        % Add J2 secular perturbations if enabled
        if any(strcmpi(active_effects, 'J2'))
            J2 = 1.082626683e-3;
            n_mean = sqrt(mu / a_new^3);
            p = a_new * (1 - e_new^2);
            
            dRA_dt = -1.5 * n_mean * J2 * (Re / p)^2 * cos(incl);
            dw_dt  =  0.75 * n_mean * J2 * (Re / p)^2 * (5 * cos(incl)^2 - 1);
            
            RA_new = RA + dRA_dt * delta_t;
            w_new  = w + dw_dt * delta_t;
        else
            RA_new = RA;
            w_new = w;
        end
        
        % Reconstruct state with new elements
        % Use absolute value of a_new^3 to prevent imaginary TA_new just in case
        n_mean = sqrt(mu / abs(a_new)^3);
        TA_new = mod(coe(6) + n_mean * delta_t, 2*pi);
        h_new = sqrt(a_new * mu * (1 - e_new^2));
        
        coe = [h_new, e_new, RA_new, incl, w_new, TA_new, a_new];
        [R_new, V_new] = sv_from_coe(coe, mu);
        
        current_state = [R_new(:)', V_new(:)'];
        state_out(i, :) = current_state;
    end
    
    % Trim outputs if it didn't deorbit early
    if i < N_max && alt_perigee >= 100
        t_out = t_out(1:i);
        state_out = state_out(1:i, :);
    end
end
