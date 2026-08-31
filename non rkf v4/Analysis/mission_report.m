% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function mission_report(t, state, coe, sc, effects)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Generates a mission summary report from a propagated orbit.

    Inputs
    ------

    t           Time vector (s)

    state       Nx6 propagated state matrix

    coe         Nx6 orbital element history

    sc          Spacecraft structure

    effects     Cell array of enabled perturbations

    Requires
    --------

        orbital_elements_history.m

%}
% ------------------------------------------------------------------------

%% Earth Radius

Re = 6378.1363;     % km

%% Position Magnitude

r = vecnorm(state(:,1:3),2,2);

%% Velocity Magnitude

v = vecnorm(state(:,4:6),2,2);

%% Altitude

altitude = r - Re;

%% Initial / Final Values

r0 = r(1);
rf = r(end);

v0 = v(1);
vf = v(end);

alt0 = altitude(1);
altf = altitude(end);

%% Orbital Elements

a0 = coe(1,1);
af = coe(end,1);

e0 = coe(1,2);
ef = coe(end,2);

i0 = coe(1,3);
ifinal = coe(end,3);

RAAN0 = coe(1,4);
RAANf = coe(end,4);

w0 = coe(1,5);
wf = coe(end,5);

%% Numerical Checks

containsNaN = any(isnan(state),'all');

containsInf = any(isinf(state),'all');

earthImpact = any(altitude < 101);

%% Print Report

fprintf('\n');
fprintf('=========================================================\n');
fprintf('                 MISSION REPORT\n');
fprintf('=========================================================\n\n');

fprintf('Spacecraft\n');
fprintf('-----------\n');
fprintf('Name                 : %s\n',sc.name);
fprintf('Mass                 : %.3f kg\n',sc.mass);

fprintf('\n');

fprintf('Simulation\n');
fprintf('-----------\n');
fprintf('Duration             : %.2f hours\n',t(end)/3600);

fprintf('Time Steps           : %d\n',length(t));

fprintf('\n');

fprintf('Enabled Perturbations\n');
fprintf('---------------------\n');

for k = 1:length(effects)
    fprintf('%s\n',effects{k});
end

fprintf('\n');

fprintf('Aerodynamics & Drag Sail\n');
fprintf('------------------------\n');
A_stowed = sc.areas.average;
fprintf('Stowed Area          : %.4f m^2\n', A_stowed);

if isfield(sc, 'sail') && sc.sail.is_deployed
    A_deployed = sc.areas.face_x + sc.sail.area;
    force_multiplier = A_deployed / A_stowed;
    fprintf('Deployed Area        : %.4f m^2\n', A_deployed);
    fprintf('Force Multiplier     : %.2f x\n', force_multiplier);
    
    % Grab torque from global log
    global Torque_Log;
    if ~isempty(Torque_Log)
        avg_torque = mean(Torque_Log);
        fprintf('Avg Aero Torque      : %.6f Nm\n', avg_torque);
    else
        fprintf('Avg Aero Torque      : N/A\n');
    end
else
    fprintf('Drag Sail            : NOT DEPLOYED\n');
    fprintf('Force Multiplier     : 1.00 x\n');
end

fprintf('\n');

fprintf('Radius\n');
fprintf('------\n');

fprintf('Initial              : %.3f km\n',r0);
fprintf('Final                : %.3f km\n',rf);

fprintf('\n');

fprintf('Altitude\n');
fprintf('--------\n');

fprintf('Initial              : %.3f km\n',alt0);
fprintf('Final                : %.3f km\n',altf);

fprintf('Minimum              : %.3f km\n',min(altitude));
fprintf('Maximum              : %.3f km\n',max(altitude));

fprintf('\n');

fprintf('Velocity\n');
fprintf('--------\n');

fprintf('Initial              : %.6f km/s\n',v0);
fprintf('Final                : %.6f km/s\n',vf);

fprintf('Minimum              : %.6f km/s\n',min(v));
fprintf('Maximum              : %.6f km/s\n',max(v));

fprintf('\n');

fprintf('Orbital Elements\n');
fprintf('----------------\n');

fprintf('Semi-major Axis\n');
fprintf('   Initial          : %.3f km\n',a0);
fprintf('   Final            : %.3f km\n',af);

fprintf('\n');

fprintf('Eccentricity\n');
fprintf('   Initial          : %.6f\n',e0);
fprintf('   Final            : %.6f\n',ef);

fprintf('\n');

fprintf('Inclination\n');
fprintf('   Initial          : %.4f deg\n',i0);
fprintf('   Final            : %.4f deg\n',ifinal);

fprintf('\n');

fprintf('RAAN\n');
fprintf('   Initial          : %.4f deg\n',RAAN0);
fprintf('   Final            : %.4f deg\n',RAANf);

fprintf('\n');

fprintf('Argument of Perigee\n');
fprintf('   Initial          : %.4f deg\n',w0);
fprintf('   Final            : %.4f deg\n',wf);

fprintf('\n');

fprintf('Numerical Checks\n');
fprintf('----------------\n');

fprintf('Contains NaN         : %d\n',containsNaN);

fprintf('Contains Inf         : %d\n',containsInf);

fprintf('Earth Impact         : %d\n',earthImpact);

if earthImpact
    fprintf('EXACT DEORBIT TIME   : %.3f years (%.1f days)\n', t(end)/(3600*24*365.25), t(end)/86400);
else
    years_elapsed = t(end)/(3600*24*365.25);
    if years_elapsed > 0
        decay_rate = (alt0 - altf) / years_elapsed; % km per year
        if decay_rate > 0
            est_years_remaining = (altf - 100) / decay_rate;
            total_est_years = years_elapsed + est_years_remaining;
            fprintf('Est. Deorbit Time    : %.3f years (Linear Extrap.)\n', total_est_years);
        else
            fprintf('Est. Deorbit Time    : N/A (Orbit not decaying)\n');
        end
    end
end

fprintf('\n');

fprintf('=========================================================\n');

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
