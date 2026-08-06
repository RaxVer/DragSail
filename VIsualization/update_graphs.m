% ========================================================================
% update_graphs.m
% ========================================================================
%
% Updates the Mission Dashboard one timestep at a time.
%
% Inputs
% ------
% Viewer : Viewer structure
% t      : Time vector (seconds)
% state  : Propagated state history
% coe    : Orbital element history
% k      : Current timestep
% Re     : Earth radius (km)
%
% Outputs
% -------
% Viewer : Updated Viewer structure
%
% ========================================================================

function Viewer = update_graphs(Viewer,t,state,coe,k,Re,full_coe,full_state)

%% Time (Days)

% Time array up to index k, plus the interpolated time at the end
tDays_trail = t(1:k) / 86400;
t_sim_days = t(k) / 86400;

%% Semi-major Axis

% Append current interpolated point
a_trail = [full_coe(1:k,1); coe(1)];
set(Viewer.Graphs.Line.SemiMajorAxis, 'XData', [tDays_trail; t_sim_days], 'YData', a_trail);

%% Eccentricity

e_trail = [full_coe(1:k,2); coe(2)];
set(Viewer.Graphs.Line.Eccentricity, 'XData', [tDays_trail; t_sim_days], 'YData', e_trail);

%% Inclination

i_trail = [full_coe(1:k,3); coe(3)];
set(Viewer.Graphs.Line.Inclination, 'XData', [tDays_trail; t_sim_days], 'YData', i_trail);

%% RAAN

raan_trail = [full_coe(1:k,4); coe(4)];
set(Viewer.Graphs.Line.RAAN, 'XData', [tDays_trail; t_sim_days], 'YData', raan_trail);

%% Argument of Perigee

w_trail = [full_coe(1:k,5); coe(5)];
set(Viewer.Graphs.Line.ArgumentOfPerigee, 'XData', [tDays_trail; t_sim_days], 'YData', w_trail);

%% Altitude

% Append current interpolated point
altitudes = zeros(k+1, 1);
for j = 1:k
    altitudes(j) = norm(full_state(j,1:3)) - Re;
end
altitudes(k+1) = norm(state(1:3)) - Re;

set(Viewer.Graphs.Line.Altitude, 'XData', [tDays_trail; t_sim_days], 'YData', altitudes);

end
