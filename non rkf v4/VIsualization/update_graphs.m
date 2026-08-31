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

function Viewer = update_graphs(Viewer,t,state,coe,k,Re,full_coe,full_state, t_nom, state_nom, coe_nom)

%% Time (Days)

% Time array up to index k, plus the interpolated time at the end
tDays_trail = t(1:k) / 86400;
t_sim_days = t(k) / 86400;

%% Semi-major Axis

% Append current interpolated point
a_trail = [full_coe(1:k,1); coe(1)];
set(Viewer.Graphs.Line.SemiMajorAxis.Active, 'XData', [tDays_trail; t_sim_days], 'YData', a_trail);

%% Eccentricity

e_trail = [full_coe(1:k,2); coe(2)];
set(Viewer.Graphs.Line.Eccentricity.Active, 'XData', [tDays_trail; t_sim_days], 'YData', e_trail);

%% Inclination

i_trail = [full_coe(1:k,3); coe(3)];
set(Viewer.Graphs.Line.Inclination.Active, 'XData', [tDays_trail; t_sim_days], 'YData', i_trail);

%% RAAN

raan_trail = [full_coe(1:k,4); coe(4)];
set(Viewer.Graphs.Line.RAAN.Active, 'XData', [tDays_trail; t_sim_days], 'YData', raan_trail);

%% Argument of Perigee

w_trail = [full_coe(1:k,5); coe(5)];
set(Viewer.Graphs.Line.ArgumentOfPerigee.Active, 'XData', [tDays_trail; t_sim_days], 'YData', w_trail);

%% Altitude

% Append current interpolated point
altitudes = zeros(k+1, 1);
for j = 1:k
    altitudes(j) = norm(full_state(j,1:3)) - Re;
end
altitudes(k+1) = norm(state(1:3)) - Re;

set(Viewer.Graphs.Line.Altitude.Active, 'XData', [tDays_trail; t_sim_days], 'YData', altitudes);

%% Ghost Nominal Plot
if nargin > 8 && ~isempty(t_nom)
    idx_nom = find(t_nom <= t(k), 1, 'last');
    if ~isempty(idx_nom)
        t_nom_days = t_nom(1:idx_nom) / 86400;
        
        set(Viewer.Graphs.Line.SemiMajorAxis.Nominal, 'XData', t_nom_days, 'YData', coe_nom(1:idx_nom,1));
        set(Viewer.Graphs.Line.Eccentricity.Nominal, 'XData', t_nom_days, 'YData', coe_nom(1:idx_nom,2));
        set(Viewer.Graphs.Line.Inclination.Nominal, 'XData', t_nom_days, 'YData', coe_nom(1:idx_nom,3));
        set(Viewer.Graphs.Line.RAAN.Nominal, 'XData', t_nom_days, 'YData', coe_nom(1:idx_nom,4));
        set(Viewer.Graphs.Line.ArgumentOfPerigee.Nominal, 'XData', t_nom_days, 'YData', coe_nom(1:idx_nom,5));
        
        alts_nom = zeros(idx_nom, 1);
        for j = 1:idx_nom
            alts_nom(j) = norm(state_nom(j,1:3)) - Re;
        end
        set(Viewer.Graphs.Line.Altitude.Nominal, 'XData', t_nom_days, 'YData', alts_nom);
    end
end

%% Dynamic X-Axis (Rolling Window)
% Keep the current time in the center of the graph
window_half = 1.5; % days
x_min = max(0, t_sim_days - window_half);
x_max = max(window_half * 2, t_sim_days + window_half);
set(Viewer.Graphs.Axis.SemiMajorAxis, 'XLim', [x_min, x_max]);


end
