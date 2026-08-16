% ========================================================================
% update_orbit.m
% ========================================================================
%
% Updates the satellite and orbit graphics for one simulation timestep.
%
% Inputs
% ------
% Viewer : Visualization structure
% state  : Nx6 propagated state history (ECEF)
% k      : Current timestep index
%
% Outputs
% -------
% Viewer : Updated visualization structure
%
% ========================================================================

function Viewer = update_orbit(Viewer,state,k,full_state)

%% =======================================================================
% Current Satellite Position (ECEF)
% =======================================================================

% state is now a 1x6 interpolated vector
r = state(1,1:3);

%% =======================================================================
% Update Satellite Position
% =======================================================================

set( ...
    Viewer.Satellite.Body,...
    'XData',r(1),...
    'YData',r(2),...
    'ZData',r(3));

%% =======================================================================
% Update Satellite Label
% =======================================================================

set( ...
    Viewer.Satellite.Label,...
    'Position',r + [100 100 100],...
    'Visible','on');

%% =======================================================================
% Update Orbit Trail
% =======================================================================

% Append the current interpolated state to the trail to connect it cleanly
trail_x = [full_state(1:k,1); r(1)];
trail_y = [full_state(1:k,2); r(2)];
trail_z = [full_state(1:k,3); r(3)];

set( ...
    Viewer.Orbit.Path.Nominal,...
    'XData',trail_x,...
    'YData',trail_y,...
    'ZData',trail_z);

%% =======================================================================
% Update Start Marker
% =======================================================================

set( ...
    Viewer.Orbit.Marker.Start,...
    'XData',full_state(1,1),...
    'YData',full_state(1,2),...
    'ZData',full_state(1,3));

%% =======================================================================
% Update End Marker
% =======================================================================

set( ...
    Viewer.Orbit.Marker.End,...
    'XData',r(1),...
    'YData',r(2),...
    'ZData',r(3));

end
