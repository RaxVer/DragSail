% ========================================================================
% display_settings.m
% ========================================================================
%
% Creates default display settings for the simulator.
%
% ========================================================================

function Display = display_settings()

%% Display Mode

Display.Mode = "Realtime";
% "Realtime"
% "Static"
% "Both"

%% Playback

Display.PlaybackSpeed = 1;

%% Camera

Display.Camera = "Free";
% "Free"
% "Earth"
% "Satellite"
% "OrbitPlane"

%% Visualization

Display.ShowEarth = true;
Display.ShowGraphs = true;
Display.ShowLabels = true;

end
