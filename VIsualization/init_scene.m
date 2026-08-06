% ========================================================================
% init_scene.m
% ========================================================================
%
% Initializes the Mission Viewer scene.
%
% This function creates the main figure window and configures the
% 3D plotting environment. No graphical objects (Earth, satellite,
% orbit, graphs, etc.) are created here.
%
% Output
% ------
%
%   Scene
%       Structure containing figure and axes handles.
%
% ========================================================================

function Scene = init_scene()

%% Create Figure

Scene.Figure = figure( ...
    'Name', 'Dassault Digital Twin Viewer', ...
    'NumberTitle', 'off', ...
    'Color', 'k', ...
    'Renderer', 'opengl', ...
    'WindowState', 'maximized');

%% Create Axes

Scene.Axes = axes( ...
    'Parent', Scene.Figure);

hold(Scene.Axes, 'on');

%% Configure Axes

axis(Scene.Axes, 'equal');

grid(Scene.Axes, 'on');

box(Scene.Axes, 'on');

xlabel(Scene.Axes, 'X (km)', ...
    'Color', 'w');

ylabel(Scene.Axes, 'Y (km)', ...
    'Color', 'w');

zlabel(Scene.Axes, 'Z (km)', ...
    'Color', 'w');


%% Axis Appearance

set(Scene.Axes, ...
    'Color', 'k', ...
    'XColor', 'w', ...
    'YColor', 'w', ...
    'ZColor', 'w', ...
    'GridColor', [0.5 0.5 0.5], ...
    'GridAlpha', 0.35, ...
    'FontSize', 11);

%% Equal Scale

daspect(Scene.Axes, [1 1 1]);

%% Initial Camera

view(Scene.Axes, 45, 25);

camproj(Scene.Axes, 'perspective');

rotate3d(Scene.Figure, 'on');

%% Temporary Axis Limits

L = 8000;

xlim(Scene.Axes, [-L L]);
ylim(Scene.Axes, [-L L]);
zlim(Scene.Axes, [-L L]);

%% Lighting

lighting(Scene.Axes, 'gouraud');

end