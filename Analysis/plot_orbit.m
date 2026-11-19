% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function fig = plot_orbit(state, r0, R, varargin)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Plots a spacecraft trajectory about a spherical central body.
%}
% ------------------------------------------------------------------------

if nargin >= 4 && ~isempty(varargin{1})
    planetName = varargin{1};
else
    planetName = 'Orbit';
end

if nargin >= 5 && ~isempty(varargin{2})
    visible_mode = varargin{2};
else
    visible_mode = 'off';
end

x = state(:,1);
y = state(:,2);
z = state(:,3);

fig = figure('Name', '3D Trajectory', ...
             'NumberTitle', 'off', ...
             'Visible', visible_mode, ...
             'Color', 'w', ...
             'Position', [100 100 800 700]);
hold on

[xx,yy,zz] = sphere(100);
hEarth = surf(R*xx, R*yy, R*zz);

colormap(light_gray)
clim([-R/100 R/100])

shading interp
lighting gouraud
camlight headlight
material dull

set(hEarth, 'FaceAlpha', 0.35, 'EdgeColor', 'none');

theta = linspace(0, 2*pi, 500);
plot3(R*cos(theta), R*sin(theta), zeros(size(theta)), 'w', 'LineWidth', 2);

line([0 2*R],[0 0],[0 0],'Color',[0 0.4470 0.7410])
text(2*R,0,0,'X')

line([0 0],[0 2*R],[0 0],'Color',[0.8500 0.3250 0.0980])
text(0,2*R,0,'Y')

line([0 0],[0 0],[0 2*R],'Color',[0.9290 0.6940 0.1250])
text(0,0,2*R,'Z')

plot3(x, y, z, 'r', 'LineWidth', 1.5);

line([0 r0(1)], [0 r0(2)], [0 r0(3)], 'Color', 'g');

plot3(x(1), y(1), z(1), 'go', 'MarkerFaceColor', 'g', 'MarkerSize', 6);
plot3(x(end), y(end), z(end), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 6);

text(x(1), y(1), z(1), '  Start')
text(x(end), y(end), z(end), '  End')

view([1 1 0.4])
grid on
axis equal
xlabel('X (km)')
ylabel('Y (km)')
zlabel('Z (km)')
title(planetName)

function map = light_gray
    r_c = 0.8;
    map = [r_c r_c r_c; 0 0 0; r_c r_c r_c];
end

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
