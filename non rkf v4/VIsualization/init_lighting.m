function Lighting = init_lighting(Scene)

% Dynamic Sun Light (Position will be updated in the loop)
Lighting.SunLight = light(Scene.Axes, 'Style', 'infinite', 'Position', [1 0 0]*1.5e8, 'Color', [1 1 0.9]);

% Add slight ambient light so the dark side of Earth isn't pitch black
set(Scene.Axes, 'AmbientLightColor', [0.1 0.1 0.1]);

end
