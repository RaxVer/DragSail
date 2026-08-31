function Viewer = update_lighting(Viewer, r_Sun_ecef)

if isfield(Viewer, 'Lighting')
    set(Viewer.Lighting.SunLight, 'Position', r_Sun_ecef);
end

end
