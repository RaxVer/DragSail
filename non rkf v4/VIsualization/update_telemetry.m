function Viewer = update_telemetry(Viewer, utc_str, orbit_str)

if isfield(Viewer, 'Telemetry')
    set(Viewer.Telemetry.TimeText, 'String', utc_str);
    set(Viewer.Telemetry.OrbitText, 'String', orbit_str);
end

end
