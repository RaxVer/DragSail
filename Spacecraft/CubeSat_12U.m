function sc = CubeSat_12U()
% 12U CubeSat Digital Twin
sc.name = '12U CubeSat';
sc.mass = 24.0; % kg
sc.body.length = 0.3405; % 340.5 mm
sc.body.width  = 0.2263; % 226.3 mm
sc.body.height = 0.2263; % 226.3 mm
% Face Areas
sc.areas.face_x = sc.body.width * sc.body.height;
sc.areas.face_y = sc.body.length * sc.body.height;
sc.areas.face_z = sc.body.length * sc.body.width;
sc.areas.total = 2 * (sc.areas.face_x + sc.areas.face_y + sc.areas.face_z);
sc.areas.average = sc.areas.total / 4;
end
