function sc = CubeSat_1U()
% 1U CubeSat Digital Twin
sc.name = '1U CubeSat';
sc.mass = 1.33; % kg
sc.body.length = 0.1000; % 100.0 mm
sc.body.width  = 0.1000; % 100.0 mm
sc.body.height = 0.1000; % 100.0 mm
% Areas
sc.areas.face_x = sc.body.width * sc.body.height;
sc.areas.face_y = sc.body.length * sc.body.height;
sc.areas.face_z = sc.body.length * sc.body.width;
sc.areas.total = 2 * (sc.areas.face_x + sc.areas.face_y + sc.areas.face_z);
sc.areas.average = sc.areas.total / 4;

% Fallback Aerodynamics & Optics
sc.Cd = 2.20;
sc.Cr = 1.30;
sc.A_drag = sc.areas.average;
sc.A_SRP  = sc.areas.average;
end
