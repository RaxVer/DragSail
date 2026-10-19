function mat = Aluminized_Kapton()
% Aluminized Kapton (Polyimide) Drag Sail Material Profile
% The gold standard for space drag sails, excellent thermal and ATOX resistance.

mat.name = 'Aluminized Kapton';
mat.type = 'Polyimide';
mat.density = 1420; % kg/m^3
mat.thickness = 12.5e-6; % 12.5 microns (m)
mat.areal_density = mat.density * mat.thickness; % kg/m^2
mat.youngs_modulus = 2.5e9; % 2.5 GPa (Pa)
mat.absorptivity = 0.14; % Solar absorptivity
mat.emissivity = 0.04; % IR emissivity
mat.uv_darkening = 0.20; % 20% optical reflectivity reduction over lifetime
mat.atox_resistance = 'High'; % Protected by Aluminum coating
mat.atox_yield = 0.001e-24; % cm^3/atom (Effectively halted by Al2O3)
mat.max_temp = 400; % deg C
mat.min_temp = -269; % deg C
end
