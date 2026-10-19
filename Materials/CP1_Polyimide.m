function mat = CP1_Polyimide()
% Colorless Polyimide (CP-1) Drag Sail Material Profile
% Highly transparent polyimide widely researched for advanced sails.

mat.name = 'CP-1 Polyimide';
mat.type = 'Colorless Polyimide';
mat.density = 1430; % kg/m^3
mat.thickness = 12.5e-6; % 12.5 microns (m)
mat.areal_density = mat.density * mat.thickness; % kg/m^2
mat.youngs_modulus = 1.0e9; % 1.0 GPa (Pa)
mat.absorptivity = 0.10; % Highly transparent
mat.emissivity = 0.55; 
mat.uv_darkening = 0.15; % 15% optical reflectivity reduction over lifetime
mat.atox_resistance = 'Moderate'; 
mat.atox_yield = 3.0e-24; % cm^3/atom (Bare Polyimide erosion rate)
mat.max_temp = 300; % deg C
mat.min_temp = -200; % deg C
end
