function mat = Teflon_FEP()
% Aluminized Teflon FEP Drag Sail Material Profile
% Incredible environmental stability and UV resistance, but heavier.

mat.name = 'Aluminized Teflon FEP';
mat.type = 'Fluoropolymer';
mat.density = 2150; % kg/m^3
mat.thickness = 25.4e-6; % 25.4 microns (1 mil)
mat.areal_density = mat.density * mat.thickness; % kg/m^2
mat.youngs_modulus = 0.5e9; % 0.5 GPa (Pa)
mat.absorptivity = 0.14; 
mat.emissivity = 0.05; 
mat.uv_darkening = 0.05; % High UV stability (5% darkening factor)
mat.atox_resistance = 'Very High'; 
mat.atox_yield = 0.3e-24; % cm^3/atom (FEP erosion rate)
mat.max_temp = 200; % deg C
mat.min_temp = -250; % deg C
end
