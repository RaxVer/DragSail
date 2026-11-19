function mat = Aluminized_Mylar()
% Aluminized Mylar (BoPET) Drag Sail Material Profile
% Lightweight and cost-effective, but lower thermal stability.

mat.name = 'Aluminized Mylar';
mat.type = 'Polyester';
mat.density = 1390; % kg/m^3
mat.thickness = 5.0e-6; % 5.0 microns (m)
mat.areal_density = mat.density * mat.thickness; % kg/m^2
mat.youngs_modulus = 3.5e9; % 3.5 GPa (Pa)
mat.absorptivity = 0.14; 
mat.emissivity = 0.03; 
mat.uv_darkening = 0.10; % 10% optical reflectivity reduction over lifetime
mat.atox_resistance = 'Low-Moderate'; 
mat.atox_yield = 0.001e-24; % cm^3/atom (Effectively halted by Al2O3)
mat.max_temp = 150; % deg C
mat.min_temp = -70; % deg C
end
