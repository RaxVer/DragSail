% ========================================================================
% create_earth.m
% ========================================================================
%
% Creates a textured Earth model for the Mission Viewer.
%
% Inputs
% ------
%
%   Scene
%       Structure returned by init_scene()
%
%   Re
%       Earth radius (km)
%
% Outputs
% -------
%
%   Earth
%       Structure containing Earth graphics objects.
%
% ========================================================================

function Earth = create_earth(Scene, Re)

%% Earth Mesh Resolution

resolution = 500;

[X,Y,Z] = sphere(resolution);

%% Texture File

textureFile = fullfile( ...
    'Assets', ...
    'BlueMarbleModel.jpg');

%% Load Earth Texture

if exist(textureFile,'file')

    texture = imread(textureFile);

    % Ensure RGB image
    if size(texture,3) == 1
        texture = repmat(texture,[1 1 3]);
    end

else

    warning('Blue Marble texture not found. Using default texture.');

    texture = uint8(zeros(resolution+1,resolution+1,3));

    texture(:,:,1) = 80;
    texture(:,:,2) = 120;
    texture(:,:,3) = 220;

end

texture = flipud(texture);

%% Create Earth Surface

Earth.Body = surf( ...
    Scene.Axes,...
    Re*X,...
    Re*Y,...
    Re*Z,...
    texture,...
    'FaceColor','texturemap',...
    'EdgeColor','none');

%% Surface Appearance

material(Earth.Body,'shiny');

set(Earth.Body,...
    'AmbientStrength',0.9,...
    'DiffuseStrength',1.0,...
    'SpecularStrength',0.25,...
    'SpecularExponent',30);

%% Store Information

Earth.Radius = Re;

Earth.TextureFile = textureFile;

Earth.RotationAngle = 0;

end
