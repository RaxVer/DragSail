% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function CameraUI = ui_camera_control(Scene, mode_callback)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
% Creates a UI panel for selecting the camera tracking mode.
%
% Inputs:
%   Scene            - The 3D viewer scene structure
%   mode_callback    - Function handle to execute when the mode is changed.
%                      It will pass the selected mode string as an argument.
%
% Outputs:
%   CameraUI - Structure containing the UI elements
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

    % Create a panel in the bottom left corner
    CameraUI.Panel = uipanel('Parent', Scene.Figure, ...
        'Title', 'Camera Controls', ...
        'FontSize', 12, ...
        'FontWeight', 'bold', ...
        'ForegroundColor', 'w', ...
        'BackgroundColor', [0.1 0.1 0.1], ...
        'Position', [0.02 0.05 0.2 0.15]);

    % Dropdown for Camera Mode
    CameraUI.ModeLabel = uicontrol('Parent', CameraUI.Panel, ...
        'Style', 'text', ...
        'String', 'Mode:', ...
        'ForegroundColor', 'w', ...
        'BackgroundColor', [0.1 0.1 0.1], ...
        'Units', 'normalized', ...
        'Position', [0.05 0.3 0.3 0.3]);

    CameraUI.ModeDropdown = uicontrol('Parent', CameraUI.Panel, ...
        'Style', 'popupmenu', ...
        'String', {'Free Camera', 'Satellite Follow', 'Top View'}, ...
        'Units', 'normalized', ...
        'Position', [0.4 0.3 0.55 0.3]);
        
    set(CameraUI.ModeDropdown, 'Callback', @(src, ~) on_mode_changed(src, mode_callback));

end

function on_mode_changed(src, mode_callback)
    % Extract the selected mode based on the dropdown index
    val = get(src, 'Value');
    switch val
        case 1
            mode = 'Free';
        case 2
            mode = 'Follow';
        case 3
            mode = 'Top';
    end
    
    % Execute callback
    mode_callback(mode);
end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
