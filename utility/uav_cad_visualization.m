
function h_patch = uav_cad_visualization(T, F_new,V_new) 
    
    Ts = eul2tform([0, 0, pi/2], 'ZYX');
    T =  T*Ts;
    
if gpuDeviceCount > 0  % Or use canUseGPU for a higher-level check
    % Move data to GPU
    T_device = gpuArray(T);
    V_new_device = gpuArray(V_new);
    
    % Apply transformation on GPU
    vertices_transformed_device = (T_device(1:3, 1:3) * V_new_device' + T_device(1:3, 4))';
    
    % Bring data back to CPU
    vertices_transformed = gather(vertices_transformed_device);
else
    % Process on CPU
    vertices_transformed = (T(1:3, 1:3) * V_new' + T(1:3, 4))';
end




    
    % Clear previous figure and set up the visualization
    clf; hold on; grid on; axis equal;
    xlabel('X'); ylabel('Y'); zlabel('Z');
    % title('ACMS Visualization');
    view(3); camlight; lighting phong;

    % Plot UAV model
    h_patch = patch('Faces', F_new, 'Vertices', vertices_transformed, ...
           'FaceColor', [0.7 0.7 0.7], 'EdgeColor', 'none', 'FaceAlpha', 0.8);


    % Force MATLAB to update the figure
    % drawnow; 
end



function plot_axes(T, scale)
    % Function to plot coordinate frame axes
    origin = T(1:3, 4);
    X = T(1:3, 1) * scale;
    Y = T(1:3, 2) * scale;
    Z = T(1:3, 3) * scale;
    
    % hold on;
    % quiver3(origin(1), origin(2), origin(3), X(1), X(2), X(3), 'r', 'LineWidth', 2);
    % quiver3(origin(1), origin(2), origin(3), Y(1), Y(2), Y(3), 'g', 'LineWidth', 2);
    % quiver3(origin(1), origin(2), origin(3), Z(1), Z(2), Z(3), 'b', 'LineWidth', 2);
end


