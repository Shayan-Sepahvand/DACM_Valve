


function animation_generator(stl_file, qmat)


for i = 1:size(qmat,1)
g_cells{i}= fk(qmat(i,:));
end
%% UAV Point test
% stl_file = './x500v2-frame.stl';
% % Load the STL file
stl_data = stlread(stl_file);

scale_factor = 0.004;
reduction_factor = 0.01;

% Scale the model to match real dimensions
scaled_vertices = stl_data.Points * scale_factor;

% Reduce mesh complexity
[F_new, V_new] = reducepatch(stl_data.ConnectivityList, scaled_vertices, reduction_factor);

h_patch = []; % Store UAV mesh handle
tip_positions = [];
% 
% videoFile = 'dynamic_figure.mp4';  % Output video file
v = VideoWriter('dynamic_figure.avi', 'Motion JPEG AVI');
v.FrameRate = 20;  % Set frame rate (adjust as needed)
open(v); % Open the video file for writing\
fig = figure;
fig.Position = [300, 300, 1920, 1080]; % Set figure size to 1080p

% set(gca, 'Units', 'pixels', 'Position', [50, 50, 1820, 980]); % Keep axes inside figure
    % for i = 1:100:numel(g_cells)
    for i = 1:100:numel(g_cells)

        gcellli = g_cells{i};
        Tuav = gcellli{1};
        % Remove the previous UAV model if it exists
        if ~isempty(h_patch)
            delete(h_patch);
        end
    
        % Update UAV visualization
        uav_cad_visualization(Tuav, F_new,V_new);
        hold on
        acms_visulization(gcellli)
        azimuth = -65;
        elevation = 10;
        view(azimuth, elevation);
        xlim([-1,6])
        ylim([-2,2])
        zlim([2,6])
            
       


        gtip = gcellli{end};
        postip = gtip(1:3,4);
        tip_positions = [tip_positions; postip'];  % Store the tip positions
        hold on
        plot3(tip_positions(:,1), tip_positions(:,2), tip_positions(:,3), 'b--', 'LineWidth', 1.5)

        hold on
        x_c = 5;
        z_c = 3;
        L = 0.2;  % side length of the triangle
        
        % Height from center to vertices
        h = sqrt(3)/3 * L;
        
        % Compute vertices in clockwise order (Y-axis varies)
        point_I = [x_c,       0,        z_c + 2/3*h;   % top vertex
                   x_c,  -L/2,          z_c - 1/3*h;     % bottom left
                   x_c,   L/2,          z_c - 1/3*h];    % bottom right

        % Draw the 3D triangle
        fill3(point_I(:,1), point_I(:,2), point_I(:,3), 'cyan', 'FaceAlpha', 0.3, 'EdgeColor', 'k', 'LineWidth', 1.5);

        % Define the x-origin and size of the cube
        x0 = 2;
        y0 = -1;
        z0 = 2.5;
        Lx = 0.5;  % length along x (thinner)
        Ly = 2;    % length along y
        Lz = 2;    % length along z
        vertices = [
            x0,       y0,       z0;          % V1
            x0,       y0+Ly,    z0;          % V2
            x0,       y0+Ly,    z0+Lz;       % V3
            x0,       y0,       z0+Lz;       % V4
            x0+Lx,    y0,       z0;          % V5
            x0+Lx,    y0+Ly,    z0;          % V6
            x0+Lx,    y0+Ly,    z0+Lz;       % V7
            x0+Lx,    y0,       z0+Lz        % V8
        ];

        
        % Define each face as a list of vertex indices
        faces = [
            1 2 3 4;  % left
            5 6 7 8;  % right
            1 5 8 4;  % bottom
            2 6 7 3;  % top
            1 2 6 5;  % front
            4 3 7 8   % back
        ];
        
        % Plot each face
        hold on
        for ii = 1:size(faces, 1)
            f = faces(ii, :);
            fill3(vertices(f, 1), vertices(f, 2), vertices(f, 3), ...
                'yellow', 'FaceAlpha', 0.2, 'EdgeColor', 'k', 'LineWidth', 1.2);
        end             

        legend({"", "","Tip Trace","Features", "Environment"}, 'Location', 'north', 'FontSize', 18)
        t_current = (i-1) / 1000;
        h_time = text(0.5, 1.02, '', ...
      'Units', 'normalized', ...
      'HorizontalAlignment', 'center', ...
      'FontSize', 24, ...
      'FontWeight', 'bold', ...
      'Interpreter', 'latex');
        h_time.String = sprintf('Time: %.2f s', t_current);

        a=gca;
        a.FontSize = 18;
        a.FontWeight = 'bold';  % Make axis ticks bold
        drawnow
        i
        % Capture frame with consistent size
        frame = getframe(fig); 
        img = frame2im(frame); % Convert to image
        img = imresize(img, [1080, 1920]); % Resize to match video resolution
        writeVideo(v, img);
    end
close(v);


end



