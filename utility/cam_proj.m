function [normalized_coord, Tcam, Zs]  = cam_proj(point_I, Ttip)

%% There is a static transformation between the tip and the camera frame 

%  there should be an offset and a pitch rotation with respect to the tip
% Rstatic = [0 1 0;...
%            1 0 0;...
%            0 0 -1;];
Rstatic = eye(3);
trstatic = [0;0;0];  % there is an offset from the tip to the camera origin (the camera origin position expressed in the tip frame)

Tstatic = [Rstatic trstatic;zeros(1,3) 1;];
Tcam =  Ttip * Tstatic;

% % desired to get the disired features. %comment when execute the ibvs

%%
npoint = size(point_I, 1);
Zs = zeros(npoint,1);
pixel_coord = zeros(npoint,2);
normalized_coord = zeros(npoint,2);
for jj = 1:npoint
    point_h = [point_I(jj, :), 1]';
    
    
    R = Tcam(1:3, 1:3);  % Rotation part
    d = Tcam(1:3, 4);    % Translation part
    
    % Inverse transformation
    R_inv = R.';            % Transpose of rotation matrix
    d_inv = -R_inv * d;     % Adjusted translation
    
    % Combine into the inverse transformation matrix
    T_inv = [R_inv, d_inv; 0, 0, 0, 1];
    
    
    % the homogenous world point expressed in the camera frame
    point_c = T_inv * point_h;
    % convert to Euclidean coordinates
    point_c = point_c/point_c(4);
    % this is the position of the point in the camera frame.
    point_e = point_c(1:3);
    Zs(jj) = point_e(3);
    %check if the points are behind the camera


    if point_e(3)<0 
        point_e = [inf inf inf]';
        disp("The point is located behind the camera")
    end





    %project it to camera plane
    f = 8e-4; %in meter
    rho = 1e-6; %effective pixel size in meter
    fp = f/rho; %changing focal length to pixel
    px = 400;
    py = 512;

    % Normalized coordinates are used for the image jacobian and we need to
    % extract them
    
    normalized_coord(jj,:) = [(point_e(1)/point_e(3));  (point_e(2)/point_e(3));];

    %
    xc = fp * (point_e(1)/point_e(3));
    yc = fp * (point_e(2)/point_e(3));
    
    %project it to pixel coordinate
    u = xc + px;
    v = yc + py;
    
    pixel_coord(jj,:) = [u, v];
end
    % if floor(t) == t
    % scatter(pixel_coord(1,1) , pixel_coord(1,2), 'blue')
    % hold on
    % scatter(pixel_coord(2,1) , pixel_coord(2,2), 'red')
    % hold on
    % scatter(pixel_coord(3,1) , pixel_coord(3,2), 'green')
    % hold on
    % scatter(pixel_coord(4,1) , pixel_coord(4,2), 'black')
    % hold on
    % xlim([0 1024])
    % ylim([0 1024])
    % grid on
    % end
end