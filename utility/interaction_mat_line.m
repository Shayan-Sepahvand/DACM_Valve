
function L = interaction_mat_line(f, plane)
% recursive function
    
Nfeature = size(f, 2);

    if Nfeature > 1
        L = [];
        % recurse for each point
        for i=1:Nfeature
            L = [L; interaction_mat_line(f(:,i), plane(:,i))];
        end
        return;
    end
    
    theta = f(1); rho = f(2);
    sth = sin(theta); cth = cos(theta);

    a = plane(1); b = plane(2); c = plane(3); d = plane(4);

    lam_th = (-a*cth + b*sth ) / d;
    lam_rho = (a*rho*sth + b*rho*cth + c) / d;

    L = [
         rho*sth, rho*cth, 1, lam_th*sth, lam_th*cth,  -rho*lam_th
         cth*(1 + rho^2), -sth*(1 + rho^2), 0, lam_rho*sth, lam_rho*cth, -lam_rho*rho,
    ];
end


% function L = interaction_mat_line(line_feature, Zs)
% 
% % % % 
% 
% % ------>>>>>>. DO NOT FORGET TO SWAP THE First 3 Columns and the last 3 as
% % the camera twist is aggregated this way vc = [omega; lin];
% 
% % % % 
% % Position of the world point in the camera frame is noormalized_coord
% % The normalized coordinates are aggragated in the columns
% % The Z component all of the world points expressed in the camera frame 
% % line_1 = lines{1};
% theta = line_feature(1);
% rho   = line_feature(2);
% 
% 
% % aX + bY + cZ + d = 0
% % all of the lines lie in the plane X=3, thus a=1, b=0 and c = 0, d = -3;
% a = 0;
% b = 0;
% c = -1;
% d = 3;
% % L3d = zeros(2,6,4);
% % d = mean(Zs);
% 
% st = sin(theta);
% ct = cos(theta);
% % L = zeros(2,6);
% lt = (a * st - b * ct)/d;
% lr = (a * rho * ct + b * rho * st + c)/d;
% % Define the Jacobian matrix J_l
% L = [-rho * ct,        -rho * st,      -1,  lt * ct,  lt * st,  -lt * rho;
%     (1 + rho^2) * st,  -(1 + rho^2) * ct,  0,  lr * ct,  lr * st,  -lr * rho, ];
% 
% end