function status = fk(q)


q = q';
%% Define the Soft Arm
larm = 1;                    % Length of each soft link segment [m]
L_uav = 0.3;
cz = 0.025;

%% Define the Twist
nGauss = 5;            % Number of Gaussian Quadrature points
[Xs,Ws,nip] = GaussQuadrature(nGauss);
B = [1, 0, 0, 0, 0, 0;
     0, 1, 0, 0, 0, 0]';    
xi_stars  = [0,0,0,0,0,1]';

%% Dynamics
ndof = 8;  
% q = y(1:ndof,end);

g_cell = cell(10,1);
g_ini = eye(4);

% Free joint
xi_uav = q(1:6);
xi_dot_uav = zeros(6,1);

[g_joint, Tg, Tgd] = variable_expmap_gTgTgd(xi_uav, xi_dot_uav);
g_cell{1} = g_ini * g_joint; 

% UAV Frames
gi_r = [eye(3), [0;0;-cz]; [0 0 0 1]];
g_cell{2} = g_cell{1} * gi_r;

gf_r = [eye(3), [0;0;-(L_uav-cz)]; [0 0 0 1]];
g_cell{3} = g_cell{2} * gf_r;

gi_s = [0, 1, 0,  0;
        1, 0, 0,  0;
        0, 0,-1,  0;
        0, 0, 0,  1];
g_cell{4} = g_cell{3} * gi_s;

q_here = q(7:8);
qd_here = [0;0];

Lscale = larm;
g_cell{4}(1:3,4) = g_cell{4}(1:3,4) / Lscale;

k = 5;
for ii = 2:nip  
    H = Xs(ii) - Xs(ii-1);
    xi_here = H * (B*q_here + xi_stars);
    xi_dot_here = H * B * qd_here;
    [gh, Tg, Tgdot] = variable_expmap_gTgTgd(xi_here, xi_dot_here);
    g_cell{k} = g_cell{k-1} * gh;
    k = k + 1;
end

%% **Ensure Output Function Returns Status**
status = g_cell;

end
