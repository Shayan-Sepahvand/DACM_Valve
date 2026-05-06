
clc
clear all
close all
%% 
addpath("./utility/")

% this is the pipeline: do the impedance control
% once reached the steady state interaction force, at the valve turning
% stage, try to solve the following optimizatoin problem: the environmen
% constraint is that the distance between the two tips should remian the
% same as the one in the impedance stage, then the Z value also should be
% the same while satisfing the kinetostatic constraint. this can be
% investigated in presence of uav actuator limits, the graphs we are
% intereseted in can be normal focre and the visulizatoin of the valve
% turning operatiopn.

% 

%% 

acm = dualACM();
cnt = controller();
dyn = dualACM_FD();
envs = env();
envs2 = env2();

qini = load("./data/qin.mat");
qini = qini.qqd_opt(end,:);
q0 = qini(1:10)';
u0 = zeros(10,1);


q0(1:6) = dyn.get_principal_twist(q0(1:6));

[g_cell, J_cell, F, Bq, K] = dyn.FD(q0, u0);
p1 = g_cell{10}(1:3, 4); 
p2 = g_cell{end}(1:3, 4);
init_valve_height = (p1(3)+p2(3))/2;
init_arm_dist = norm(p1-p2, 2);
% 




% --- Parameters ---
params.init_arm_dist = init_arm_dist;                 % init_arm_dist
params.init_valve_height = init_valve_height;                % init_valve_height
target_yaw = deg2rad(20);   % 20 degrees
Nstep = 20;
params.Nstep = Nstep;
% --- 1. Find the Valve Center and Radius ---
% Get initial positions of Arm 1 (index 10) and Arm 2 (last)
p1_init = g_cell{10}(1:3, 4);
p2_init = g_cell{end}(1:3, 4);

% Center of the valve (Midpoint)
C = (p1_init + p2_init) / 2;

% Radius of the circle (half the distance between arms)
R = params.init_arm_dist / 2; 

% --- 2. Generate Position Trajectory ---
% Calculate the initial angle of Arm 2 relative to the center
initial_vector = p2_init - C;
start_angle = atan2(initial_vector(2), initial_vector(1));

angles = linspace(start_angle, start_angle + target_yaw, Nstep);
p_traj = zeros(3, Nstep);

for i = 1:Nstep
    theta = angles(i);
    % Circular path in XY plane, constant Z height
    p_traj(1, i) = C(1) + R * cos(theta); % X
    p_traj(2, i) = C(2) + R * sin(theta); % Y
    p_traj(3, i) = params.init_valve_height;                    % Z
end

params.g_des = p_traj;
% plot3(p_traj(1,:), p_traj(2,:), p_traj(3,:))
% ────────────────────────────────────────────────────────────────────────────────────────────────────
% obtain a warm start for the path planning problem
% q0 = zeros(10,1);
% u0 = zeros(8,1);
x0 = [q0;u0];
kin = kinostatic(q0, u0, params);
[q_opt, u_opt] = kin.solve_kinetostatics(dyn, cnt);

disp('Optimal Joints:'); disp(q_opt);
disp('Optimal Inputs:'); disp(u_opt);
[g_cell, ~, F, Bq, K] = dyn.FD(q_opt, u_opt);
disp('tip pose:'); disp(g_cell{end});
disp('des tip pose:'); disp(p_traj(:,end));


xf = [q_opt; u_opt]; 
% ────────────────────────────────────────────────────────────────────────────────────────────────────
% FIXED — shift index to 1-based
for k = 1:Nstep
    xk{k} = x0 .* (1 - ((k-1)/(Nstep-1))) + (((k-1)/(Nstep-1)) .* xf);
end
xk = cell2mat(xk);   % → [numel(x0), Nstep]
xk = reshape(xk, [], 1);
% ────────────────────────────────────────────────────────────────────────────────────────────────────
planner = PathPlanner(q0, u0, params);
[q_opt, u_opt] = planner.solve_trajectory(xk,dyn, cnt);

disp('Optimal Joints:'); disp(q_opt);
disp('Optimal Inputs:'); disp(u_opt);
[g_cell, ~, F, Bq, K] = dyn.FD(q_opt(:,end), u_opt(:,end));
disp('tip pose:'); disp(g_cell{end});
disp('des tip pose:'); disp(p_traj(:,end));



   % -0.0817    0.8079   -0.5836   -0.0140
   %  0.3618   -0.5216   -0.7727    0.1896
   % -0.9287   -0.2743   -0.2497    1.6998
   %       0         0         0    1.0000