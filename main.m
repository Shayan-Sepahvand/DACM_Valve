clc
clear
close all

addpath("./utility/")

%% ==========================================================
% Initialize models
% ==========================================================
acm   = dualACM();
cnt   = controller();
dyn   = dualACM_FD();
envs  = env();
envs2 = env2();

%% ==========================================================
% Load initial condition from previous impedance/contact stage
% ==========================================================
qini = load("./data/qin.mat");
qini = qini.qqd_opt(end, :);

q0 = qini(1:10)';
u0 = zeros(10, 1);

% Convert UAV/base coordinates to principal twist form if needed
q0(1:6) = dyn.get_principal_twist(q0(1:6));

%% ==========================================================
% Evaluate initial configuration
% ==========================================================
[g_cell, J_cell, F, Bq, K] = dyn.FD(q0, u0); %#ok<ASGLU>

p1_init = g_cell{10}(1:3, 4);
p2_init = g_cell{end}(1:3, 4);

init_valve_height = 0.5 * (p1_init(3) + p2_init(3));
init_arm_dist     = norm(p1_init - p2_init, 2);

%% ==========================================================
% Parameters
% ==========================================================
params = struct();

target_yaw = deg2rad(20);
Nstep = 5;

params.Nstep = Nstep;
params.init_valve_height = init_valve_height;
params.init_arm_dist     = init_arm_dist;

% ----------------------------------------------------------
% Valve geometry
% ----------------------------------------------------------
% If the valve center is known, use it directly:
valve_center_xy = [0; 0];

% If you want to estimate the center from the two contact points, use:
% valve_center_xy = 0.5 * (p1_init(1:2) + p2_init(1:2));

params.valve_center = [valve_center_xy; init_valve_height];

% Nominal valve radius
params.valve_radius = 0.2;

%% ==========================================================
% Penetration-depth/contact-radius preservation
% ==========================================================
% Positive penetration means the tip is inside the nominal valve radius.
delta1_0 = params.valve_radius - norm(p1_init(1:2) - valve_center_xy);
delta2_0 = params.valve_radius - norm(p2_init(1:2) - valve_center_xy);

% Effective contact radii that preserve the Stage-2 penetration depth.
params.R_contact_1 = params.valve_radius - delta1_0;
params.R_contact_2 = params.valve_radius - delta2_0;

% Numerically this is equivalent to:
% params.R_contact_1 = norm(p1_init(1:2) - valve_center_xy);
% params.R_contact_2 = norm(p2_init(1:2) - valve_center_xy);

params.R_contact_1 = max(params.R_contact_1, 1e-6);
params.R_contact_2 = max(params.R_contact_2, 1e-6);

% Recommended minimal hard constraints:
% - penetration/contact radius: hard
% - opposite grasp: soft objective, not hard
% - old distance: disabled
params.use_penetration_constraints   = true;
params.use_opposite_grasp_constraint = false;
params.use_distance_constraint       = false;

% Use desired path tracking for both arms in the objective
params.use_p1_path_tracking = true;

%% ==========================================================
% Generate desired circular valve-turning paths for both arms
% ==========================================================
v1_init = p1_init(1:2) - valve_center_xy;
v2_init = p2_init(1:2) - valve_center_xy;

start_angle_1 = atan2(v1_init(2), v1_init(1));
start_angle_2 = atan2(v2_init(2), v2_init(1));

angles_1 = linspace(start_angle_1, start_angle_1 + target_yaw, Nstep);
angles_2 = linspace(start_angle_2, start_angle_2 + target_yaw, Nstep);

p1_traj = zeros(3, Nstep);
p2_traj = zeros(3, Nstep);

for k = 1:Nstep
    p1_traj(:, k) = [valve_center_xy(1) + params.R_contact_1 * cos(angles_1(k));
                     valve_center_xy(2) + params.R_contact_1 * sin(angles_1(k));
                     params.init_valve_height];

    p2_traj(:, k) = [valve_center_xy(1) + params.R_contact_2 * cos(angles_2(k));
                     valve_center_xy(2) + params.R_contact_2 * sin(angles_2(k));
                     params.init_valve_height];
end

% The planner expects arm 2 path in g_des and arm 1 path in p1_des
params.g_des = p2_traj;
params.p1_des = p1_traj;

%% ==========================================================
% Optional: plot desired paths before optimization
% ==========================================================
figure;
hold on;
grid on;
axis equal;

plot3(p1_traj(1,:), p1_traj(2,:), p1_traj(3,:), ...
      '--', 'LineWidth', 2);

plot3(p2_traj(1,:), p2_traj(2,:), p2_traj(3,:), ...
      '--', 'LineWidth', 2);

plot3(p1_init(1), p1_init(2), p1_init(3), ...
      'o', 'MarkerSize', 8, 'LineWidth', 2);

plot3(p2_init(1), p2_init(2), p2_init(3), ...
      'o', 'MarkerSize', 8, 'LineWidth', 2);

xlabel('x [m]');
ylabel('y [m]');
zlabel('z [m]');

legend('Arm 1 desired path', ...
       'Arm 2 desired path', ...
       'Arm 1 initial', ...
       'Arm 2 initial', ...
       'Location', 'best');

title('Desired Valve-Turning Paths');
view(3);

%% ==========================================================
% Single-step kinetostatic solve for terminal warm start
% ==========================================================
x0 = [q0; u0];

kin = kinostatic(q0, u0, params);

[q_terminal, u_terminal, exitflag_kin, output_kin] = ...
    kin.solve_kinetostatics(dyn, cnt);

disp('Single-step kinetostatic exitflag:');
disp(exitflag_kin);

disp('Single-step kinetostatic output:');
disp(output_kin);

disp('Terminal warm-start joints:');
disp(q_terminal);

disp('Terminal warm-start inputs:');
disp(u_terminal);

[g_cell_terminal, ~, F_terminal, Bq_terminal, K_terminal] = ...
    dyn.FD(q_terminal, u_terminal); %#ok<ASGLU>

disp('Terminal arm 2 tip pose:');
disp(g_cell_terminal{end});

disp('Desired final arm 2 position:');
disp(p2_traj(:, end));

xf = [q_terminal; u_terminal];

%% ==========================================================
% Build warm-start trajectory
% ==========================================================
xk = zeros(numel(x0), Nstep);

for k = 1:Nstep
    alpha = (k - 1) / (Nstep - 1);
    xk(:, k) = (1 - alpha) * x0 + alpha * xf;
end

xk = reshape(xk, [], 1);

%% ==========================================================
% Multi-step kinetostatic path planning
% ==========================================================
planner = PathPlanner(q0, u0, params);

% Optional: check initial feasibility before fmincon
[c0, ceq0] = planner.path_constraints(xk, dyn); %#ok<ASGLU>
fprintf('Initial max equality violation: %.6e\n', max(abs(ceq0)));
fprintf('Initial norm equality violation: %.6e\n', norm(ceq0));

[Q_opt, U_opt, exitflag_path, output_path] = ...
    planner.solve_trajectory(xk, dyn, cnt);

disp('Path planner exitflag:');
disp(exitflag_path);

disp('Path planner output:');
disp(output_path);

disp('Optimal joint trajectory:');
disp(Q_opt);

disp('Optimal input trajectory:');
disp(U_opt);

%% ==========================================================
% Check final feasibility
% ==========================================================
x_opt_vec = reshape([Q_opt; U_opt], [], 1);

[c_final, ceq_final] = planner.path_constraints(x_opt_vec, dyn); %#ok<ASGLU>
fprintf('Final max equality violation: %.6e\n', max(abs(ceq_final)));
fprintf('Final norm equality violation: %.6e\n', norm(ceq_final));

%% ==========================================================
% Evaluate final configuration
% ==========================================================
[g_cell_final, ~, F_final, Bq_final, K_final] = ...
    dyn.FD(Q_opt(:, end), U_opt(:, end)); %#ok<ASGLU>

disp('Final arm 1 tip pose:');
disp(g_cell_final{10});

disp('Final arm 2 tip pose:');
disp(g_cell_final{end});

disp('Desired final arm 1 position:');
disp(p1_traj(:, end));

disp('Desired final arm 2 position:');
disp(p2_traj(:, end));

%% ==========================================================
% Extract actual paths for both arms
% ==========================================================
p1_actual = zeros(3, Nstep);
p2_actual = zeros(3, Nstep);

for k = 1:Nstep
    [g_cell_k, ~, ~, ~, ~] = dyn.FD(Q_opt(:, k), U_opt(:, k));

    p1_actual(:, k) = g_cell_k{10}(1:3, 4);
    p2_actual(:, k) = g_cell_k{end}(1:3, 4);
end

%% ==========================================================
% 3D plot: desired vs actual paths for both arms
% ==========================================================
figure;
hold on;
grid on;
axis equal;

% Desired paths
plot3(p1_traj(1,:), p1_traj(2,:), p1_traj(3,:), ...
      '--', 'LineWidth', 2);

plot3(p2_traj(1,:), p2_traj(2,:), p2_traj(3,:), ...
      '--', 'LineWidth', 2);

% Actual paths
plot3(p1_actual(1,:), p1_actual(2,:), p1_actual(3,:), ...
      'LineWidth', 2);

plot3(p2_actual(1,:), p2_actual(2,:), p2_actual(3,:), ...
      'LineWidth', 2);

% Initial actual points
plot3(p1_actual(1,1), p1_actual(2,1), p1_actual(3,1), ...
      'o', 'MarkerSize', 8, 'LineWidth', 2);

plot3(p2_actual(1,1), p2_actual(2,1), p2_actual(3,1), ...
      'o', 'MarkerSize', 8, 'LineWidth', 2);

% Final desired points
plot3(p1_traj(1,end), p1_traj(2,end), p1_traj(3,end), ...
      's', 'MarkerSize', 8, 'LineWidth', 2);

plot3(p2_traj(1,end), p2_traj(2,end), p2_traj(3,end), ...
      's', 'MarkerSize', 8, 'LineWidth', 2);

% Final actual points
plot3(p1_actual(1,end), p1_actual(2,end), p1_actual(3,end), ...
      'x', 'MarkerSize', 10, 'LineWidth', 2);

plot3(p2_actual(1,end), p2_actual(2,end), p2_actual(3,end), ...
      'x', 'MarkerSize', 10, 'LineWidth', 2);

xlabel('x [m]');
ylabel('y [m]');
zlabel('z [m]');

legend('Arm 1 desired path', ...
       'Arm 2 desired path', ...
       'Arm 1 actual path', ...
       'Arm 2 actual path', ...
       'Arm 1 initial actual', ...
       'Arm 2 initial actual', ...
       'Arm 1 desired final', ...
       'Arm 2 desired final', ...
       'Arm 1 actual final', ...
       'Arm 2 actual final', ...
       'Location', 'best');

title('Valve-Turning Desired vs Actual Tip Trajectories');
view(3);

%% ==========================================================
% Plot contact-radius preservation
% ==========================================================
r1_actual = zeros(1, Nstep);
r2_actual = zeros(1, Nstep);

for k = 1:Nstep
    r1_actual(k) = norm(p1_actual(1:2, k) - valve_center_xy);
    r2_actual(k) = norm(p2_actual(1:2, k) - valve_center_xy);
end

figure;
hold on;
grid on;

plot(1:Nstep, r1_actual, 'LineWidth', 2);
plot(1:Nstep, r2_actual, 'LineWidth', 2);

yline(params.R_contact_1, '--', 'LineWidth', 1.5);
yline(params.R_contact_2, '--', 'LineWidth', 1.5);

xlabel('Step');
ylabel('Contact radius [m]');

legend('Arm 1 actual radius', ...
       'Arm 2 actual radius', ...
       'Arm 1 desired contact radius', ...
       'Arm 2 desired contact radius', ...
       'Location', 'best');

title('Penetration/Normal-Force Preservation Check');

%% ==========================================================
% Print first five points
