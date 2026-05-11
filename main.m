clc
clear
close all

addpath("./utility/")

%% ==========================================================
% Initialize models
% ==========================================================
acm   = dualACM(); %#ok<NASGU>
cnt   = controller();
dyn   = dualACM_FD();

%% ==========================================================
% Load initial condition from previous contact/impedance stage
% ==========================================================
qini = load("./data/qin.mat");
qini = qini.qqd_opt(end, :);

q0 = qini(1:10)';
u0 = zeros(10, 1);

q0(1:6) = dyn.get_principal_twist(q0(1:6));

%% ==========================================================
% Evaluate initial tip positions
% ==========================================================
[g_cell, ~, ~, ~, ~] = dyn.FD(q0, u0);

p1_init = g_cell{10}(1:3, 4);
p2_init = g_cell{end}(1:3, 4);

init_valve_height = 0.5 * (p1_init(3) + p2_init(3));

%% ==========================================================
% Parameters
% ==========================================================
params = struct();

params.Nstep = 5;
target_yaw = deg2rad(45);

% Finite bounds improve numerical conditioning
params.qmin = -100 * ones(10, 1);
params.qmax =  100 * ones(10, 1);

params.umin = -100 * ones(10, 1);
params.umax =  100 * ones(10, 1);

% Valve geometry
valve_center_xy = [0; 0];
params.valve_center = [valve_center_xy; init_valve_height];

% For this simplified case, radius comes from the actual initial tip radii
R1 = norm(p1_init(1:2) - valve_center_xy);
R2 = norm(p2_init(1:2) - valve_center_xy);

params.R1 = max(R1, 1e-6);
params.R2 = max(R2, 1e-6);

%% ==========================================================
% Generate desired circular paths
% ==========================================================
v1_init = p1_init(1:2) - valve_center_xy;
v2_init = p2_init(1:2) - valve_center_xy;

start_angle_1 = atan2(v1_init(2), v1_init(1));
start_angle_2 = atan2(v2_init(2), v2_init(1));

angles_1 = linspace(start_angle_1, start_angle_1 + target_yaw, params.Nstep);
angles_2 = linspace(start_angle_2, start_angle_2 + target_yaw, params.Nstep);

p1_traj = zeros(3, params.Nstep);
p2_traj = zeros(3, params.Nstep);

for k = 1:params.Nstep
    p1_traj(:, k) = [valve_center_xy(1) + params.R1 * cos(angles_1(k));
                     valve_center_xy(2) + params.R1 * sin(angles_1(k));
                     init_valve_height];

    p2_traj(:, k) = [valve_center_xy(1) + params.R2 * cos(angles_2(k));
                     valve_center_xy(2) + params.R2 * sin(angles_2(k));
                     init_valve_height];
end

% Planner convention
params.p1_des = p1_traj;
params.g_des  = p2_traj;

% Fix initial generalized state or not
params.fix_initial_q = true;

%% ==========================================================
% Plot desired circular paths
% ==========================================================
figure;
hold on
grid on
axis equal

plot3(p1_traj(1,:), p1_traj(2,:), p1_traj(3,:), '--', 'LineWidth', 2);
plot3(p2_traj(1,:), p2_traj(2,:), p2_traj(3,:), '--', 'LineWidth', 2);

plot3(p1_init(1), p1_init(2), p1_init(3), 'o', 'MarkerSize', 8, 'LineWidth', 2);
plot3(p2_init(1), p2_init(2), p2_init(3), 'o', 'MarkerSize', 8, 'LineWidth', 2);

xlabel('x [m]')
ylabel('y [m]')
zlabel('z [m]')

legend('Arm 1 desired path', ...
       'Arm 2 desired path', ...
       'Arm 1 initial', ...
       'Arm 2 initial', ...
       'Location', 'best')

title('Desired Circular Valve-Turning Paths')
view(3)

%% ==========================================================
% Single-step terminal kinetostatic solve
% ==========================================================
kin = kinostatic(q0, u0, params);

[q_terminal, u_terminal, exitflag_kin, output_kin] = ...
    kin.solve_kinetostatics(dyn, cnt);

disp('Single-step kinetostatic exitflag:')
disp(exitflag_kin)

disp('Single-step kinetostatic output:')
disp(output_kin)

xf = [q_terminal; u_terminal];
x0 = [q0; u0];

%% ==========================================================
% Build warm-start trajectory
% ==========================================================
xk = zeros(numel(x0), params.Nstep);

for k = 1:params.Nstep
    alpha = (k - 1) / (params.Nstep - 1);
    xk(:, k) = (1 - alpha) * x0 + alpha * xf;
end

xk = reshape(xk, [], 1);

%% ==========================================================
% Multi-step path planning
% ==========================================================
planner = PathPlanner(q0, u0, params);

[c0, ceq0] = planner.path_constraints(xk, dyn); %#ok<ASGLU>
fprintf('Initial max equality violation: %.6e\n', max(abs(ceq0)));
fprintf('Initial norm equality violation: %.6e\n', norm(ceq0));

[Q_opt, U_opt, exitflag_path, output_path] = ...
    planner.solve_trajectory(xk, dyn, cnt);

disp('Path planner exitflag:')
disp(exitflag_path)

disp('Path planner output:')
disp(output_path)

%% ==========================================================
% Extract actual paths
% ==========================================================
p1_actual = zeros(3, params.Nstep);
p2_actual = zeros(3, params.Nstep);

for k = 1:params.Nstep
    [g_cell_k, ~, ~, ~, ~] = dyn.FD(Q_opt(:, k), U_opt(:, k));

    p1_actual(:, k) = g_cell_k{10}(1:3, 4);
    p2_actual(:, k) = g_cell_k{end}(1:3, 4);
end

%% ==========================================================
% Plot desired vs actual
% ==========================================================
figure;
hold on
grid on
axis equal

plot3(p1_traj(1,:), p1_traj(2,:), p1_traj(3,:), '--', 'LineWidth', 2);
plot3(p2_traj(1,:), p2_traj(2,:), p2_traj(3,:), '--', 'LineWidth', 2);

plot3(p1_actual(1,:), p1_actual(2,:), p1_actual(3,:), 'LineWidth', 2);
plot3(p2_actual(1,:), p2_actual(2,:), p2_actual(3,:), 'LineWidth', 2);

plot3(p1_actual(1,1), p1_actual(2,1), p1_actual(3,1), ...
      'o', 'MarkerSize', 8, 'LineWidth', 2);

plot3(p2_actual(1,1), p2_actual(2,1), p2_actual(3,1), ...
      'o', 'MarkerSize', 8, 'LineWidth', 2);

plot3(p1_actual(1,end), p1_actual(2,end), p1_actual(3,end), ...
      'x', 'MarkerSize', 10, 'LineWidth', 2);

plot3(p2_actual(1,end), p2_actual(2,end), p2_actual(3,end), ...
      'x', 'MarkerSize', 10, 'LineWidth', 2);

xlabel('x [m]')
ylabel('y [m]')
zlabel('z [m]')

legend('Arm 1 desired path', ...
       'Arm 2 desired path', ...
       'Arm 1 actual path', ...
       'Arm 2 actual path', ...
       'Arm 1 initial actual', ...
       'Arm 2 initial actual', ...
       'Arm 1 final actual', ...
       'Arm 2 final actual', ...
       'Location', 'best')

title('Valve-Turning Desired vs Actual Tip Trajectories')
view(3)

%% ==========================================================
% Print first few points
% ==========================================================
disp('Arm 1 desired, first five points:')
disp(p1_traj(:, 1:min(5, params.Nstep)))

disp('Arm 1 actual, first five points:')
disp(p1_actual(:, 1:min(5, params.Nstep)))

disp('Arm 2 desired, first five points:')
disp(p2_traj(:, 1:min(5, params.Nstep)))

disp('Arm 2 actual, first five points:')
disp(p2_actual(:, 1:min(5, params.Nstep)))

