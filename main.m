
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
global init_valve_height init_arm_dist p_traj

acm = dualACM();
cnt = controller();
dyn = dualACM_FD();
envs = env();
envs2 = env2();

qini = load("qin.mat");
qini = qini.qqd_opt(end,:);
tmax = 10;
q0 = qini(1:10)';
u0 = zeros(10,1);
% calcluate initial distance and radius
[g_cell, J_cell, F, Bq, K] = dyn.FD(q0, u0);
p1 = g_cell{10}(1:3, 4); 
p2 = g_cell{end}(1:3, 4);
init_valve_height = (p1(3)+p2(3))/2;
init_arm_dist = norm(p1-p2, 2);
% 




% --- Parameters ---
D = init_arm_dist;                 % init_arm_dist
Z0 =init_valve_height;                % init_valve_height
target_yaw = deg2rad(5);   % 45 degrees
num_steps = 20;

% --- 1. Find the Valve Center and Radius ---
% Get initial positions of Arm 1 (index 10) and Arm 2 (last)
p1_init = g_cell{10}(1:3, 4);
p2_init = g_cell{end}(1:3, 4);

% Center of the valve (Midpoint)
C = (p1_init + p2_init) / 2;

% Radius of the circle (half the distance between arms)
R = D / 2; 

% --- 2. Generate Position Trajectory ---
% Calculate the initial angle of Arm 2 relative to the center
initial_vector = p2_init - C;
start_angle = atan2(initial_vector(2), initial_vector(1));

angles = linspace(start_angle, start_angle + target_yaw, num_steps);
p_traj = zeros(3, num_steps);

for i = 1:num_steps
    theta = angles(i);
    % Circular path in XY plane, constant Z height
    p_traj(1, i) = C(1) + R * cos(theta); % X
    p_traj(2, i) = C(2) + R * sin(theta); % Y
    p_traj(3, i) = Z0;                    % Z
end


% --- Setup Parameters ---
Nq = 10; % Number of Degrees of Freedom
Nu = 10; % Number of Actuators

% Initialize your objects
% dyn = ... (Your robot dynamics object)
% envs = ... (Your environment parameters)

% Initial guesses
q0 = zeros(Nq, 1); 
u0 = zeros(Nu, 1); 
x0 = [q0; u0]; 

% Constraints on joints
qmin = -100 * ones(Nq, 1);
qmax =  100 * ones(Nq, 1);

% Bounds for the full state vector x = [q; u]
% u typically has no bounds, or very large ones
lb = [qmin; -inf(Nu, 1)];
ub = [qmax;  inf(Nu, 1)];

% --- Run Solver ---
[q_opt, u_opt] = solve_kinetostatics(x0, dyn, envs, lb, ub);

% Results
disp('Optimal Joints:'); disp(q_opt);
disp('Optimal Inputs:'); disp(u_opt);
[g_cell, ~, F, Bq, K] = dyn.FD(q_opt, u_opt);
    
g_cell{end}
















% ================================================================
function [c, ceq] = constraint_func(x, dyn, envs)
global init_valve_height init_arm_dist
    % 1. Unpack variables
    Nq = 10;
    Nu = 10;
    q = x(1:Nq);
    u = x(Nq+1 : Nq+Nu);    
    
    % 2. Get dynamics matrices (Use the solver's 'q' and 'u', NOT 'q0')
    [g_cell, ~, F, Bq, K] = dyn.FD(q, u);
    
    % --- EQUALITY CONSTRAINTS (ceq = 0) ---
    
    % Constraint A: Kinetostatic equilibrium
    % Physics must balance: K*q = B*u + F
    ceq_equilibrium = K*q - Bq*u - F;
    
    % Constraint B: Task Geometry (Valve Turning)
    % Extract positions of Arm 1 (index 10) and Arm 2 (last index)
    p1 = g_cell{10}(1:3, 4);
    p2 = g_cell{end}(1:3, 4);
    
    % Distance between arms must remain constant (using squared distance)
    dist_err = (p1 - p2)' * (p1 - p2) - init_arm_dist^2;
    
    % Both arms must stay at the same global Z height
    z1_err = p1(3) - init_valve_height;
    z2_err = p2(3) - init_valve_height;
    
    % Combine all equalities
    ceq = [ceq_equilibrium; 
           dist_err; 
           z1_err; 
           z2_err];
    
    % --- INEQUALITY CONSTRAINTS (c <= 0) ---
    c = []; % Empty if you have no collisions or joint limits here
end

%% 
function [q_opt, u_opt] = solve_kinetostatics(x0, dyn, envs, lb, ub)
    % Optimization Options
    options = optimoptions('fmincon', ...
        'Display', 'iter', ...
        'Algorithm', 'sqp', ...
        'MaxFunctionEvaluations', 5000, ...
        'ConstraintTolerance', 1e-6);
    
    % Call fmincon
    % @(x) objective_func(x, dyn, envs) passes extra parameters to the cost function
    % @(x) constraint_func(x, dyn, envs) passes extra parameters to the constraints
    [x_opt, ~] = fmincon(@(x) objective_func(x, dyn, envs), ...
                         x0, [], [], [], [], lb, ub, ...
                         @(x) constraint_func(x, dyn, envs), options);
                             
    % Unpack the optimized variables
    Nq = 10;
    q_opt = x_opt(1:Nq);
    u_opt = x_opt(Nq+1 : end);

end

function cost = objective_func(x, dyn, envs)
    % 1. Unpack q
    global p_traj
    Nq =10;
    q = x(1:Nq);
    
    % 2. Get Forward Kinematics (u doesn't affect pose, so we use zeros)
    [g_cell, ~, ~, ~, ~] = dyn.FD(q, zeros(10, 1));
    g_current = g_cell{end}; 
    g_target = g_cell{end}; % Ensure this is defined in your envs
    g_target(1:3,4)=p_traj(:,1);

   %      0.0001    0.9998   -0.0179   -0.0036
   %  0.9998   -0.0005   -0.0206    0.1900
   % -0.0206   -0.0179   -0.9996    1.6998
   %       0         0         0    1.0000
    % 3. Error Calculation (SE(3) Log Map)
    % Assuming your helper functions: ginv, angle_axis_from_T, log_map, vee
    g_e = ginv(g_target) * g_current; 
    [theta_e, ~] = angle_axis_from_T(g_e);
    theta_e = 1e-5;
    % The error twist represents the distance in SE(3)
    error_twist = vee(log_map(g_e, theta_e)); 
    
    % Return scalar cost
    cost = 0.5 * norm(error_twist)^2;
end



function log_g = log_map(g, theta)
    % Compute the logarithm of the matrix g based on the given formula

    % Identity matrix of the same size as g
    I4 = eye(4,4);  

    % Compute trigonometric terms
    csc_theta2 = csc(theta / 2);
    sec_theta2 = sec(theta / 2);
    
    % Compute coefficients
    coeff = (1/8) * csc_theta2^3 * sec_theta2;
    
    % Compute matrix terms
    term1 = (theta * cos(2*theta) - sin(2*theta)) * I4;
    term2 = (theta * cos(theta) + 2*theta * cos(2*theta) - sin(theta) - sin(2*theta)) * g;
    term3 = (2*theta * cos(theta) + theta * cos(2*theta) - sin(theta) - sin(2*theta)) * (g*g);
    term4 = (theta * cos(theta) - sin(theta)) * (g*g*g);
    
    % Compute the final log(g)
    log_g = coeff * (term1 - term2 + term3 - term4);
end


function [theta, w] = angle_axis_from_T(T)
    R = T(1:3, 1:3); % Extract rotation matrix
    theta = acos(max(min((trace(R) - 1) / 2, 1), -1)); % Compute rotation angle

    if abs(theta) < 1e-6
        w = [0; 0; 0]; % No rotation
    else
        w = (1 / (2 * sin(theta))) * [R(3,2) - R(2,3); R(1,3) - R(3,1); R(2,1) - R(1,2)];
    end
end

function g = ginv(g) % optimized on 31.05.2022
g = [ g(1,1), g(2,1), g(3,1), - g(1,1)*g(1,4) - g(2,1)*g(2,4) - g(3,1)*g(3,4);...
      g(1,2), g(2,2), g(3,2), - g(1,2)*g(1,4) - g(2,2)*g(2,4) - g(3,2)*g(3,4);...
      g(1,3), g(2,3), g(3,3), - g(1,3)*g(1,4) - g(2,3)*g(2,4) - g(3,3)*g(3,4);...
      0, 0, 0, 1];
end

function yhat = vee(y)
         
    yhat = [0.5*(y(3,2) - y(2,3)); 0.5*(y(1,3) - y(3,1)); 0.5*(y(2,1) - y(1,2)); y(1:3, 4)];% se(3) to [6,1]

end