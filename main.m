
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
u0 = zeros(8,1);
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
target_yaw = deg2rad(45);   % 45 degrees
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
global init_valve_height init_arm_dist p_traj

N = 10; % Number of samples in the trajectory
Nq = 10; % Number of Degrees of Freedom
Nu = 8;  % Number of Actuators

% Initialize your objects
% dyn = ... 
% envs = ... 

% Initial guess (We stack the guess N times)
q0 = zeros(Nq, 1); 
u0 = zeros(Nu, 1); 
x0_step = [q0; u0];
x0 = repmat(x0_step, N, 1); % 360x1 vector for N=20

% Constraints on joints (Repeated N times)
qmin = -100 * ones(Nq, 1);
qmax =  100 * ones(Nq, 1);
lb_step = [qmin; -inf(Nu, 1)];
ub_step = [qmax;  inf(Nu, 1)];

lb = repmat(lb_step, N, 1);
ub = repmat(ub_step, N, 1);

% --- Run Solver ---
[Q_opt, U_opt] = solve_trajectory(x0, dyn, N, Nq, Nu, lb, ub);

% Results
disp('Optimization Finished!');

[g_cell, ~, F, Bq, K] = dyn.FD(Q_opt, U_opt);

g_cell{end}

% ================================================================
%% Solver Function
function [Q_opt, U_opt] = solve_trajectory(x0, dyn, N, Nq, Nu, lb, ub)
    % Optimization Options
    options = optimoptions('fmincon', ...
        'Display', 'iter', ...
        'Algorithm', 'sqp', ...
        'MaxFunctionEvaluations', 50000, ... 
        'ConstraintTolerance', 1e-5);
    
    % Notice we now pass 'dyn' into the path_objective
    [x_opt, ~] = fmincon(@(x) path_objective(x, dyn, N, Nq, Nu), ...
                         x0, [], [], [], [], lb, ub, ...
                         @(x) path_constraints(x, dyn, N, Nq, Nu), options);
                             
    % Unpack the huge x vector back into matrices
    x_mat = reshape(x_opt, Nq + Nu, N);
    Q_opt = x_mat(1:Nq, :);
    U_opt = x_mat(Nq+1:end, :);
end

% ================================================================
%% Objective Function (Equation 20 + Final Pose Cost)
function cost = path_objective(x, dyn, N, Nq, Nu)
    global p_traj
    
    % Reshape the flat vector into a matrix for easy indexing
    x_mat = reshape(x, Nq + Nu, N);
    Q = x_mat(1:Nq, :);
    U = x_mat(Nq+1:end, :);
    
    % 1. Calculate Smoothness Cost
    Wq = eye(Nq) * 1.0; 
    Wu = eye(Nu) * 0.1;
    
    cost_smoothness = 0;
    for k = 1:N-1
        dq = Q(:, k+1) - Q(:, k);
        du = U(:, k+1) - U(:, k);
        cost_smoothness = cost_smoothness + dq'*Wq*dq + du'*Wu*du;
    end
    
    % 2. Calculate Final Pose Error Cost (at k = N)
    q_final = Q(:, N);
    u_final = U(:, N);
    
    % Get Forward Kinematics for the final step
    [g_cell, ~, ~, ~, ~] = dyn.FD(q_final, u_final);
    g_current = g_cell{end}; 
    
    g_target = g_current; 
    % Note: Changed p_traj(:,1) to p_traj(:,end) so it targets the END of the path
    g_target(1:3,4) = p_traj(:, end); 
    
    % SE(3) Error calculation
    g_e = ginv(g_target) * g_current; 
    [theta_e, ~] = angle_axis_from_T(g_e);
    
    % User note: overriding theta_e to 1e-5. If you do this, log_map might not
    % accurately reflect the rotation error, but I have left it as requested.
    theta_e = 1e-5; 
    
    error_twist = vee(log_map(g_e, theta_e)); 
    cost_final = 0.5 * norm(error_twist)^2;
    
    % 3. Combine Costs
    % Apply a large weight (e.g., 1000) to the final pose cost so the solver 
    % prioritizes reaching the goal over keeping the joints perfectly still.
    W_final = 10; 
    cost = cost_smoothness + (W_final * cost_final);
end

% ================================================================
%% Constraint Function (Equation 19)
function [c, ceq] = path_constraints(x, dyn, N, Nq, Nu)
    global init_valve_height init_arm_dist
    
    x_mat = reshape(x, Nq + Nu, N);
    Q = x_mat(1:Nq, :);
    U = x_mat(Nq+1:end, :);
    
    ceq = [];
    c = []; 
    
    % Loop through every timestep
    for k = 1:N
        q = Q(:, k);
        u = U(:, k);
        
        [g_cell, ~, F, Bq, K] = dyn.FD(q, u);
        
        % 1. Kinetostatic Equilibrium
        ceq = [ceq; K*q - Bq*u - F];
        
        % 2. Task Geometry
        p1 = g_cell{10}(1:3, 4);
        p2 = g_cell{end}(1:3, 4);
        
        dist_err = (p1 - p2)' * (p1 - p2) - init_arm_dist^2;
        z1_err = p1(3) - init_valve_height;
        z2_err = p2(3) - init_valve_height;
        
        ceq = [ceq; dist_err; z1_err; z2_err];
    end
    % The final pose equality constraint has been removed from here 
    % and is now handled by the objective function.
end














% ------------------------------------------------------------------------
% % --- Setup Parameters ---
% Nq = 10; % Number of Degrees of Freedom
% Nu = 8; % Number of Actuators
% 
% % Initialize your objects
% % dyn = ... (Your robot dynamics object)
% % envs = ... (Your environment parameters)
% 
% % Initial guesses
% q0 = zeros(Nq, 1); 
% u0 = zeros(Nu, 1); 
% x0 = [q0; u0]; 
% 
% % Constraints on joints
% qmin = -100 * ones(Nq, 1);
% qmax =  100 * ones(Nq, 1);
% 
% % Bounds for the full state vector x = [q; u]
% % u typically has no bounds, or very large ones
% lb = [qmin; -inf(Nu, 1)];
% ub = [qmax;  inf(Nu, 1)];
% 
% % --- Run Solver ---
% [q_opt, u_opt] = solve_kinetostatics(x0, dyn, envs, lb, ub);
% 
% % Results
% disp('Optimal Joints:'); disp(q_opt);
% disp('Optimal Inputs:'); disp(u_opt);
% [g_cell, ~, F, Bq, K] = dyn.FD(q_opt, u_opt);
% 
% g_cell{end}
% 
% 
% 
% 
% 
% 
% 
% 
% 
% 
% 
% 
% 
% 
% 
% 
% % ================================================================
% function [c, ceq] = constraint_func(x, dyn, envs)
% global init_valve_height init_arm_dist
%     % 1. Unpack variables
%     Nq = 10;
%     Nu = 8;
%     q = x(1:Nq);
%     u = x(Nq+1 : Nq+Nu);    
% 
%     % 2. Get dynamics matrices (Use the solver's 'q' and 'u', NOT 'q0')
%     [g_cell, ~, F, Bq, K] = dyn.FD(q, u);
% 
%     % --- EQUALITY CONSTRAINTS (ceq = 0) ---
% 
%     % Constraint A: Kinetostatic equilibrium
%     % Physics must balance: K*q = B*u + F
%     ceq_equilibrium = K*q - Bq*u - F;
% 
%     % Constraint B: Task Geometry (Valve Turning)
%     % Extract positions of Arm 1 (index 10) and Arm 2 (last index)
%     p1 = g_cell{10}(1:3, 4);
%     p2 = g_cell{end}(1:3, 4);
% 
%     % Distance between arms must remain constant (using squared distance)
%     dist_err = (p1 - p2)' * (p1 - p2) - init_arm_dist^2;
% 
%     % Both arms must stay at the same global Z height
%     z1_err = p1(3) - init_valve_height;
%     z2_err = p2(3) - init_valve_height;
% 
%     % Combine all equalities
%     ceq = [ceq_equilibrium; 
%            dist_err; 
%            z1_err; 
%            z2_err];
% 
%     % --- INEQUALITY CONSTRAINTS (c <= 0) ---
%     c = []; % Empty if you have no collisions or joint limits here
% end
% 
% %% 
% function [q_opt, u_opt] = solve_kinetostatics(x0, dyn, envs, lb, ub)
%     % Optimization Options
%     options = optimoptions('fmincon', ...
%         'Display', 'iter', ...
%         'Algorithm', 'sqp', ...
%         'MaxFunctionEvaluations', 5000, ...
%         'ConstraintTolerance', 1e-6);
% 
%     % Call fmincon
%     % @(x) objective_func(x, dyn, envs) passes extra parameters to the cost function
%     % @(x) constraint_func(x, dyn, envs) passes extra parameters to the constraints
%     [x_opt, ~] = fmincon(@(x) objective_func(x, dyn, envs), ...
%                          x0, [], [], [], [], lb, ub, ...
%                          @(x) constraint_func(x, dyn, envs), options);
% 
%     % Unpack the optimized variables
%     Nq = 10;
%     q_opt = x_opt(1:Nq);
%     u_opt = x_opt(Nq+1 : end);
% 
% end
% 
% function cost = objective_func(x, dyn, envs)
%     % 1. Unpack q
%     global p_traj
%     Nq =10;
%     q = x(1:Nq);
% 
%     % 2. Get Forward Kinematics (u doesn't affect pose, so we use zeros)
%     [g_cell, ~, ~, ~, ~] = dyn.FD(q, zeros(10, 1));
%     g_current = g_cell{end}; 
%     g_target = g_cell{end}; % Ensure this is defined in your envs
%     g_target(1:3,4)=p_traj(:,1);
%     % Assuming your helper functions: ginv, angle_axis_from_T, log_map, vee
%     g_e = ginv(g_target) * g_current; 
%     [theta_e, ~] = angle_axis_from_T(g_e);
%     theta_e = 1e-5;
%     % The error twist represents the distance in SE(3)
%     error_twist = vee(log_map(g_e, theta_e)); 
% 
%     % Return scalar cost
%     cost = 0.5 * norm(error_twist)^2;
% end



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