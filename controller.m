classdef controller
    %CONTROLLER Summary of this class goes here
    %   Detailed explanation goes here
    
    properties
        % Note: You will likely need to add your system matrices here later!
        kd;
        kp;
    end

    %% METHODS---------------------------------------------------------------------------
    methods


        function obj = controller(varargin)
            if isempty(varargin)
                obj.kd = 40;
                obj.kp = 400;
            else
                obj.kd = varargin(1);
                obj.kp = varargin(2);    
            end
        end

        function u = single_arm_controller(obj, ... % <-- Added obj here
                J1, J1_dot, eta1, g1, g1_des, ... % Arm 1 Inputs
                J2, J2_dot, eta2, g2, g2_des, ...
                Bq, M, C, D, K, F, ...
                q, qd)     % Arm 2 Inputs
                            
               
                % --- WARNING: M, C, D, K, qd, q, F, Bq are not defined in this scope! ---
                Minv = M \ eye(size(M)); 
                
                dyn_forces = (C + D)*qd + K*q - F;
                
                Minv_dyn = Minv * dyn_forces;
                
                % 1. Inverse Task Inertia for Arm 1 (Lambda^-1)
                Lambda1_inv = J1 * Minv * J1';
                
                % 2. Dynamics Cancellation
                factor2_1 = J1 * Minv_dyn - J1_dot * qd;
                
                % 3. Error Calculation (Using native \ for SE(3) inverse)
                e_tip1 = g1 \ g1_des; 
                
                % <-- Added obj. here
                [theta1, ~] = obj.angle_axis_from_T(e_tip1); 
                theta1 = 1e-5; % Your suppression hack
                
                % <-- Added obj. here for both vee and log_map
                factor3_1 = -obj.kd * eta1 + obj.kp * obj.vee(obj.log_map(e_tip1, theta1)); 
                
                F1 = Lambda1_inv \ (factor2_1 + factor3_1); 
                tau1 = J1' * F1; 
                                
                tau_total = tau1;
                u = pinv(Bq) * tau_total; 
            end       

        function u = dual_arm_nullspace_controller(obj, ... % <-- Added obj here
            J1, J1_dot, eta1, g1, g1_des, ... % Arm 1 Inputs
            J2, J2_dot, eta2, g2, g2_des, ...
            Bq, M, C, D, K, F, ...
            q, qd, t)     % Arm 2 Inputs
                        
           
            % --- WARNING: M, C, D, K, qd, q, F, Bq are not defined in this scope! ---
            Minv = M \ eye(size(M)); 
            
            dyn_forces = (C + D)*qd + K*q - F;
            
            Minv_dyn = Minv * dyn_forces;
            
            % 1. Inverse Task Inertia for Arm 1 (Lambda^-1)
            Lambda1_inv = J1 * Minv * J1';
            
            % 2. Dynamics Cancellation
            factor2_1 = J1 * Minv_dyn - J1_dot * qd;
            
            % 3. Error Calculation (Using native \ for SE(3) inverse)
            e_tip1 = g1 \ g1_des; 
            
            % <-- Added obj. here
            [theta1, ~] = obj.angle_axis_from_T(e_tip1); 
            theta1 = 1e-5; % Your suppression hack
            
            % <-- Added obj. here for both vee and log_map
            factor3_1 = -obj.kd * eta1 + obj.kp * obj.vee(obj.log_map(e_tip1, theta1)); 
            
            F1 = Lambda1_inv \ (factor2_1 + factor3_1); 
            tau1 = J1' * F1; 
            
            J1_bar = (Minv * J1') / Lambda1_inv; 
            

            N_trans = eye(size(M)) - (J1' * J1_bar');
            
            J2p = J2(4:6, :);
            J2dp = J2_dot(4:6, :);
            v2 = eta2(4:6);
            p2 = g2(1:3, 4);      
            p2_des = g2_des(1:3, 4);
            
            % Inverse Task Inertia for Arm 2
            Lambda2_inv = J2p * Minv * J2p';
            
            % Dynamics Cancellation (Reusing Minv_dyn)
            factor2_2 = J2p * Minv_dyn - J2dp * qd;
            
            factor3_2 = -obj.kd * v2 + obj.kp * (p2_des - p2);  
            F2 = Lambda2_inv \ (factor2_2 + factor3_2);
            tau2_raw = J2p' * F2;
            tau2_proj = N_trans * tau2_raw;
            % tau2_proj(1:10)=0;
            % tau2_proj(9:10)=[0.1*sin(t); 0.1*cos(t)];
            tau_total = tau1 + tau2_proj;
            u = pinv(Bq) * tau_total; 
           
        end       

        function u = dual_arm_soft_nullspace_controller(obj, ... 
            J1, J1_dot, eta1, g1, g1_des, ... 
            J2, J2_dot, eta2, g2, g2_des, ...
            Bq, M, C, D, K, F, ...
            q, qd)     
                 

            % --- WARNING: M, C, D, K, qd, q, F, Bq are not defined in this scope! ---
            Minv = M \ eye(size(M)); 
            dyn_forces = (C + D)*qd + K*q - F;
            Minv_dyn = Minv * dyn_forces;
            % 1. Inverse Task Inertia for Arm 1 (Lambda^-1)
            Lambda1_inv = J1 * Minv * J1';
            % 2. Dynamics Cancellation
            factor2_1 = J1 * Minv_dyn - J1_dot * qd;
            % 3. Error Calculation (Using native \ for SE(3) inverse)
            e_tip1 = g1 \ g1_des; 
            % <-- Added obj. here
            [theta1, ~] = obj.angle_axis_from_T(e_tip1); 
            theta1 = 1e-5; % Your suppression hack
            % <-- Added obj. here for both vee and log_map
            factor3_1 = -obj.kd * eta1 + obj.kp * obj.vee(obj.log_map(e_tip1, theta1)); 
            F1 = Lambda1_inv \ (factor2_1 + factor3_1); 
            tau1 = J1' * F1; 
            J1_bar = (Minv * J1') / Lambda1_inv;

            % 2. Define transition boundaries (Tune these to your scale!)
            e_min = 1e-5; % 2cm: Below this, Arm 1 is fully relaxed (alpha = 0)
            e_max = 1e-4; % 15cm: Above this, Arm 1 is strict dictator (alpha = 1)
            e_pos_1 = norm(g1_des(1:3, 4) - g1(1:3, 4));
            % % 3. Calculate smooth activation scalar (Cosine interpolation)
            if e_pos_1 <= e_min
                alpha = 0.0;
            elseif e_pos_1 >= e_max
                alpha = 1.0;
            else
                % Smooth curve between 0 and 1
                alpha = 0.5 * (1 - cos(pi * (e_pos_1 - e_min) / (e_max - e_min)));
            end
            N_trans = eye(size(M)) - alpha * (J1' * J1_bar');
            J2p = J2(4:6, :);
            J2dp = J2_dot(4:6, :);
            v2 = eta2(4:6);
            p2 = g2(1:3, 4);      
            p2_des = g2_des(1:3, 4);
            % Inverse Task Inertia for Arm 2
            Lambda2_inv = J2p * Minv * J2p';
            % Dynamics Cancellation (Reusing Minv_dyn)
            factor2_2 = J2p * Minv_dyn - J2dp * qd;
            factor3_2 = -obj.kd * v2 + obj.kp * (p2_des - p2);  
            F2 = Lambda2_inv \ (factor2_2 + factor3_2);
            tau2_raw = J2p' * F2;
            tau2_proj = N_trans * tau2_raw;
            tau_total = tau1 + tau2_proj;
            u = pinv(Bq) * tau_total; 
           
        end

        function u = dual_arm_transpose_controller(obj, ... 
            J1, J1_dot, eta1, g1, g1_des, ... 
            J2, J2_dot, eta2, g2, g2_des, ...
            Bq, M, C, D, K, F, ...
            q, qd)     
                        
            % 1. Extract Positions and Linear Velocities (Assuming rows 1:3)
            J1p = J1(1:3, :); 
            J2p = J2(1:3, :);
            
            p1 = g1(1:3, 4); p1_des = g1_des(1:3, 4);
            p2 = g2(1:3, 4); p2_des = g2_des(1:3, 4);
            
            v1 = eta1(1:3);
            v2 = eta2(1:3);
            
            % 2. Calculate Global Errors
            e1 = p1_des - p1;
            e2 = p2_des - p2;
            
            % 3. Calculate Virtual Forces (PD Control in Task Space)
            % NOTE: You will likely need to tune Kp and Kd higher for this method
            F1 = obj.kp * e1 - obj.kd * v1;
            F2 = obj.kp * e2 - obj.kd * v2;
            
            % 4. The Magic: Map forces to joint torques using ONLY the Transpose
            % No Lambda_inv, no pseudo-inverses, no division.
            tau_task = J1p' * F1 + J2p' * F2;
            
            % 5. Add Gravity/Coriolis/Spring Compensation
            % We compensate for the known dynamics so the virtual springs only fight inertia
            dyn_forces = (C + D)*qd + K*q - F;
            
            tau_total = tau_task + dyn_forces;
            
            % 6. Map to actuators
            u = pinv(Bq) * tau_total; 
        end

        function u = dual_arm_lsqlin_controller(obj, ... 
            J1, J1_dot, eta1, g1, g1_des, ... % Arm 1 Inputs (SE3)
            J2, J2_dot, eta2, g2, g2_des, ... % Arm 2 Inputs (R3 position only)
            Bq, M, C_mat, D, K, F, ...
            q, qd, t)
            
                num_joints = size(M, 1);
                                    
                % 1. Calculate Dynamic Forces
                dyn_forces = (C_mat + D)*qd + K*q - F;
                
                % 2. Setup Task 1 (Arm 1 SE(3)) Reference Acceleration
                e_tip1 = g1 \ g1_des;
                [theta1, ~] = obj.angle_axis_from_T(e_tip1);
                    % theta1 = 1e-6; 
                % FIXED BUG: Uncommented the conditional check
                % if abs(theta1) < 1e-6
                    theta1 = 1e-6; 
                % end
                
                e_pos_ori_1 = obj.vee(obj.log_map(e_tip1, theta1)); 
                a1_ref = obj.kp * e_pos_ori_1 - obj.kd * eta1 - J1_dot * qd;
                
                % 3. Setup Task 2 (Arm 2 R3 Position) Reference Acceleration
                J2p = J2(4:6, :);
                J2dp = J2_dot(4:6, :);
                v2 = eta2(4:6);
                p2 = g2(1:3, 4);      
                p2_des = g2_des(1:3, 4);
                
                a2_ref = obj.kp * (p2_des - p2) - obj.kd * v2 - J2dp * qd;
                
                % 4. Formulate the Least Squares Problem
                % lsqlin minimizes ||C*x - d||^2
                % We stack the tasks vertically and multiply by the square root of their weights
                
                w1 = 1.0;   
                w2 = 1.0;  % INCREASED: Give Arm 2 much higher priority to fix lagging
                w_reg = 0.01; 
                
                % Stack Jacobians (C matrix)
                C_lsq = [ sqrt(w1) * J1; 
                          sqrt(w2) * J2p; 
                          sqrt(w_reg) * eye(num_joints) ];
                          
                % Stack Reference Accelerations (d vector)
                d_lsq = [ sqrt(w1) * a1_ref; 
                          sqrt(w2) * a2_ref; 
                          zeros(num_joints, 1) ];
                
                % 5. Solve using lsqlin (Numerically more stable than quadprog)
                options = optimoptions('lsqlin', 'Display', 'off');
                
                % lsqlin signature: x = lsqlin(C, d, A, b, Aeq, beq, lb, ub, x0, options)
                % You can easily add joint acceleration bounds here later if needed.
                [q_ddot_opt, ~, ~, exitflag] = lsqlin(C_lsq, d_lsq, [], [], [], [], [], [], [], options);
                
                % Fallback if solver fails
                if exitflag <= 0 || isempty(q_ddot_opt)
                    % If lsqlin fails, fall back to the direct mathematical pseudo-inverse
                    q_ddot_opt = pinv(C_lsq) * d_lsq; 
                end
                
                % 6. Inverse Dynamics: Convert optimal accelerations to torques
                tau_total = M * q_ddot_opt + dyn_forces;
                
                % 7. Map torques to actuators
                u = pinv(Bq) * tau_total; 
            end

        function u = dual_arm_mpc_controller(obj, ...
                J1, g1, g1_des, ... % We calculate future J and g inside the prediction
                J2, g2, g2_des, ...
                Bq, M, C, D, K, F, ...
                q_current, qd_current, t)
    
            % --- MPC Parameters ---
            N = 10;          % Prediction Horizon (e.g., 10 steps into the future)
            dt = 0.01;       % Time step for the prediction (10ms)
            num_joints = size(M, 1);
            
            % Weights
            W_task1 = 100;   % Weight for Arm 1 SE(3) error
            W_task2 = 100;   % Weight for Arm 2 Position error
            W_accel = 0.1;   % Penalty for high accelerations (R matrix equivalent)
        
            % 1. Initial Guess for the Optimizer
            % We need to guess the accelerations for the next N steps. 
            % A flat zero matrix [num_joints x N] is a safe start, but in a real loop, 
            % you'd pass the solution from the previous time step (warm starting).
            U_guess = zeros(num_joints * N, 1); 
        
            % 2. Setup Bounds (Inequality Constraints)
            % This is where MPC shines over standard controllers.
            % Max joint acceleration rad/s^2 ======= requires adjustment
            qddot_max = 50 * ones(num_joints * N, 1); 
            qddot_min = -50 * ones(num_joints * N, 1); 
            
            % 3. Optimization Setup
            options = optimoptions('fmincon', ...
                'Algorithm', 'sqp', ...       % SQP is generally faster for trajectory optimization
                'Display', 'off', ...
                'MaxIterations', 50);
        
            % 4. Solve the Non-Linear Program (NLP) using fmincon
            % We pass the current state (q, qd) into the cost function wrapper
            cost_func = @(U) mpc_cost_function(obj, U, qqd, g1_des, g2_des, N, dt, W_task1, W_task2, W_accel);
        
            % fmincon signature: x = fmincon(fun, x0, A, b, Aeq, beq, lb, ub, nonlcon, options)
            [U_opt, ~] = fmincon(cost_func, U_guess, [], [], [], [], qddot_min, qddot_max, [], options);
        
            % 5. Extract the FIRST action from the optimal sequence
            % MPC receding horizon principle: Plan N steps, apply only step 1.
            q_ddot_optimal = U_opt(1:num_joints);
        
            % 6. Inverse Dynamics (Map acceleration back to hardware torques)
            dyn_forces = (C + D)*qd_current + K*q_current - F;
            tau_total = M * q_ddot_optimal + dyn_forces;
            
            % 7. Command to actuators
            u = pinv(Bq) * tau_total;
    end
    
    % =========================================================================
    % Helper Function: The MPC Prediction Model & Cost Evaluator
    % =========================================================================
    function total_cost = mpc_cost_function(obj, U, qqd, g1_des, g2_des, N, dt, w1, w2, w_acc)
        
        % num_joints = length(q_curr);
        total_cost = 0;
        
        % Initialize simulation state
        ndof = 10; % I changed it myself
        q = qqd(1 : ndof);
        qd = qqd(ndof + 1 : 2*ndof);
        
        % Unpack the decision variables (U is a flat vector, reshape to [num_joints x N])
        U_matrix = reshape(U, [ndof, N]);
        
        % Simulate forward in time (The "Prediction Horizon")
        for k = 1:N
            qdd = U_matrix(:, k);
            

            % ============================================ i dont know what
            % the hell to do with this
            % Step 1: Simple Euler Integration to predict future states
            qd = qd + qdd * dt;
            q = q + qd * dt;
            
            % Step 2: Compute Forward Kinematics for the predicted state
            % Note: You need a fast Forward Kinematics function in your 'obj'
            [g_cell, J_cell, Jd_cell, eta_cell, M, C, F, Bq, D, K]  = dualACM_FD_obj.FD(qqd)
            g1 = g_cell{end1}; 
            g2 = g_cell{end};
            % ============================================ 
            % Step 3: Calculate Task Errors at predicted step 'k'
            % Arm 1 (SE3)
            e_tip1 = g1 \ g1_des;
            [theta1, ~] = obj.angle_axis_from_T(e_tip1);
            % if abs(theta1) < 1e-6; theta1 = 1e-6; end
            error_arm1 = norm(obj.vee(obj.log_map(e_tip1, theta1)))^2;
            
            % Arm 2 (Position Only)
            p2_sim = g2(1:3, 4);
            p2_des = g2_des(1:3, 4);
            error_arm2 = norm(p2_des - p2_sim)^2;
            
            % Step 4: Accumulate the cost
            % Cost = Task tracking penalty + Control effort (acceleration) penalty
            stage_cost = (w1 * error_arm1) + (w2 * error_arm2) + (w_acc * norm(q_ddot_k)^2);
            
            % Optional: Add Terminal Cost (P matrix) on the last step (k == N)
            if k == N
                stage_cost = stage_cost * 10; % heavily penalize missing the target at the very end
            end
            
            total_cost = total_cost + stage_cost;
        end
    end

        % ---------------------------------------------------------------------------
        function u = dual_arm_hqp_controller(obj, ... 
                    J1, J1_dot, eta1, g1, g1_des, ... % Priority 1: Arm 1 (SE3)
                    J2, J2_dot, eta2, g2, g2_des, ... % Priority 2: Arm 2 (R3)
                    Bq, M, C, D, K, F, ...
                    q, qd, t)
                    
            num_joints = size(M, 1);
            options = optimoptions('quadprog', 'Display', 'off');
            
            % --- 1. Calculate Dynamic Forces ---
            dyn_forces = (C + D)*qd + K*q - F;
            
            % --- 2. Setup Task 1 Reference (Highest Priority) ---
            e_tip1 = g1 \ g1_des;
            [theta1, ~] = obj.angle_axis_from_T(e_tip1);
            % if abs(theta1) < 1e-6; theta1 = 1e-6; end
            theta1 = 0;

            e_pos_ori_1 = obj.vee(obj.log_map(e_tip1, theta1)); 
            
            % Desired operational space acceleration for Arm 1
            a1_ref = obj.kp * e_pos_ori_1 - obj.kd * eta1 - J1_dot * qd;
            
            % --- 3. Setup Task 2 Reference (Secondary Priority) ---
            J2p = J2(4:6, :);
            J2dp = J2_dot(4:6, :);
            v2 = eta2(4:6);
            p2 = g2(1:3, 4);      
            p2_des = g2_des(1:3, 4);
            
            % Desired operational space acceleration for Arm 2
            a2_ref = obj.kp * (p2_des - p2) - obj.kd * v2 - J2dp * qd;
            
            % ==========================================================
            % HQP LEVEL 1: Solve for Arm 1 (Ignore Arm 2 completely)
            % ==========================================================
            w_reg = 0.01; % Light regularization to prevent singular Hessians
            
            H1 = (J1' * J1) + w_reg * eye(num_joints);
            f1 = -(J1' * a1_ref);
            
            % Solve QP 1
            % You can add joint limits here as inequality constraints (A, b)
            q_ddot_1 = quadprog(H1, f1, [], [], [], [], [], [], [], options);
            
            if isempty(q_ddot_1)
                q_ddot_1 = zeros(num_joints, 1); % Fallback
            end
            
            % ==========================================================
            % THE CASCADING STEP: Lock in Arm 1's performance
            % ==========================================================
            % What task-space acceleration did Arm 1 ACTUALLY achieve?
            a1_achieved = J1 * q_ddot_1; 
            
            % We will use this as an Equality Constraint in Level 2: Aeq * x = beq
            Aeq = J1;
            beq = a1_achieved;
            
            % ==========================================================
            % HQP LEVEL 2: Solve for Arm 2 (Subject to Arm 1's limits)
            % ==========================================================
            H2 = (J2p' * J2p) + w_reg * eye(num_joints);
            f2 = -(J2p' * a2_ref);
            
            % Solve QP 2 WITH EQUALITY CONSTRAINTS from Level 1
            q_ddot_final = quadprog(H2, f2, [], [], Aeq, beq, [], [], q_ddot_1, options);
            
            if isempty(q_ddot_final)
                % If strict constraints make Level 2 mathematically impossible, 
                % fall back to just executing Level 1's optimal safe movement.
                q_ddot_final = q_ddot_1; 
            end
            
            % --- 4. Inverse Dynamics ---
            tau_total = M * q_ddot_final + dyn_forces;
            
            % --- 5. Map torques to actuators ---
            u = pinv(Bq) * tau_total; 
        end


        % ---------------------------------------------------------------------------

        function u = robust_joint_space_controller(obj, ...
            M_exact, C_exact, D_exact, K_exact, F_exact, Bq, ...
            q, qd, q_des, qd_des, qdd_des)
            
    % ==========================================================
    % 0. INJECT MODEL UNCERTAINTY (Simulation Testing)
    % The controller assumes its internal CAD model is 10% heavier/stiffer
    % than the exact physics of the real world.
    % ==========================================================
    error_factor = 1.10; 
    
    M_hat = M_exact * error_factor;
    C_hat = C_exact * error_factor;
    D_hat = D_exact * error_factor;
    K_hat = K_exact * error_factor;
    F_hat = F_exact * error_factor;
            
    % 1. Calculate Joint Tracking Errors
    e = q_des - q;
    e_dot = qd_des - qd;

    num_joints = size(M_exact, 1);
    Lambda = 40 * eye(num_joints); 
    Phi = 1.0; 

    % 2. Calculate the Sliding Surface (s)
    s = e_dot + Lambda * e;

    % 3. Reference Acceleration for Equivalent Control
    qdd_ref = qdd_des + Lambda * e_dot;

    % 4. Equivalent Control (Using the WRONG 10% estimated dynamics)
    dyn_forces_hat = (C_hat + D_hat)*qd + K_hat*q - F_hat;
    tau_eq = M_hat * qdd_ref + dyn_forces_hat;

    % 5. Adaptive/Dynamic Robust Gain Calculation
    % We tell the mathematics that we expect up to a 10% (0.10) error bounds
    delta_error = 0.10; 
    
    % Calculate the maximum possible physical torque discrepancy caused by our 10% bad model
    torque_error_bound = delta_error * norm(M_hat * qdd_ref) + ...
                         delta_error * norm((C_hat + D_hat) * qd) + ...
                         delta_error * norm(K_hat * q);
                         
    % Base gain for external disturbances (wind, sensor noise)
    K_base = 15.0; 
    
    % The active sliding mode gain expands dynamically to crush the 10% uncertainty
    K_active = K_base + torque_error_bound;
    K_smc = K_active * eye(num_joints);

    % 6. Robust Control Term (Fights the tracking drift)
    tau_rob = K_smc * tanh(s / Phi);

    % 7. Total Joint Torques & Actuator Mapping
    tau_total = tau_eq + tau_rob;
    u = pinv(Bq) * tau_total; 
    
end

function u = fast_integral_smc_controller(obj, ...
            M_exact, C_exact, D_exact, K_exact, F_exact, Bq, ...
            q, qd, q_des, qd_des, qdd_des, e_int)
            
    % 1. Calculate Errors
    e = q_des - q;
    e_dot = qd_des - qd;

    % 2. Upgraded Tuning Matrices (PID Sliding Surface)
    num_joints = size(M_exact, 1);
    Lambda_1 = 30 * eye(num_joints); % Proportional speed
    Lambda_2 = 10 * eye(num_joints); % Integral speed (eats the 10% uncertainty)
    Phi = 5.0; % Keep boundary layer thick to protect the ODE solver

    % 3. The New Integral Sliding Surface (s)
    s = e_dot + Lambda_1 * e + Lambda_2 * e_int;

    % 4. New Reference Acceleration
    % Derived by setting the derivative of the sliding surface to zero
    qdd_ref = qdd_des + Lambda_1 * e_dot + Lambda_2 * e;

    % 5. Apply the 10% Uncertainty (Simulation Testing)
    error_factor = 1.10; 
    
    % Group terms for speed
    dyn_forces_exact = (C_exact + D_exact)*qd + K_exact*q - F_exact;
    
    % Equivalent Control (Using the 10% wrong model)
    tau_eq = error_factor * (M_exact * qdd_ref + dyn_forces_exact);

    % 6. Dynamic Robust Gain Calculation
    delta_error = 0.10; 
    torque_error_bound = delta_error * (norm(M_exact * qdd_ref, 1) + ...
                                        norm((C_exact + D_exact) * qd, 1) + ...
                                        norm(K_exact * q, 1));
                         
    K_base = 15.0; 
    K_active = K_base + torque_error_bound;

    % 7. Robust Control Term
    tau_rob = K_active * tanh(s / Phi); 

    % 8. Total Torques & Fast Actuator Mapping
    tau_total = tau_eq + tau_rob;
    
    % Use backslash for speed (assuming Bq is square)
    u = Bq \ tau_total; 
    
end




        % ---------------------------------------------------------------------------
        function log_g = log_map(obj, g, theta) % <-- Added obj
            % Identity matrix of the same size as g
            I4 = eye(size(g));  
        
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

        % ---------------------------------------------------------------------------
        function g = ginv(obj, g) % <-- Added obj
            g = [ g(1,1), g(2,1), g(3,1), - g(1,1)*g(1,4) - g(2,1)*g(2,4) - g(3,1)*g(3,4);...
                  g(1,2), g(2,2), g(3,2), - g(1,2)*g(1,4) - g(2,2)*g(2,4) - g(3,2)*g(3,4);...
                  g(1,3), g(2,3), g(3,3), - g(1,3)*g(1,4) - g(2,3)*g(2,4) - g(3,3)*g(3,4);...
                  0, 0, 0, 1];
        end
        % ---------------------------------------------------------------------------
        function [theta, w] = angle_axis_from_T(obj, T) % <-- Added obj
            R = T(1:3, 1:3); % Extract rotation matrix
            theta = acos(max(min((trace(R) - 1) / 2, 1), -1)); % Compute rotation angle
        
            if abs(theta) < 1e-6
                w = [0; 0; 0]; % No rotation
            else
                w = (1 / (2 * sin(theta))) * [R(3,2) - R(2,3); R(1,3) - R(3,1); R(2,1) - R(1,2)];
            end
        end

        % ---------------------------------------------------------------------------
        function yhat = vee(obj, y) % <-- Added obj
            yhat = [0.5*(y(3,2) - y(2,3)); 0.5*(y(1,3) - y(3,1)); 0.5*(y(2,1) - y(1,2)); y(1:3, 4)];
        end
    end
end