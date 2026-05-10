classdef PathPlanner
    properties
        Nq
        Nu
        Nstep

        qmin
        qmax
        umin
        umax

        lb
        ub

        PARAMS

        q0
        u0
        x0
    end

    methods

        
        % ============================================================
        % Constructor
        % ============================================================
        function obj = PathPlanner(q0, u0, params)
            % ==========================================================
            % Bounds to avoid badly scaled / singular optimization
            % ==========================================================
            params.qmin = -100 * ones(10, 1);
            params.qmax =  100 * ones(10, 1);
            
            % IMPORTANT: avoid -inf/inf actuator bounds
            params.umin = -100 * ones(10, 1);
            params.umax =  100 * ones(10, 1);

            obj.Nstep = params.Nstep;
            obj.Nq    = numel(q0);
            obj.Nu    = numel(u0);


            lb_node = [obj.qmin; obj.umin];
            ub_node = [obj.qmax; obj.umax];

            obj.lb = repmat(lb_node, obj.Nstep, 1);
            obj.ub = repmat(ub_node, obj.Nstep, 1);

            obj.PARAMS.init_valve_height = params.init_valve_height;
            obj.PARAMS.init_arm_dist     = params.init_arm_dist;
            obj.PARAMS.g_des             = params.g_des;

            if isfield(params, 'p1_des')
                obj.PARAMS.p1_des = params.p1_des;
            else
                obj.PARAMS.p1_des = [];
            end

            if isfield(params, 'use_p1_path_tracking')
                obj.PARAMS.use_p1_path_tracking = params.use_p1_path_tracking;
            else
                obj.PARAMS.use_p1_path_tracking = true;
            end

            if isfield(params, 'valve_center')
                obj.PARAMS.valve_center = params.valve_center(:);
            else
                obj.PARAMS.valve_center = [];
            end

            if isfield(params, 'R_contact_1')
                obj.PARAMS.R_contact_1 = params.R_contact_1;
            else
                obj.PARAMS.R_contact_1 = [];
            end

            if isfield(params, 'R_contact_2')
                obj.PARAMS.R_contact_2 = params.R_contact_2;
            else
                obj.PARAMS.R_contact_2 = [];
            end

            if isfield(params, 'use_penetration_constraints')
                obj.PARAMS.use_penetration_constraints = params.use_penetration_constraints;
            else
                obj.PARAMS.use_penetration_constraints = false;
            end

            if isfield(params, 'use_penetration_cost')
                obj.PARAMS.use_penetration_cost = params.use_penetration_cost;
            else
                obj.PARAMS.use_penetration_cost = true;
            end

            if isfield(params, 'use_opposite_grasp_cost')
                obj.PARAMS.use_opposite_grasp_cost = params.use_opposite_grasp_cost;
            else
                obj.PARAMS.use_opposite_grasp_cost = true;
            end

            if isfield(params, 'use_distance_constraint')
                obj.PARAMS.use_distance_constraint = params.use_distance_constraint;
            else
                obj.PARAMS.use_distance_constraint = false;
            end

            obj.q0 = q0(:);
            obj.u0 = u0(:);
            obj.x0 = [obj.q0; obj.u0];
        end

        % ============================================================
        % Solve trajectory optimization
        % ============================================================
        function [Q_opt, U_opt, exitflag, output] = solve_trajectory(obj, x0, dyn, cnt)

            expected = (obj.Nq + obj.Nu) * obj.Nstep;

            assert(numel(x0) == expected, ...
                'PathPlanner: x0 has %d elements but expected %d.', ...
                numel(x0), expected);

            options = optimoptions('fmincon', ...
                'Display',                'iter', ...
                'Algorithm',              'sqp', ...
                'MaxFunctionEvaluations', 200000, ...
                'MaxIterations',          1000, ...
                'ConstraintTolerance',    1e-4, ...
                'OptimalityTolerance',    1e-4, ...
                'StepTolerance',          1e-8, ...
                'ScaleProblem',           true);

            [x_opt, ~, exitflag, output] = fmincon( ...
                @(x) obj.path_objective(x, dyn, cnt), ...
                x0, [], [], [], [], obj.lb, obj.ub, ...
                @(x) obj.path_constraints(x, dyn), ...
                options);

            x_mat = reshape(x_opt, obj.Nq + obj.Nu, obj.Nstep);

            Q_opt = x_mat(1:obj.Nq, :);
            U_opt = x_mat(obj.Nq+1:end, :);
        end

        % ============================================================
        % Objective function
        % ============================================================
        function cost = path_objective(obj, x, dyn, cnt)

            %#ok<INUSD>

            x_mat = reshape(x, obj.Nq + obj.Nu, obj.Nstep);

            Q = x_mat(1:obj.Nq, :);
            U = x_mat(obj.Nq+1:end, :);

            Wq_smooth = 1e-2;
            Wu_smooth = 1e-3;
            
            W_path_2 = 1e4;
            W_path_1 = 1e4;
            W_final  = 1e5;
            W_u      = 1e-4;
            W_opp    = 1e3;
            W_pen    = 1e4;

            cost_smoothness = 0;
            cost_path       = 0;
            cost_input      = 0;
            cost_opp        = 0;
            cost_pen        = 0;

            for k = 1:obj.Nstep-1
                dq = Q(:, k+1) - Q(:, k);
                du = U(:, k+1) - U(:, k);

                cost_smoothness = cost_smoothness ...
                    + Wq_smooth * (dq' * dq) ...
                    + Wu_smooth * (du' * du);
            end

            for k = 1:obj.Nstep

                qk = Q(:, k);
                uk = U(:, k);

                [g_cell, ~, ~, ~, ~] = dyn.FD(qk, uk);

                p1 = g_cell{10}(1:3, 4);
                p2 = g_cell{end}(1:3, 4);

                p2_des_k = obj.PARAMS.g_des(:, k);
                e2 = p2 - p2_des_k;

                cost_path = cost_path + W_path_2 * (e2' * e2);

                if obj.PARAMS.use_p1_path_tracking && ~isempty(obj.PARAMS.p1_des)

                    p1_des_k = obj.PARAMS.p1_des(:, k);
                    e1 = p1 - p1_des_k;

                    cost_path = cost_path + W_path_1 * (e1' * e1);
                end

                cost_input = cost_input + W_u * (uk' * uk);

                if obj.PARAMS.use_opposite_grasp_cost && ...
                   ~isempty(obj.PARAMS.valve_center) && ...
                   ~isempty(obj.PARAMS.R_contact_1) && ...
                   ~isempty(obj.PARAMS.R_contact_2)

                    c_xy = obj.PARAMS.valve_center(1:2);

                    p1_xy = p1(1:2);
                    p2_xy = p2(1:2);

                    R_contact_1 = obj.PARAMS.R_contact_1;
                    R_contact_2 = obj.PARAMS.R_contact_2;

                    n1 = (p1_xy - c_xy) / R_contact_1;
                    n2 = (p2_xy - c_xy) / R_contact_2;

                    opp_err = n1 + n2;

                    cost_opp = cost_opp + W_opp * (opp_err' * opp_err);
                end

                if obj.PARAMS.use_penetration_cost && ...
                   ~isempty(obj.PARAMS.valve_center) && ...
                   ~isempty(obj.PARAMS.R_contact_1) && ...
                   ~isempty(obj.PARAMS.R_contact_2)

                    c_xy = obj.PARAMS.valve_center(1:2);

                    p1_xy = p1(1:2);
                    p2_xy = p2(1:2);

                    R_contact_1 = obj.PARAMS.R_contact_1;
                    R_contact_2 = obj.PARAMS.R_contact_2;

                    r1_err = norm(p1_xy - c_xy) - R_contact_1;
                    r2_err = norm(p2_xy - c_xy) - R_contact_2;

                    cost_pen = cost_pen ...
                        + W_pen * r1_err^2 ...
                        + W_pen * r2_err^2;
                end
            end

            q_final = Q(:, obj.Nstep);
            u_final = U(:, obj.Nstep);

            [g_cell, ~, ~, ~, ~] = dyn.FD(q_final, u_final);

            p2_final = g_cell{end}(1:3, 4);
            p2_goal  = obj.PARAMS.g_des(:, end);

            e_final = p2_final - p2_goal;

            cost_final = W_final * (e_final' * e_final);

            cost = cost_smoothness ...
                 + cost_path ...
                 + cost_final ...
                 + cost_input ...
                 + cost_opp ...
                 + cost_pen;
        end

        % ============================================================
        % Nonlinear constraints
        % ============================================================
         function [c, ceq] = path_constraints(obj, x, dyn)
        
            x_mat = reshape(x, obj.Nq + obj.Nu, obj.Nstep);
        
            Q = x_mat(1:obj.Nq, :);
            U = x_mat(obj.Nq+1:end, :);
        
            ceq = [];
            c   = [];
        
            % ---------------------------------------------------------
            % Fix initial generalized configuration
            % ---------------------------------------------------------
            q_init_err = Q(:, 1) - obj.q0;
            ceq = [ceq; q_init_err];
        
            % ---------------------------------------------------------
            % Constraint scaling
            % ---------------------------------------------------------
            scale_equilibrium = 1000;
            scale_pos         = 0.1;
            scale_radius      = 0.01;
        
            for k = 1:obj.Nstep
        
                q = Q(:, k);
                u = U(:, k);
        
                [g_cell, ~, F, Bq, K] = dyn.FD(q, u);
        
                p1 = g_cell{10}(1:3, 4);
                p2 = g_cell{end}(1:3, 4);
        
                p1_xy = p1(1:2);
                p2_xy = p2(1:2);
        
                % ----------------------------------------------------
                % Do NOT impose equilibrium at node 1
                % ----------------------------------------------------
                if k > 1
                    ceq_equilibrium = (K*q - Bq*u - F) / scale_equilibrium;
        
                    ceq = [ceq;
                           ceq_equilibrium]; %#ok<AGROW>
                end
        
                % ----------------------------------------------------
                % Constant valve height
                % ----------------------------------------------------
                z1_err = (p1(3) - obj.PARAMS.init_valve_height) / scale_pos;
                z2_err = (p2(3) - obj.PARAMS.init_valve_height) / scale_pos;
        
                ceq = [ceq;
                       z1_err;
                       z2_err]; %#ok<AGROW>
        
                % ----------------------------------------------------
                % Optional hard penetration/contact-radius constraint
                % Usually keep this false and use soft penetration cost.
                % ----------------------------------------------------
                if obj.PARAMS.use_penetration_constraints
        
                    c_xy = obj.PARAMS.valve_center(1:2);
        
                    R_contact_1 = obj.PARAMS.R_contact_1;
                    R_contact_2 = obj.PARAMS.R_contact_2;
        
                    penetration_err_1 = ...
                        ((p1_xy - c_xy)' * (p1_xy - c_xy) - R_contact_1^2) ...
                        / scale_radius;
        
                    penetration_err_2 = ...
                        ((p2_xy - c_xy)' * (p2_xy - c_xy) - R_contact_2^2) ...
                        / scale_radius;
        
                    ceq = [ceq;
                           penetration_err_1;
                           penetration_err_2]; %#ok<AGROW>
                end
        
                % ----------------------------------------------------
                % Optional distance constraint
                % Usually keep this false.
                % ----------------------------------------------------
                if obj.PARAMS.use_distance_constraint
        
                    dist_err = ...
                        ((p1 - p2)' * (p1 - p2) ...
                        - obj.PARAMS.init_arm_dist^2) / scale_radius;
        
                    ceq = [ceq;
                           dist_err]; %#ok<AGROW>
                end
            end
        end
    end
end