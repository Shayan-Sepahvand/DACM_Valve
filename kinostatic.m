classdef kinostatic
    properties
        Nq
        Nu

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
        function obj = kinostatic(q0, u0, params)

            obj.Nq = numel(q0);
            obj.Nu = numel(u0);

            if isfield(params, 'qmin')
                obj.qmin = params.qmin(:);
            else
                obj.qmin = -100 * ones(obj.Nq, 1);
            end

            if isfield(params, 'qmax')
                obj.qmax = params.qmax(:);
            else
                obj.qmax = 100 * ones(obj.Nq, 1);
            end

            if isfield(params, 'umin')
                obj.umin = params.umin(:);
            else
                obj.umin = -inf(obj.Nu, 1);
            end

            if isfield(params, 'umax')
                obj.umax = params.umax(:);
            else
                obj.umax = inf(obj.Nu, 1);
            end

            obj.lb = [obj.qmin; obj.umin];
            obj.ub = [obj.qmax; obj.umax];

            obj.PARAMS.init_valve_height = params.init_valve_height;
            obj.PARAMS.init_arm_dist     = params.init_arm_dist;
            obj.PARAMS.g_des             = params.g_des;

            if isfield(params, 'p1_des')
                obj.PARAMS.p1_des = params.p1_des;
            else
                obj.PARAMS.p1_des = [];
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

            if isfield(params, 'use_distance_constraint')
                obj.PARAMS.use_distance_constraint = params.use_distance_constraint;
            else
                obj.PARAMS.use_distance_constraint = false;
            end

            if isfield(params, 'use_opposite_grasp_cost')
                obj.PARAMS.use_opposite_grasp_cost = params.use_opposite_grasp_cost;
            else
                obj.PARAMS.use_opposite_grasp_cost = true;
            end

            obj.q0 = q0(:);
            obj.u0 = u0(:);
            obj.x0 = [obj.q0; obj.u0];
        end

        % ============================================================
        % Solve terminal kinetostatic optimization
        % ============================================================
        function [q_opt, u_opt, exitflag, output] = solve_kinetostatics(obj, dyn, cnt)

        options = optimoptions('fmincon', ...
            'Display',                'iter', ...
            'Algorithm',              'interior-point', ...
            'MaxFunctionEvaluations', 100000, ...
            'MaxIterations',          600, ...
            'ConstraintTolerance',    1e-3, ...
            'OptimalityTolerance',    1e-3, ...
            'StepTolerance',          1e-8);

            [x_opt, ~, exitflag, output] = fmincon( ...
                @(x) obj.objective_func(x, dyn, cnt), ...
                obj.x0, [], [], [], [], obj.lb, obj.ub, ...
                @(x) obj.constraint_func(x, dyn), ...
                options);

            q_opt = x_opt(1:obj.Nq);
            u_opt = x_opt(obj.Nq+1:end);
        end

        % ============================================================
        % Objective function
        % ============================================================
        function cost = objective_func(obj, x, dyn, cnt)

            %#ok<INUSD>
        
            q = x(1:obj.Nq);
            u = x(obj.Nq+1:end);
        
            [g_cell, ~, ~, ~, ~] = dyn.FD(q, u);
        
            p1 = g_cell{10}(1:3, 4);
            p2 = g_cell{end}(1:3, 4);
        
            % Desired terminal positions
            p2_target = obj.PARAMS.g_des(:, end);
        
            if ~isempty(obj.PARAMS.p1_des)
                p1_target = obj.PARAMS.p1_des(:, end);
            else
                p1_target = p1;
            end
        
            % Tracking errors
            e1 = p1 - p1_target;
            e2 = p2 - p2_target;
        
            % Regularization relative to initial state
            dq = q - obj.q0;
            du = u - obj.u0;
        
            % Softer weights for terminal warm start
            W_pos_2 = 1e3;
            W_pos_1 = 1e3;
            W_q     = 1e-2;
            W_u     = 1e-3;
            W_opp   = 1e2;
            W_pen   = 1e3;
        
            cost_tracking = W_pos_2 * (e2' * e2) + W_pos_1 * (e1' * e1);
            cost_reg      = W_q * (dq' * dq) + W_u * (du' * du);
        
            cost_opp = 0;
            cost_pen = 0;
        
            % Soft opposite-side grasp cost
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
        
                cost_opp = W_opp * (opp_err' * opp_err);
            end
        
            % Soft penetration/contact-radius preservation
            if ~isempty(obj.PARAMS.valve_center) && ...
               ~isempty(obj.PARAMS.R_contact_1) && ...
               ~isempty(obj.PARAMS.R_contact_2)
        
                c_xy = obj.PARAMS.valve_center(1:2);
        
                p1_xy = p1(1:2);
                p2_xy = p2(1:2);
        
                R_contact_1 = obj.PARAMS.R_contact_1;
                R_contact_2 = obj.PARAMS.R_contact_2;
        
                r1_err = norm(p1_xy - c_xy) - R_contact_1;
                r2_err = norm(p2_xy - c_xy) - R_contact_2;
        
                cost_pen = W_pen * r1_err^2 + W_pen * r2_err^2;
            end
        
            cost = cost_tracking + cost_reg + cost_opp + cost_pen;
        end

        % ============================================================
        % Nonlinear constraints
        % ============================================================
        function [c, ceq] = constraint_func(obj, x, dyn)

            c = [];

            q = x(1:obj.Nq);
            u = x(obj.Nq+1:end);

            [g_cell, ~, F, Bq, K] = dyn.FD(q, u);

            scale_equilibrium = 100;
            scale_pos         = 0.1;
            scale_radius      = 0.01;

            ceq_equilibrium = (K*q - Bq*u - F) / scale_equilibrium;

            p1 = g_cell{10}(1:3, 4);
            p2 = g_cell{end}(1:3, 4);

            p1_xy = p1(1:2);
            p2_xy = p2(1:2);

            z1_err = (p1(3) - obj.PARAMS.init_valve_height) / scale_pos;
            z2_err = (p2(3) - obj.PARAMS.init_valve_height) / scale_pos;

            ceq = [ceq_equilibrium;
                   z1_err;
                   z2_err];

            if obj.PARAMS.use_penetration_constraints

                if isempty(obj.PARAMS.valve_center) || ...
                   isempty(obj.PARAMS.R_contact_1) || ...
                   isempty(obj.PARAMS.R_contact_2)

                    error(['Penetration constraints are enabled, but ', ...
                           'valve_center, R_contact_1, or R_contact_2 is missing.']);
                end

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
                       penetration_err_2];
            end

            if obj.PARAMS.use_distance_constraint

                dist_err = ...
                    ((p1 - p2)' * (p1 - p2) ...
                    - obj.PARAMS.init_arm_dist^2) / scale_radius;

                ceq = [ceq;
                       dist_err];
            end
        end
    end
end