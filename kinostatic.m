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
                obj.umin = -100 * ones(obj.Nu, 1);
            end

            if isfield(params, 'umax')
                obj.umax = params.umax(:);
            else
                obj.umax = 100 * ones(obj.Nu, 1);
            end

            obj.lb = [obj.qmin; obj.umin];
            obj.ub = [obj.qmax; obj.umax];

            obj.PARAMS.g_des = params.g_des;

            if isfield(params, 'p1_des')
                obj.PARAMS.p1_des = params.p1_des;
            else
                obj.PARAMS.p1_des = [];
            end

            obj.q0 = q0(:);
            obj.u0 = u0(:);
            obj.x0 = [obj.q0; obj.u0];
        end

        % ============================================================
        % Solve terminal kinetostatic optimization
        % ============================================================
        function [q_opt, u_opt, exitflag, output] = solve_kinetostatics(obj, dyn, cnt)

            %#ok<INUSD>

            options = optimoptions('fmincon', ...
                'Display',                'iter', ...
                'Algorithm',              'sqp', ...
                'MaxFunctionEvaluations', 100000, ...
                'MaxIterations',          500, ...
                'ConstraintTolerance',    1e-4, ...
                'OptimalityTolerance',    1e-4, ...
                'StepTolerance',          1e-8, ...
                'ScaleProblem',           true);

            [x_opt, ~, exitflag, output] = fmincon( ...
                @(x) obj.objective_func(x, dyn), ...
                obj.x0, [], [], [], [], obj.lb, obj.ub, ...
                @(x) obj.constraint_func(x, dyn), ...
                options);

            q_opt = x_opt(1:obj.Nq);
            u_opt = x_opt(obj.Nq+1:end);
        end

        % ============================================================
        % Objective: terminal path tracking
        % ============================================================
        function cost = objective_func(obj, x, dyn)

            q = x(1:obj.Nq);
            u = x(obj.Nq+1:end);

            [g_cell, ~, ~, ~, ~] = dyn.FD(q, u);

            p1 = g_cell{10}(1:3, 4);
            p2 = g_cell{end}(1:3, 4);

            p2_goal = obj.PARAMS.g_des(:, end);
            e2 = p2 - p2_goal;

            if ~isempty(obj.PARAMS.p1_des)
                p1_goal = obj.PARAMS.p1_des(:, end);
                e1 = p1 - p1_goal;
            else
                e1 = zeros(3, 1);
            end

            dq = q - obj.q0;
            du = u - obj.u0;

            W_p = 1e4;
            W_q = 1e-2;
            W_u = 1e-3;

            cost = W_p * (e1' * e1 + e2' * e2) ...
                 + W_q * (dq' * dq) ...
                 + W_u * (du' * du);
        end

        % ============================================================
        % Constraint: kinetostatic equilibrium only
        % ============================================================
        function [c, ceq] = constraint_func(obj, x, dyn)

            c = [];

            q = x(1:obj.Nq);
            u = x(obj.Nq+1:end);

            [~, ~, F, Bq, K] = dyn.FD(q, u);

            scale_equilibrium = 1000;

            ceq = (K*q - Bq*u - F) / scale_equilibrium;
        end
    end
end