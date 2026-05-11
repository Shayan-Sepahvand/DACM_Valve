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
        function obj = PathPlanner(q0, u0, params)

            obj.Nstep = params.Nstep;
            obj.Nq    = numel(q0);
            obj.Nu    = numel(u0);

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

            lb_node = [obj.qmin; obj.umin];
            ub_node = [obj.qmax; obj.umax];

            obj.lb = repmat(lb_node, obj.Nstep, 1);
            obj.ub = repmat(ub_node, obj.Nstep, 1);

            obj.PARAMS.g_des = params.g_des;

            if isfield(params, 'p1_des')
                obj.PARAMS.p1_des = params.p1_des;
            else
                obj.PARAMS.p1_des = [];
            end

            if isfield(params, 'fix_initial_q')
                obj.PARAMS.fix_initial_q = params.fix_initial_q;
            else
                obj.PARAMS.fix_initial_q = true;
            end

            obj.q0 = q0(:);
            obj.u0 = u0(:);
            obj.x0 = [obj.q0; obj.u0];
        end

        % ============================================================
        % Solve trajectory optimization
        % ============================================================
        function [Q_opt, U_opt, exitflag, output] = solve_trajectory(obj, x0, dyn, cnt)

            %#ok<INUSD>

            expected = (obj.Nq + obj.Nu) * obj.Nstep;

            assert(numel(x0) == expected, ...
                'PathPlanner: x0 has %d elements but expected %d.', ...
                numel(x0), expected);

            options = optimoptions('fmincon', ...
                'Display',                'iter', ...
                'Algorithm',              'interior-point', ...
                'MaxFunctionEvaluations', 5000000, ...
                'MaxIterations',          150, ...
                'ConstraintTolerance',    1e-5, ...
                'OptimalityTolerance',    1e-1, ...
                'StepTolerance',          1e-5, ...
                'ScaleProblem',           true);
            
            [x_opt, ~, exitflag, output] = fmincon( ...
                @(x) obj.path_objective(x, dyn), ...
                x0, [], [], [], [], obj.lb, obj.ub, ...
                @(x) obj.path_constraints(x, dyn), ...
                options);

            x_mat = reshape(x_opt, obj.Nq + obj.Nu, obj.Nstep);

            Q_opt = x_mat(1:obj.Nq, :);
            U_opt = x_mat(obj.Nq+1:end, :);
        end

        % ============================================================
        % Objective: circular path tracking
        % ============================================================
        function cost = path_objective(obj, x, dyn)

            x_mat = reshape(x, obj.Nq + obj.Nu, obj.Nstep);

            Q = x_mat(1:obj.Nq, :);
            U = x_mat(obj.Nq+1:end, :);

            % W_path = 1e4;
            % W_final = 1e5;
            % W_q_smooth = 1e-2;
            % W_u_smooth = 1e-3;
            % W_u = 1e-4;

            % W_path = 1e5;
            % W_final = 1e6;
            % W_q_smooth = 1e-5;
            % W_u_smooth = 1e-6;
            % W_u = 1e-6;

            W_path = 1e2;
            W_final = 1e3;
            W_q_smooth = 1e-3;
            W_u_smooth = 1e-3;
            W_u = 1e-3;

            cost_path = 0;
            cost_smooth = 0;
            cost_input = 0;

            for k = 2:obj.Nstep

                qk = Q(:, k);
                uk = U(:, k);

                [g_cell, ~, ~, ~, ~] = dyn.FD(qk, uk);

                p1 = g_cell{10}(1:3, 4);
                p2 = g_cell{end}(1:3, 4);

                p2_des_k = obj.PARAMS.g_des(:, k);
                e2 = p2 - p2_des_k;

                cost_path = cost_path + W_path * (e2' * e2);

                if ~isempty(obj.PARAMS.p1_des)
                    p1_des_k = obj.PARAMS.p1_des(:, k);
                    e1 = p1 - p1_des_k;

                    cost_path = cost_path + W_path * (e1' * e1);
                end

                cost_input = cost_input + W_u * (uk' * uk);
            end

            for k = 1:obj.Nstep-1
                dq = Q(:, k+1) - Q(:, k);
                du = U(:, k+1) - U(:, k);

                cost_smooth = cost_smooth ...
                    + W_q_smooth * (dq' * dq) ...
                    + W_u_smooth * (du' * du);
            end

            % Additional final tracking
            q_final = Q(:, end);
            u_final = U(:, end);

            [g_cell_final, ~, ~, ~, ~] = dyn.FD(q_final, u_final);

            p2_final = g_cell_final{end}(1:3, 4);
            p2_goal  = obj.PARAMS.g_des(:, end);

            e_final = p2_final - p2_goal;

            cost_final = W_final * (e_final' * e_final);

            if ~isempty(obj.PARAMS.p1_des)
                p1_final = g_cell_final{10}(1:3, 4);
                p1_goal  = obj.PARAMS.p1_des(:, end);

                e1_final = p1_final - p1_goal;

                cost_final = cost_final + W_final * (e1_final' * e1_final);
            end

            cost = cost_path + cost_final + cost_smooth + cost_input;
        end

        % ============================================================
        % Constraint: kinetostatic equilibrium only
        % ============================================================
        function [c, ceq] = path_constraints(obj, x, dyn)

            x_mat = reshape(x, obj.Nq + obj.Nu, obj.Nstep);

            Q = x_mat(1:obj.Nq, :);
            U = x_mat(obj.Nq+1:end, :);

            c = [];
            ceq = [];

            if obj.PARAMS.fix_initial_q
                ceq = [ceq; Q(:, 1) - obj.q0];
            end

            scale_equilibrium = 1000;

            % Do not impose equilibrium at k = 1 if q is fixed.
            % The initial q may come from the dynamic simulation and may not
            % be exactly static-feasible.
            if obj.PARAMS.fix_initial_q
                k_start = 2;
            else
                k_start = 1;
            end

            for k = k_start:obj.Nstep

                q = Q(:, k);
                u = U(:, k);

                [~, ~, F, Bq, K] = dyn.FD(q, u);

                ceq_equilibrium = (K*q - Bq*u - F) / scale_equilibrium;

                ceq = [ceq;
                       ceq_equilibrium]; %#ok<AGROW>
            end
        end
    end
end