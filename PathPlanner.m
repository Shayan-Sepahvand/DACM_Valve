classdef PathPlanner
    properties
        Nq = 10;
        Nu = 8;
        Nstep;
        qmin;
        qmax;
        lb;
        ub;
        PARAMS;
        q0;
        u0;
        x0;
        g_des;
    end
    % ────────────────────────────────────────────────────────────────────────
    methods
        function obj = PathPlanner(q0, u0, params)
            obj.Nstep = params.Nstep;
            obj.Nq    = numel(q0);
            obj.Nu    = numel(u0);
            obj.qmin  = -100 * ones(obj.Nq, 1);
            obj.qmax  =  100 * ones(obj.Nq, 1);
            obj.lb    = [obj.qmin; -inf(obj.Nu, 1)];
            obj.ub    = [obj.qmax;  inf(obj.Nu, 1)];

            obj.PARAMS.init_valve_height = params.init_valve_height;
            obj.PARAMS.init_arm_dist     = params.init_arm_dist;   % FIX 4 (source)
            obj.PARAMS.g_des             = params.g_des;

            % FIX 7: Removed dead-code zero assignments for obj.u0 / obj.q0.
            %        Store the actual initial state directly.
            obj.q0 = q0;
            obj.u0 = u0;
            obj.x0 = [q0; u0];
        end
        % ────────────────────────────────────────────────────────────────────
        % FIX 1: Added 'obj' as the first argument.
        % FIX 2: Added 'cnt' as an explicit argument so it is in scope.
        function [Q_opt, U_opt] = solve_trajectory(obj, x0, dyn, cnt)

            % FIX 6: Validate that x0 has the expected number of elements.
            expected = (obj.Nq + obj.Nu) * obj.Nstep;
            assert(numel(x0) == expected, ...
                'PathPlanner:solve_trajectory: x0 has %d elements but expected %d.', ...
                numel(x0), expected);

            options = optimoptions('fmincon', ...
                'Display',                'iter', ...
                'Algorithm',              'interior-point', ...
                'MaxFunctionEvaluations', 50000, ...
                'ConstraintTolerance',    1e-3);

            % FIX 2: 'cnt' is now passed through from the argument list above.
            [x_opt, ~] = fmincon( ...
                @(x) path_objective(obj, x, dyn, cnt), ...
                x0, [], [], [], [], obj.lb, obj.ub, ...
                @(x) path_constraints(obj, x, dyn), ...
                options);

            % Unpack the optimised flat vector back into matrices.
            x_mat = reshape(x_opt, obj.Nq + obj.Nu, obj.Nstep);
            Q_opt = x_mat(1:obj.Nq,      :);
            U_opt = x_mat(obj.Nq+1:end,  :);
        end
        % ────────────────────────────────────────────────────────────────────
        function cost = path_objective(obj, x, dyn, cnt)

            x_mat = reshape(x, obj.Nq + obj.Nu, obj.Nstep);
            Q = x_mat(1:obj.Nq,     :);
            U = x_mat(obj.Nq+1:end, :);

            % 1. Smoothness cost
            Wq = eye(obj.Nq) * 1.0;
            Wu = eye(obj.Nu) * 0.1;

            cost_smoothness = 0;
            % FIX 3: 'N' → 'obj.Nstep'
            for k = 1:obj.Nstep-1
                dq = Q(:, k+1) - Q(:, k);
                du = U(:, k+1) - U(:, k);
                cost_smoothness = cost_smoothness + dq'*Wq*dq + du'*Wu*du;
            end

            % 2. Final-pose error cost (position only)
            % FIX 3: 'N' → 'obj.Nstep'
            q_final = Q(:, obj.Nstep);
            u_final = U(:, obj.Nstep);

            [g_cell, ~, ~, ~, ~] = dyn.FD(q_final, u_final);
            g_current = g_cell{end};

            % FIX 5: Initialise g_target as a proper 4×4 identity before
            %         writing only the translation column.
            g_target         = eye(4);
            g_target(1:3, 4) = obj.PARAMS.g_des(:, end);

            g_e          = cnt.ginv(g_target) * g_current;
            theta_e      = 1e-5;           % orientation ignored by design
            error_twist  = cnt.vee(cnt.log_map(g_e, theta_e));
            cost_final   = 0.5 * norm(error_twist)^2;

            % 3. Weighted sum — W_final is large so goal-reaching dominates
            W_final = 1e3;
            cost = cost_smoothness + W_final * cost_final;
        end
        % ────────────────────────────────────────────────────────────────────
        function [c, ceq] = path_constraints(obj, x, dyn)

            x_mat = reshape(x, obj.Nq + obj.Nu, obj.Nstep);
            Q = x_mat(1:obj.Nq,     :);
            U = x_mat(obj.Nq+1:end, :);

            ceq = [];
            c   = [];

            % FIX 3: 'N' → 'obj.Nstep'
            for k = 1:obj.Nstep
                q = Q(:, k);
                u = U(:, k);

                [g_cell, ~, F, Bq, K] = dyn.FD(q, u);

                % 1. Kinetostatic equilibrium
                ceq = [ceq; K*q - Bq*u - F];  %#ok<AGROW>

                % 2. Task-geometry constraints
                p1 = g_cell{10}(1:3, 4);
                p2 = g_cell{end}(1:3, 4);

                % FIX 4: 'init_arm_dist' → 'obj.PARAMS.init_arm_dist'
                dist_err = (p1 - p2)' * (p1 - p2) - obj.PARAMS.init_arm_dist^2;
                z1_err   = p1(3) - obj.PARAMS.init_valve_height;
                z2_err   = p2(3) - obj.PARAMS.init_valve_height;

                ceq = [ceq; dist_err; z1_err; z2_err];  %#ok<AGROW>
            end
        end
        % ────────────────────────────────────────────────────────────────────
    end
end