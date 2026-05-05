classdef kinostatic
    properties
        Nq = 10; 
        Nu = 8;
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
 % ────────────────────────────────────────────────────────────────────────────────────────────────────
    methods
        function obj = kinostatic(q0, u0, params)
            obj.Nq = numel(q0);
            obj.Nu = numel(u0);
            obj.qmin = -100 * ones(obj.Nq, 1);
            obj.qmax =  100 * ones(obj.Nq, 1);
            obj.lb = [obj.qmin; -inf(obj.Nu, 1)];
            obj.ub = [obj.qmax;  inf(obj.Nu, 1)];
            obj.PARAMS.init_valve_height = params.init_valve_height;
            obj.PARAMS.init_arm_dist = params.init_arm_dist;
            obj.u0 = zeros(obj.Nu,1);
            obj.q0 = zeros(obj.Nq,1);
            obj.x0 = [q0; u0];
            obj.PARAMS.g_des = params.g_des;
        end
 % ────────────────────────────────────────────────────────────────────────────────────────────────────
        function [q_opt, u_opt] = solve_kinetostatics(obj, dyn, cnt)
            options = optimoptions('fmincon', ...
                'Display', 'iter', ...
                'Algorithm', 'interior-point', ...
                'MaxFunctionEvaluations', 5000, ...
                'ConstraintTolerance', 1e-3);
        
            % CORRECTION: Pass 'x' into the objective and constraint functions, 
            % and make sure 'obj' is passed to the constraint function.
            [x_opt, ~] = fmincon(@(x) objective_func(obj, x, dyn, cnt), ...
                                 obj.x0, [], [], [], [], obj.lb, obj.ub, ...
                                 @(x) constraint_func(obj, x, dyn), options);
                    
            q_opt = x_opt(1:obj.Nq);
            u_opt = x_opt(obj.Nq+1 : end);
        end
 % ────────────────────────────────────────────────────────────────────────────────────────────────────
        % CORRECTION: Added 'x' as an input argument so the optimizer can vary the state.
        function cost = objective_func(obj, x, dyn, cnt) 
            
            % CORRECTION: Extract current q and u from the optimization variable x
            q = x(1:obj.Nq);
            u = x(obj.Nq+1:end);
            
            % CORRECTION: Evaluate FD using the current 'q' and 'u', not obj.q0 and obj.u0
            [g_cell, ~, ~, ~, ~] = dyn.FD(q, u);
            g_current = g_cell{end}; 
            g_target(1:3,4) = obj.PARAMS.g_des(:,end);
            g_e = cnt.ginv(g_target) * g_current; 
            % [theta_e, ~] = angle_axis_from_T(g_e);
            theta_e = 1e-5;% we do not care about the orientation
            error_twist = cnt.vee(cnt.log_map(g_e, theta_e)); 
            cost = 0.5 * norm(error_twist)^2;
        end
 % ────────────────────────────────────────────────────────────────────────────────────────────────────
        % CORRECTION: Return [c, ceq] for fmincon. Added 'obj' and 'x' as input arguments.
        function [c, ceq] = constraint_func(obj, x, dyn)
            
            % CORRECTION: fmincon needs 'c' (inequality constraints). Set to empty here.
            c = []; 
            
            % CORRECTION: Extract current q and u from the optimization variable x
            q = x(1:obj.Nq);
            u = x(obj.Nq+1:end);
            
            % 1. Unpack variables    
            % CORRECTION: Evaluate using the current 'q' and 'u' from the optimizer
            [g_cell, ~, F, Bq, K] = dyn.FD(q, u);
            ceq_equilibrium = K*q - Bq*u - F; 
        
            p1 = g_cell{10}(1:3, 4);
            p2 = g_cell{end}(1:3, 4);
        
            dist_err = (p1 - p2)' * (p1 - p2) - obj.PARAMS.init_arm_dist^2;
        
            z1_err = p1(3) - obj.PARAMS.init_valve_height;
            z2_err = p2(3) - obj.PARAMS.init_valve_height;
        
            ceq = [ceq_equilibrium; 
                   dist_err; 
                   z1_err; 
                   z2_err];
        end
 % ────────────────────────────────────────────────────────────────────────────────────────────────────
    end
end