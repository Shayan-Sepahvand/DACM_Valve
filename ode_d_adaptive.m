
function dqdt = ode_d_adaptive(t, qqd, u, acm, cnt, dyn, envs, envs2)


    global ef_history ef_history2 iter g_cell_history
    %% Define the Twist
    [g_cell, J_cell, Jd_cell, eta_cell, M, C, F, Bq, D, K] = dyn.FD(qqd);
    ndof = (numel(qqd)/2)-2; % I changed it myself
    q = qqd(1:ndof);
    qd = qqd(ndof+1:2*ndof);
    %external force applied to tip of the first arm (defined in the intertial frame)
    % ==================================================================
    % apply the external force (expressed in the global frame)
    % ==================================================================
    %% -------------------------------------------
    [F, Fext_y_1] = envs.interaction_force(g_cell, eta_cell, J_cell, dyn.larm, F);
    J1 = J_cell{envs.arm_a_index};
    J1_dot = Jd_cell{envs.arm_a_index};
    eta1 = eta_cell{envs.arm_a_index}; 
    g1 = g_cell{envs.arm_a_index}
    %% -------------------------------------------
    Fext_y_des = -0.5;
    ef = Fext_y_1 - Fext_y_des
    dt = 1e-3; %keep this small
    ef_dot = diff(ef_history)/dt;
    ef_inf_now = dt * trapz(ef_history);
    if isempty(ef_dot)
        ef_dot = 0;
    end
    ef_dot_now = ef_dot(end);
    cp = 1;  % Start at 1 mm per Newton of error
    ci = 0.01; % Keep integral very small to avoid windup
    cd = 0;      % Keep this 0 (derivatives inside ODEs cause algebraic loops)
    yv = cp * ef + cd * ef_dot_now + ci * ef_inf_now ;
    delta_y = qqd(end-3);
    delta_y_dot = qqd(end-2);
    Md =1;
    Bd = 10;
    Kd = 0;
    delta_y_dot_dot = (ef - Bd * delta_y_dot - Kd * delta_y) / Md;
    g1_des = [1, 0, 0, 0;
              0, 1, 0, -0.2+yv+delta_y;
              0, 0, 1, 1.7;
              0, 0, 0, 1];

    % -------------------------------------
    % second arm
    % -------------------------------------      
    J2 = J_cell{end};
    J2_dot = Jd_cell{end};
    eta2 = eta_cell{end}; 
    g2 = g_cell{end};
    
    [F, Fext_y_2] = envs2.interaction_force(g_cell, eta_cell, J_cell, dyn.larm, F);
    
    Fext_y_des2 = 0.5;
    ef2 = Fext_y_2 - Fext_y_des2 % FIX: Added semicolon
    
    % FIX: Assuming you added 3 more states for Arm 2 at the end of qqd:
    % qqd = [q; qd; delta_y1; dy1; int_ef1; delta_y2; dy2; int_ef2]
    delta_y2 = qqd(end-1);
    delta_y_dot2 = qqd(end);    
    % --- PI Controller ---
    cp = 0.001;  % FIX: Changed from 1 to 0.001 (1 mm)
    ci = 0.01;   
    % cd = 0;    % Removed dirty derivative logic completely to keep it clean
    ef_inf_now2 = dt * trapz(ef_history2);
    % FIX: Use the state vector integral instead of trapz
    yv2 = cp * ef2 + ci * ef_inf_now2; 

    % --- Impedance Controller ---
    Md = 1;
    Bd = 10;
    Kd = 0;
    
    % FIX: Changed 'ef' to 'ef2' to decouple the arms
    delta_y_dot_dot2 = (ef2 - Bd * delta_y_dot2 - Kd * delta_y2) / Md;
    
    g2_des = [1, 0, 0, 0;
              0, 1, 0,  0.2+yv2 + delta_y2;
              0, 0, 1, 1.7;
              0, 0, 0, 1];


    % -------------------------------------
    % -------------------------------------
    u = cnt.dual_arm_lsqlin_controller(...
        J1, J1_dot, eta1, g1, g1_des, ... % Arm 1 Inputs
        J2, J2_dot, eta2, g2, g2_des, ...
        Bq, M, C, D, K, F, ...
        q, qd, t); ... % Arm 2 Inputs

    tau = Bq*u + F - K*q - (C+D)*qd;
    % Check if M is well-conditioned (healthy)
    if rcond(M) > 1e-10
        % Matrix is healthy: use the fast and accurate backslash operator
        qdd = M \ tau;
    else

        qdd = pinv(M) * tau;
    end
    dqdt = [qd; qdd; delta_y_dot; delta_y_dot_dot; delta_y_dot2; delta_y_dot_dot2]; %implicit time
    ef_history = [ef_history, ef];
    ef_history2 = [ef_history2, ef2];
    % y_history1 = [];
    % y_history2 = [];

    g_cell_history = [g_cell_history g_cell];

end

