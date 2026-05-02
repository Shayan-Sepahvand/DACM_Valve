
function q = statics(q, u, dyn, envs, envs2)


    [g_cell, J_cell, F, Bq, K] = dyn.FD(q);

    q = qqd(1:ndof);

    J1 = J_cell{envs.arm_a_index};
    g1 = g_cell{envs.arm_a_index}    
    J2 = J_cell{end};
    g2 = g_cell{end};
    q = inv(K) * (tau - Bq*u - F )

end

