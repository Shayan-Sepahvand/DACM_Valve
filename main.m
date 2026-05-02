
clc
clear all
close all
%% 
addpath("./utility/")



%%  
acm = dualACM();
cnt = controller();
dyn = dualACM_FD();
envs = env();
envs2 = env2();

qini = load("qin.mat");
qini = qini.qqd_opt(end,:);
tmax = 10;
q0 = qini(1:10)'
u = zeros(10,1);

% ans =
% 
%     0.9973   -0.0242    0.0699   -0.0047
%     0.0293    0.9969   -0.0733    0.2087
%    -0.0679    0.0752    0.9949    1.7029
%          0         0         0    1.0000


[g_cell, J_cell, F, Bq, K] = dyn.FD(q0, u);

g_cell{10}

g_cell{end}

function [c, ceq] = constraint_func(x, dyn)
    % Unpack variables
    Nq = dyn.ndof;
    Nu = dyn.nu;
    q = x(1:Nq);
    u = x(Nq+1 : Nq+Nu);
    lambda = x(Nq+Nu+1 : end);
    
    % Get dynamics matrices
    [~, J_cell, F, Bq, K] = dyn.FD(q);
    
    % You need the Jacobian associated with the constraints (A matrix in your eq)
    A = dyn.get_constraint_jacobian(q); 
    
    % --- EQUALITY CONSTRAINTS (ceq = 0) ---
    % 1. Kinetostatic equilibrium: Kq - Bu - F - A^T * lambda = 0
    ceq1 = K*q - Bq*u - F - A'*lambda;
    
    % 2. Kinematic loop closures: ec(q) = 0
    ceq2 = dyn.kinematic_loops(q); 
    
    % 3. Other equality constraints: ceq(q, X) = 0
    ceq3 = dyn.other_eq_constraints(q); 
    
    % Combine all equality constraints into one vector
    ceq = [ceq1; ceq2; ceq3];
    
    % --- INEQUALITY CONSTRAINTS (c <= 0) ---
    % 4. cin(q, X) <= 0
    c1 = dyn.ineq_constraints(q); 
    
    % Combine all inequality constraints
    c = [c1];
end

%% 


