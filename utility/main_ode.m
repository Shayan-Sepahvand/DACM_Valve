function dqdt = main_ode(t,qqd,u)
%% Material Properties       
Rho = [6450,1000];        % Density [kg/m^3]         
E = 50e9;                 % Young's modulus [Pa]     
Poi = 0.33;               % Poisson's ratio [-]      
Eta = 1e2;                % Material Damping [Pa.s]  
G = E/(2*(1+Poi));        % Shear modulus [P

%% Define the Soft Arm
larm = 1;                    % Assining the length of each divisions of the link (soft link) [m]
gf_s = eye(4);        %Transformation to joint from center of area
%% Define the Aerial Platform
r_uav = 0.05;
A_uav = pi*r_uav^2;
L_uav = 0.3;
[Xs_r,Ws_r,nGauss_r] = GaussQuadrature(10);

V      = 0;  % Volume [m^3]
M_area = 0;

for ii = 2:nGauss_r-1

    V      = V + Ws_r(ii)*L_uav*A_uav;   % The distribution of significant points are not uniform.
    M_area = M_area + Ws_r(ii)*L_uav*A_uav*Xs_r(ii)*r_uav;
end

cz   = M_area/V;  %center of mass coordinates
mass = V*Rho(2);

Ix = 0;
Iz = 0;

for ii = 2:nGauss_r-1
    Ix     = Ix + Ws_r(ii)*L_uav*((pi/4)*r_uav^4 + pi*r_uav^2*(Xs_r(ii)*L_uav-cz)^2);
    Iz     = Iz + Ws_r(ii)*L_uav*((pi/2)*r_uav^4);
end

Iy = Ix;
Ix = Ix*Rho(2);
Iy = Iy*Rho(2);
Iz = Iz*Rho(2);

M_r   = double( ...
               [Ix 0 0 0 0 0; ...
                0 Iy 0 0 0 0; ...
                0 0 Iz 0 0 0;...
                0 0 0 mass 0 0; ...
                0 0 0 0 mass 0; ...
                0 0 0 0 0 mass] ...
                );
%% Define the Twist
Bdof = [1 0 0 0 0 0]'; %(6x1) array specifying the allowable DoFs of a soft piece. 1 if allowed 0 if not.
Bodr = [0 0 0 0 0 0]'; %(6x1) array specifying the order of allowed DoF (0: constant, 1: linear, 2: quadratic,...)

nGauss = 5;            %Number of Gaussian Quadrature points

[Xs,Ws,nip] = GaussQuadrature(nGauss); %This script is for computing definite integrals using Legendre-Gauss Quadrature.

%Legendre Polynomial (Shape Function)
dof = sum(Bdof);  %DoF
B = zeros(nip*6,dof);       %(6xdof) Base matrix calculated at lumped joints or ((6xnGauss)xdof) base matrices computed at every significant points of a soft division

X = Xs(1);
B(1:6,:) = B_LegendrePolynomial(X,Bdof,Bodr);

for ii=2:nip
    B(6*(ii-1)+1:6*ii,:) = Bdof;
end


xi_stars  = [0,0,0,0,0,1]';

xi_star = zeros(6*nip,4); %precomputation of xi_hat at all gauss and zannah gauss points
xi_star(1:6,1) = xi_stars; %1

for ii=2:nip
    xi_star((ii-1)*6+1:ii*6,1)     = xi_stars; %2 to nGauss
    xi_star((ii-2)*6+1:(ii-1)*6,2) = xi_stars; %1 to nGauss-1
    xi_star((ii-2)*6+1:(ii-1)*6,3) = xi_stars; %1 to nGauss-1
    xi_star((ii-2)*6+1:(ii-1)*6,4) = xi_stars; %1 to nGauss-1
end

% Compute Ms, Es, and Gs for a given Xs for each division of the link (script:MEG)
r_arm = 0.001;
Ix_p = (pi/4)*r_arm^4;
Iy_p = Ix_p;
Iz_p = Ix_p+Iy_p;
A_p  = pi*r_arm^2;

Ms = Rho(1)*diag([Ix_p, Iy_p, Iz_p, A_p, A_p, A_p]);
Es = diag([E*Ix_p, E*Iy_p, G*Iz_p, G*A_p, G*A_p, E*A_p]);
Gs = Eta*diag([3*Ix_p, 3*Iy_p, Iz_p,A_p, A_p, 3*A_p]);
%% Dynamics
ndof = dof + 6; % I changed it myself
q = qqd(1:ndof);
qd = qqd(ndof+1:2*ndof);
nsig = nip + 3; %Signifiant Points (2 for two links + 1 for rigid + nip for soft)

M = zeros(ndof,ndof);
C = zeros(ndof,ndof);
F = zeros(ndof,1);

g   = zeros(4*nsig,4);
J   = zeros(6*nsig,ndof);
eta = zeros(6*nsig,1);
Jd  = zeros(6*nsig,ndof); % for dependent base Jd is Z

% G = [0,0,0,0,0,-9.8]'; %gravity
G = [0,0,0,0,0,0]'; %gravity

i_sig     = 1;
i_sig_nj  = 1;
% ========================================================================================
% Forward, Differential Kinematics, and Dyanmic matrix calcualtion
% ========================================================================================

% ========================================================================================
% frame 1 (attache at the top of the uav) 
% ========================================================================================
% There is a joint between frame 0 and frame 1
% g_ini     = eye(4,4); %static uav pose with respect to the inertial frame
g_ini = [1, 0, 0, 0;
         0, 1, 0, 0;
         0, 0, 1, 0;
         0, 0, 0, 1];
g_here   = g_ini;
J_here   = zeros(6,7); %7joints
Jd_here  = zeros(6,7);
eta_here = zeros(6,1);
% Free joint
xi = q(1:6);
xi_dot = qd(1:6);

[g_joint, Tg, Tgd] = variable_expmap_gTgTgd(xi, xi_dot);

Tg_here = zeros(6,7);
Tg_here(:,1:6)  = Tg;
Tg_dot_here = zeros(6,7);
Tg_dot_here(:,1:6) = dinamico_adj(eta_here) * Tg + Tgd;

%updating g, Jacobian, Jacobian_dot and eta
g_here = g_here * g_joint; %global pose
Ad_g_joint_inv = dinamico_Adjoint(ginv(g_joint));
eta_here = Ad_g_joint_inv * (eta_here + Tg * xi_dot); %local twist

J_here = Ad_g_joint_inv * (J_here + Tg_here);  %local jacobian 
Jd_here = Ad_g_joint_inv * (Jd_here + Tg_dot_here);

% storing these values in a larger matrix
g((i_sig-1)*4+1:i_sig*4,:) = g_here;
J((i_sig-1)*6+1:i_sig*6,:) = J_here;
Jd((i_sig-1)*6+1:i_sig*6,:) = Jd_here;

% ========================================================================================
% frame 2 (center of mass of the uav)
% ========================================================================================
% base (rigid link)
gi_r = [eye(3),[0;0;-cz];[0 0 0 1]];
gi        = gi_r;
g_here    = g_here*gi;
Ad_gi_inv = dinamico_Adjoint(ginv(gi));
J_here    = Ad_gi_inv * J_here;
Jd_here   = Ad_gi_inv * Jd_here;
eta_here  = Ad_gi_inv * eta_here;
% update the counter to put everything in the larger matrix
i_sig = i_sig + 1;
i_sig_nj = i_sig_nj + 1;
% storing these values in a larger matrix
g((i_sig-1)*4+1:i_sig*4,:)  = g_here;
J((i_sig-1)*6+1:i_sig*6,:)  = J_here;
Jd((i_sig-1)*6+1:i_sig*6,:) = Jd_here;
eta((i_sig-1)*6+1:i_sig*6)  = eta_here;
M_here = M_r;
M     = M + J_here' * M_here * J_here; % (local) mass matrix of the uav
C     = C + J_here' * M_here * Jd_here + J_here' * dinamico_coadj(eta_here) * M_here* J_here;
F = F + J_here' * M_here * dinamico_Adjoint(ginv(g_here)) * G; % global gravity matrix
% ========================================================================================
% frame 3 (end of the the uav)
% ========================================================================================
gf_r = [eye(3),[0;0;-(L_uav-cz)];[0 0 0 1]];
% bringing all quantities to the end of rigid link
gf        = gf_r;
g_here    = g_here*gf;
Ad_gf_inv = dinamico_Adjoint(ginv(gf));

J_here    = Ad_gf_inv*J_here;
Jd_here   = Ad_gf_inv*Jd_here;
eta_here  = Ad_gf_inv*eta_here;

% ========================================================================================
% frame 4 (first significant point on the soft arm) - arm base
% ========================================================================================

% static transformation between the uav base and the base of the soft arm
gi_s = [0, 1, 0,  0;
        1, 0, 0,  0;
        0, 0,-1,  0;
        0, 0, 0,  1];

%updating g, Jacobian, Jacobian_dot and eta at X=0
g_here    = g_here * gi_s;

Ad_gi_inv = dinamico_Adjoint(ginv(gi_s));
J_here    = Ad_gi_inv * J_here;
Jd_here   = Ad_gi_inv * Jd_here;
eta_here  = Ad_gi_inv * eta_here;

q_here = q(7);
qd_here = qd(7);
%scaling of quantities using the formula: Lscale m = 1 unit
Lscale         = larm;
g_here(1:3,4)  = g_here(1:3,4)/Lscale;
J_here(4:6,:)  = J_here(4:6,:)/Lscale;
Jd_here(4:6,:) = Jd_here(4:6,:)/Lscale;
eta_here(4:6)  = eta_here(4:6)/Lscale;
G = G/Lscale;


% update the counter to put everything in the larger matrix
i_sig    = i_sig + 1;
i_sig_nj = i_sig_nj+1;

% storing the matrices
g((i_sig-1)*4+1:i_sig*4,:)  = g_here;
J((i_sig-1)*6+1:i_sig*6,:)  = J_here;
Jd((i_sig-1)*6+1:i_sig*6,:) = Jd_here;
eta((i_sig-1)*6+1:i_sig*6)  = eta_here;

% ========================================================================================
% frames 5 to 10 (6 frames attached to the soft arm)
% ========================================================================================
i_sig    = i_sig+1;
i_sig_nj = i_sig_nj+1;

B_Z1here  = Bdof;%note this step
TBGamma_here = zeros(6,ndof);
TBGammad_here = zeros(6,ndof);

for ii = 2 : nip %iterates from the base to the last significant point

    H = Xs(ii) - Xs(ii-1); %the distance between each two significant points

    xi_here = H * (B_Z1here*q_here + xi_stars);
    xi_dot_here = H * B_Z1here * qd_here;

    [gh, Tg, Tgdot] = variable_expmap_gTgTgd(xi_here, xi_dot_here);

    TBGamma_here(:,7)  = Tg * H * B_Z1here;
    TBGammad_here(:,7) = dinamico_adj(eta_here) * TBGamma_here(:,7) + Tgdot * H * B_Z1here;

    %-----------------------------------------------------------------------------
    %updating g, Jacobian, Jacobian_dot and eta
    g_here     = g_here*gh; %g_here is the global config
    Ad_gh_inv  = dinamico_Adjoint(ginv(gh));
    J_here     = Ad_gh_inv * (J_here + TBGamma_here); % yields local twist.
    Jd_here    = Ad_gh_inv * (Jd_here + TBGammad_here); %full
    eta_here   = Ad_gh_inv * (eta_here + Tg * xi_dot_here);

    g((i_sig-1)*4+1:i_sig*4,:)  = g_here;
    J((i_sig-1)*6+1:i_sig*6,:)  = J_here;
    Jd((i_sig-1)*6+1:i_sig*6,:) = Jd_here;
    eta((i_sig-1)*6+1:i_sig*6)  = eta_here;
    %integrals evaluation
    if Ws(ii)>0
        W_here  = Ws(ii);
        Ms_here = Ms;
        Ms_here_add = Ms_here;

        %scaling
        Ms_here(1:3,:) = Ms_here(1:3,:)/Lscale;
        Ms_here(4:6,:) = Ms_here(4:6,:)*Lscale;
        F = F + W_here*J_here'*Ms_here*dinamico_Adjoint(ginv(g_here))*G*Lscale^2; %rescale (mg is the force and we need to first transform it to the local frame using the Adinv and to the joint space uisng the Jacobian transpose

        Ms_here_add(1:3,:) = Ms_here_add(1:3,:)/Lscale;
        Ms_here_add(4:6,:) = Ms_here_add(4:6,:)*Lscale;

        Qtemp = W_here*J_here'*Ms_here_add*Lscale^2;%rescale (temporary variable to avoid repeated computation)
        M     = M+Qtemp*J_here;
        C     = C+Qtemp*Jd_here+W_here*J_here'*dinamico_coadj(eta_here)*Ms_here_add*J_here*Lscale^2; %rescale
    end
    i_sig    = i_sig+1;
    i_sig_nj = i_sig_nj+1;
end
%scaling back quantities
g_here(1:3,4) = g_here(1:3,4)*Lscale;
J_here(4:6,:)  = J_here(4:6,:)*Lscale;
Jd_here(4:6,:) = Jd_here(4:6,:)*Lscale;
eta_here(4:6)  = eta_here(4:6)*Lscale;
G = G*Lscale;
%updating g, Jacobian, Jacobian_dot and eta at X=L
g_here    = g_here*gf_s;
Ad_gf_inv = dinamico_Adjoint(ginv(gf_s));
J_here_L    = Ad_gf_inv*J_here;
Jd_here   = Ad_gf_inv*Jd_here;
eta_here  = Ad_gf_inv*eta_here;

% ==================================================================
% apply the external force (expressed in the global frame)
% ==================================================================
Fp_vec = [0 0 0 0 0 0]';
Fp_vec(1:3) = Fp_vec(1:3)/Lscale^2;
Fp_vec(4:6) = Fp_vec(4:6)/Lscale;
g_here_without_translation = [g_here(:,1:3), [0,0,0,1]']; %whyyyy????
Ad_g_here_inv = dinamico_Adjoint(ginv(g_here_without_translation));
% 
Fext = J_here_L'*Ad_g_here_inv*Fp_vec*Lscale^2;
F = F + Fext; %scaling back
%% End of Discrete Kinematics and Calculation of M and C1, and F
% Dynamics (or Finding the Rest of the matrices)
% ==================================================================
% Calculating B (or Bq) Matrix
% ==================================================================
% ==================================================================
% Finding the value of Bq for the UAV wrench(Bq maps the wrench to the
% joint space
% ==================================================================
Bq   = zeros(7,7);
J_here = J(1:6,:);
S_here = J_here(:,1:6);
B_here = eye(6);
Bq(1:6,1:6) = S_here'*B_here; %The reason for S is that it maps the uav wrench to the joint space
% ==================================================================
% Calculating the unit vector of the tangent to the backbone and mapping from tendon tension to force applied to the backbone 
% ==================================================================
Lscale  = larm;
dc_here     = [0 0.02 0]';% The vector of position of the tendon described in the local backbone frame (be very careful choosing this as it depends on dof defined by B
dcp_here    = zeros(3,1);
xi_star = [0,0,0,0,0,1]'; %xi_star is the undeformed strain vector for each of these signidcant points and also the zana points around each significant point(4 points)
xi_star(4:6) = xi_star(4:6)*Lscale; %scaling
B_here = [1, 0, 0, 0, 0, 0]';
xi_here = B_here*q_here + xi_star;
xihat_here123  = [0 -xi_here(3) xi_here(2) xi_here(4);xi_here(3) 0 -xi_here(1) xi_here(5);-xi_here(2) xi_here(1) 0 xi_here(6)];%4th row is avoided to speedup calculation
tang = xihat_here123*[dc_here;1]+dcp_here;
tang = tang/norm(tang);
Btau = [[0 -dc_here(3) dc_here(2);dc_here(3) 0 -dc_here(1);-dc_here(2) dc_here(1) 0]*tang;tang]; % Btau = [d cross t, t]
Btau(1:3) = Btau(1:3)/Lscale;
for k=1:nip %iterates through signigicant points
    if Ws(k)>0
        Bq(7,7)  = Bq(7,7) + Ws(k)*B_here'*Btau*Lscale; %scaled back for addition
    end
end
% ==================================================================
% Calculating D matrix (Drag) - Not affected by the kinematics
% ==================================================================
% no damping
% D = 0;
% with damping
D = zeros(7,7);
Dtemp = 0;
Gs_here = Gs; %screw damping matrix (constant) that impose the effect time derivatie of the strain to the internal force
%scaling
Gs_here(1:3,:) = Gs_here(1:3,:)/Lscale^3;
Gs_here(4:6,:) = Gs_here(4:6,:)/Lscale;
B_here = [1, 0, 0, 0, 0, 0]';
for ii=1:nip
    if Ws(ii)>0
        Dtemp = Dtemp + Ws(ii)*B_here'*Gs_here*B_here;
    end
end

D(7,7) = Dtemp*Lscale^2; %scaling back
% ==================================================================
% Calculating K matrix (or C2) - Not affected by the kinematics
% ==================================================================
K = zeros(7,7);
Ktemp  = 0;
Es_here = Es; %stiffness matrix
Es_here(1:3,:) = Es_here(1:3,:)/Lscale^3;
Es_here(4:6,:) = Es_here(4:6,:)/Lscale;
for ii=1:nip
    if Ws(ii)>0
        Ktemp = Ktemp + Ws(ii)*B_here'*Es_here*B_here;
    end
end
K(7,7) = Ktemp*Lscale^2;


qdd = M\(Bq*u+F-K*q-(C+D)*qd);

% dqdt is the vector containing qdd and qdot. 
dqdt=[qd;qdd]; %implicit time

end
