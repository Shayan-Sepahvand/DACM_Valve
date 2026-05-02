classdef dualACM_FD < dualACM

    properties
        gf_s;        %Transformation to joint from center of area
        gi_s;
        gi_s_2;
        g_ini;
        G;
        nGauss;            %Number of Gaussian Quadrature points
        armsoffset;
        
    end
    
    methods
        function obj = dualACM_FD(obj)

            obj.nGauss = 5;            %Number of Gaussian Quadrature points

            % static transformations
            obj.gf_s = eye(4); 

            obj.armsoffset = 0.2;

            % static transformation between the uav base and the base of the soft arm
            obj.gi_s =...
            [0, 1, 0, 0;
             1, 0, 0, -obj.armsoffset;
             0, 0,-1, 0;
             0, 0, 0, 1];

             obj.gi_s_2 =...
             [0, 1, 0, 0;
              1, 0, 0, obj.armsoffset;
              0, 0,-1, 0;
              0, 0, 0, 1];

            % static transformation between the uav base and the base of the soft arm
            obj.g_ini = [1, 0, 0, 0;
             0, 1, 0, 0;
             0, 0, 1, 0;
             0, 0, 0, 1];






            obj.G = [0,0,0,0,0,-9.8]'; %gravity

        end
        
        function [g_cell, J_cell, Jd_cell, eta_cell, M, C, F, Bq, D, K]  = FD(obj, qqd)
            %% Dynamics

            [Xs, Ws, nip] = GaussQuadrature(obj.nGauss); %This script is for computing definite integrals using Legendre-Gauss Quadrature.

            % dof = 2;
            ndof = 10; % I changed it myself
            q = qqd(1:ndof);
            qd = qqd(ndof+1:2*ndof);
            F = zeros(ndof,1);
            g_cell = cell(17,1); %(3 for uav, 7 for arm 1, 7 for arm 2)
            J_cell = cell(17,1);
            Jd_cell = cell(17,1);
            eta_cell = cell(17,1);
            % ========================================================================================
            % Forward, Differential Kinematics, and Dyanmic matrix calcualtion
            % ========================================================================================
            % frame 1 (attache at the top of the uav) 
            % ========================================================================================
            % There is a joint between frame 0 and frame 1

            J_here   = zeros(6,ndof); %8joints (6 for uav, 2 for arm1, 2 for arm 2)
            eta_here = zeros(6,1);
            % Free joint
            xi_uav = q(1:6);
            xi_dot_uav = qd(1:6);
            % g_joint is the transformation between the uav frame before and after
            % rotation
            [g_joint, Tg, Tgd] = variable_expmap_gTgTgd(xi_uav, xi_dot_uav);
            Ad_g_joint_inv = dinamico_Adjoint(ginv(g_joint));
            Tg_here = zeros(6,ndof);
            Tg_here(:,1:6)  = Tg;
            %updating g, Jacobian, Jacobian_dot and eta
            
            g_cell{1} = obj.g_ini * g_joint; %global pose
            eta_cell{1} = Ad_g_joint_inv * (eta_here + Tg * xi_dot_uav); %local twist
            J_cell{1} = Ad_g_joint_inv * (J_here + Tg_here);  %local jacobian 
            % ========================================================================================
            % frame 2 (center of mass of the uav)
            % ========================================================================================
            % base (rigid link)
            gi_r = [eye(3),[0;0;-obj.cz];[0 0 0 1]];
            gi        = gi_r;
            Ad_gi_inv = dinamico_Adjoint(ginv(gi));
            
            g_cell{2}    = g_cell{1}*gi;
            J_cell{2}  = Ad_gi_inv * J_cell{1};
            % update the counter to put everything in the larger matrix
            M_here = obj.M_r;
            F = F + J_cell{2}' * M_here * dinamico_Adjoint(ginv(g_cell{2})) * obj.G; % global gravity matrix
            % ========================================================================================
            % frame 3 (end of the the uav)
            % ========================================================================================
            gf_r = [eye(3),[0;0;-(obj.L_uav-obj.cz)];[0 0 0 1]];
            % bringing all quantities to the end of rigid link
            gf        = gf_r;
            g_cell{3}    = g_cell{2}*gf;
            Ad_gf_inv = dinamico_Adjoint(ginv(gf));
            
            J_cell{3}    = Ad_gf_inv*J_cell{2};
            % ========================================================================================
            % frame 4 (first significant point on the soft arm) - arm base
            % ========================================================================================
            %updating g, Jacobian, Jacobian_dot and eta at X=0
            Ad_gi_inv = dinamico_Adjoint(ginv(obj.gi_s));
            
            g_cell{4}    = g_cell{3} * obj.gi_s;
            J_cell{4}    = Ad_gi_inv * J_cell{3};            
            q_here = q(7:8);
            qd_here = qd(7:8);
            %scaling of quantities using the formula: Lscale m = 1 unit
            Lscale         = obj.larm;
            g_cell{4}(1:3,4)  = g_cell{4}(1:3,4)/Lscale;
            J_cell{4}(4:6,:)  = J_cell{4}(4:6,:)/Lscale;
            obj.G = obj.G/Lscale;
            % ========================================================================================
            % frames 5 to 11 (7 frames attached to the soft arm A + 1 for the base)
            % ========================================================================================
            TBGamma_here = zeros(6,ndof);
            k = 5;
            
            for ii = 2 : nip %iterates from the base to the last significant point
                H = Xs(ii) - Xs(ii-1); %the distance between each two significant points
                xi_here = H * (obj.B*q_here + obj.xi_stars);
                xi_dot_here = H * obj.B * qd_here;
                [gh, Tg, Tgdot] = variable_expmap_gTgTgd(xi_here, xi_dot_here);
                TBGamma_here(:,7:8)  = Tg * H * obj.B;
                Ad_gh_inv  = dinamico_Adjoint(ginv(gh));
                %-----------------------------------------------------------------------------
                %updating g, Jacobian, Jacobian_dot and eta
                g_cell{k}     = g_cell{k-1}*gh; % is the global config
                J_cell{k}     = Ad_gh_inv * (J_cell{k-1} + TBGamma_here); % yields local twist.
                %itegrals evaluation
                if Ws(ii)>0
                    W_here  = Ws(ii);
                    Ms_here = obj.Ms;
                    %scaling
                    Ms_here(1:3,:) = Ms_here(1:3,:)/Lscale;
                    Ms_here(4:6,:) = Ms_here(4:6,:)*Lscale;
                    F = F + W_here*J_cell{k}'*Ms_here*dinamico_Adjoint(ginv(g_cell{k}))*obj.G*Lscale^2; %rescale (mg is the force and we need to first transform it to the local frame using the Adinv and to the joint space uisng the Jacobian transpose
                end
                k = k + 1;
                
            end
            %scaling back quantities
            end1 = 10;
            g_cell{end1}(1:3,4) = g_cell{end1}(1:3,4)*Lscale;
            J_cell{end1}(4:6,:)  = J_cell{end1}(4:6,:)*Lscale;
            obj.G = obj.G*Lscale;
            Ad_gf_inv = dinamico_Adjoint(ginv( obj.gf_s));
            g_cell{end1}    = g_cell{10}* obj.gf_s;
            J_cell{end1}    = Ad_gf_inv*J_cell{end1};

            %% End of Discrete Kinematics and Calculation of M and C1, and F
            % Dynamics (or Finding the Rest of the matrices)
            % ==================================================================
            % Calculating B (or Bq) Matrix
            % ==================================================================
            % ==================================================================
            % Finding the value of Bq for the UAV wrench(Bq maps the wrench to the
            % joint space
            % ==================================================================
            q_here = q(7:8);
            Bq   = zeros(10,10);
            J_here = J_cell{1}(1:6,:);
            S_here = J_here(:,1:6);
            B_here = eye(6);
            Bq(1:6,1:6) = S_here'*B_here; %The reason for S is that it maps the uav wrench to the joint space
            % ==================================================================
            % Calculating the unit vector of the tangent to the backbone and mapping from tendon tension to force applied to the backbone 
            % ==================================================================
            Lscale  = obj.larm;
            dc_here     = [0 0.02 0]';% The vector of position of the tendon described in the local backbone frame (be very careful choosing this as it depends on dof defined by B
            dcp_here    = zeros(3,1);
            xi_star = [0,0,0,0,0,1]'; %xi_star is the undeformed strain vector for each of these signidcant points and also the zana points around each significant point(4 points)
            xi_star(4:6) = xi_star(4:6)*Lscale; %scaling
            B_here = obj.B(:,1);
            xi_here = B_here*q_here(1) + xi_star;
            xihat_here123  = [0 -xi_here(3) xi_here(2) xi_here(4);xi_here(3) 0 -xi_here(1) xi_here(5);-xi_here(2) xi_here(1) 0 xi_here(6)];%4th row is avoided to speedup calculation
            tang = xihat_here123*[dc_here;1]+dcp_here;
            tang = tang/norm(tang);
            Btau = [[0 -dc_here(3) dc_here(2);dc_here(3) 0 -dc_here(1);-dc_here(2) dc_here(1) 0]*tang;tang]; % Btau = [d cross t, t] %maps tendon tension to the distributed force on the CR microelemtn
            Btau(1:3) = Btau(1:3)/Lscale;
            for k=1:nip %iterates through signigicant points
                if Ws(k)>0
                    Bq(7,7)  = Bq(7,7) + Ws(k)*B_here'*Btau*Lscale; %scaled back for addition
                end
            end
            % ==================================================================
            % Calculating the unit vector of the tangent to the backbone and mapping from tendon tension to force applied to the backbone 
            % ==================================================================
            q_here = q(7:8);            
            Lscale  = obj.larm;
            dc_here     = [0.02 0 0]';% The vector of position of the tendon described in the local backbone frame (be very careful choosing this as it depends on dof defined by B
            dcp_here    = zeros(3,1);
            
            B_here = obj.B(:,2);
            xi_here = B_here*q_here(2) + xi_star;
            xihat_here123  = [0 -xi_here(3) xi_here(2) xi_here(4);xi_here(3) 0 -xi_here(1) xi_here(5);-xi_here(2) xi_here(1) 0 xi_here(6)];%4th row is avoided to speedup calculation
            tang = xihat_here123 * [dc_here;1] + dcp_here;
            tang = tang/norm(tang);
            Btau = [[0 -dc_here(3) dc_here(2);dc_here(3) 0 -dc_here(1);-dc_here(2) dc_here(1) 0]*tang;tang]; % Btau = [d cross t, t]
            Btau(1:3) = Btau(1:3)/Lscale;

            for k=1:nip %iterates through signigicant points
                if Ws(k)>0
                    Bq(8,8)  = Bq(8,8) + Ws(k)*B_here'*Btau*Lscale; %scaled back for addition
                end
            end

            % ==================================================================
            % First Arm - Calculating K matrix (or C2) - Not affected by the kinematics
            % ==================================================================
            K = zeros(10,10);
            Ktemp  = 0;
            Es_here = obj.Es; %stiffness matrix
            Es_here(1:3,:) = Es_here(1:3,:)/Lscale^3;
            Es_here(4:6,:) = Es_here(4:6,:)/Lscale;
            for ii=1:nip
                if Ws(ii)>0
                    Ktemp = Ktemp + Ws(ii)*B_here'*Es_here*B_here;
                end
            end
            K(7:8,7:8) = Ktemp*Lscale^2;
            %% Second Arm Kinematics
            % ========================================================================================
            % frame 11 (first significant point on the 2nd soft arm) - arm base
            % ========================================================================================

            % dof = 2;
            ndof = 10; % I changed it myself
            q = qqd(1:ndof);
            qd = qqd(ndof+1:2*ndof);
            [Xs, Ws, nip] = GaussQuadrature(obj.nGauss); %This script is for computing definite integrals using Legendre-Gauss Quadrature.
            
            %updating g, Jacobian, Jacobian_dot and eta at X=0 of arm (b)
            Ad_gi_inv_2 = dinamico_Adjoint(ginv(obj.gi_s_2));
            
            g_cell{11}    = g_cell{3} * obj.gi_s_2; % since we have used cell 4 to 10 for the first arm
            J_cell{11}    = Ad_gi_inv_2 * J_cell{3};
            
            q_here = q(9:10);
            qd_here = qd(9:10);
            
            %scaling of quantities using the formula: Lscale m = 1 unit
            Lscale         = obj.larm;
            g_cell{11}(1:3,4)  = g_cell{11}(1:3,4)/Lscale;
            J_cell{11}(4:6,:)  = J_cell{11}(4:6,:)/Lscale;
            obj.G = obj.G/Lscale;
            
            % ========================================================================================
            % frames 12 to 17 (6 frames attached to the soft arm B)
            % ========================================================================================
            
            TBGamma_here = zeros(6,ndof);
            TBGammad_here = zeros(6,ndof);
            k = 12;
            
            for ii = 2 : nip %iterates from the base to the last significant point
                H = Xs(ii) - Xs(ii-1); %the distance between each two significant points
                xi_here = H * (obj.B*q_here + obj.xi_stars);
                xi_dot_here = H * obj.B * qd_here;
                [gh, Tg, Tgdot] = variable_expmap_gTgTgd(xi_here, xi_dot_here);
                TBGamma_here(:,9:10)  = Tg * H * obj.B;
                TBGammad_here(:,9:10) = dinamico_adj(eta_cell{k-1}) * TBGamma_here(:,9:10) + Tgdot * H * obj.B;
                Ad_gh_inv  = dinamico_Adjoint(ginv(gh));
                %-----------------------------------------------------------------------------
                %updating g, Jacobian, Jacobian_dot and eta
                g_cell{k}     = g_cell{k-1}*gh; % is the global config
                J_cell{k}     = Ad_gh_inv * (J_cell{k-1} + TBGamma_here); % yields local twist.
                Jd_cell{k}    = Ad_gh_inv * (Jd_cell{k-1} + TBGammad_here); %full
                eta_cell{k}   = Ad_gh_inv * (eta_cell{k-1} + Tg * xi_dot_here);
                %itegrals evaluation
                if Ws(ii)>0
                    W_here  = Ws(ii);
                    Ms_here = obj.Ms;
                    %scaling
                    Ms_here(1:3,:) = Ms_here(1:3,:)/Lscale;
                    Ms_here(4:6,:) = Ms_here(4:6,:)*Lscale;
                    F = F + W_here*J_cell{k}'*Ms_here*dinamico_Adjoint(ginv(g_cell{k}))*obj.G*Lscale^2; %rescale (mg is the force and we need to first transform it to the local frame using the Adinv and to the joint space uisng the Jacobian transpose
                end
                k = k + 1;
                
            end
            
            %scaling back quantities
            g_cell{end}(1:3,4) = g_cell{end}(1:3,4)*Lscale;
            J_cell{end}(4:6,:)  = J_cell{end}(4:6,:)*Lscale;
            obj.G = obj.G * Lscale;
            
            
           
            %% updating g, Jacobian, Jacobian_dot and eta at X=Lb
            Ad_gf_inv = dinamico_Adjoint(ginv(obj.gf_s));
            g_cell{end}    = g_cell{end}*obj.gf_s;
            J_cell{end}    = Ad_gf_inv*J_cell{end};
            Jd_cell{end}   = Ad_gf_inv*Jd_cell{end};
            eta_cell{end}  = Ad_gf_inv*eta_cell{end};
            
            
            % ==================================================================
            % Bq for the second arm 
            % ================================================================== 
            q_here = q(9:10);
            
            Lscale  = obj.larm;
            dc_here     = [0 0.02 0]';% The vector of position of the tendon described in the local backbone frame (be very careful choosing this as it depends on dof defined by B
            dcp_here    = zeros(3,1);
            xi_star = [0,0,0,0,0,1]'; %xi_star is the undeformed strain vector for each of these signidcant points and also the zana points around each significant point(4 points)
            xi_star(4:6) = xi_star(4:6)*Lscale; %scaling
            B_here = obj.B(:,1);
            xi_here = B_here*q_here(1) + xi_star;
            xihat_here123  = [0 -xi_here(3) xi_here(2) xi_here(4);xi_here(3) 0 -xi_here(1) xi_here(5);-xi_here(2) xi_here(1) 0 xi_here(6)];%4th row is avoided to speedup calculation
            tang = xihat_here123*[dc_here;1]+dcp_here;
            tang = tang/norm(tang);
            Btau = [[0 -dc_here(3) dc_here(2);dc_here(3) 0 -dc_here(1);-dc_here(2) dc_here(1) 0]*tang;tang]; % Btau = [d cross t, t]
            Btau(1:3) = Btau(1:3)/Lscale;
            for k=1:nip %iterates through signigicant points
                if Ws(k)>0
                    Bq(9,9)  = Bq(9,9) + Ws(k)*B_here'*Btau*Lscale; %scaled back for addition
                end
            end
            
            
            Lscale  = obj.larm;
            dc_here     = [0.02 0 0]';% The vector of position of the tendon described in the local backbone frame (be very careful choosing this as it depends on dof defined by B
            dcp_here    = zeros(3,1);
            
            B_here = obj.B(:,2);
            xi_here = B_here*q_here(2) + xi_star;
            xihat_here123  = [0 -xi_here(3) xi_here(2) xi_here(4);xi_here(3) 0 -xi_here(1) xi_here(5);-xi_here(2) xi_here(1) 0 xi_here(6)];%4th row is avoided to speedup calculation
            tang = xihat_here123*[dc_here;1]+dcp_here;
            tang = tang/norm(tang);
            Btau = [[0 -dc_here(3) dc_here(2);dc_here(3) 0 -dc_here(1);-dc_here(2) dc_here(1) 0]*tang;tang]; % Btau = [d cross t, t]
            Btau(1:3) = Btau(1:3)/Lscale;
            for k=1:nip %iterates through signigicant points
                if Ws(k)>0
                    Bq(10,10)  = Bq(10,10) + Ws(k)*B_here'*Btau*Lscale; %scaled back for addition
                end
            end
            
          
            % ==================================================================
            % Second Arm - Calculating K matrix (or C2) - Not affected by the kinematics
            % ==================================================================
            Ktemp  = 0;
            Es_here = obj.Es; %stiffness matrix
            Es_here(1:3,:) = Es_here(1:3,:)/Lscale^3;
            Es_here(4:6,:) = Es_here(4:6,:)/Lscale;
            for ii=1:nip
                if Ws(ii)>0
                    Ktemp = Ktemp + Ws(ii)*B_here'*Es_here*B_here;
                end
            end

            K(9:10,9:10) = Ktemp*Lscale^2;


        end

    end
end

