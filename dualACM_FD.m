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
    % ***********************************************************************************
    methods
        function obj = dualACM_FD(obj) %class constructor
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
    % *********************************************************************************** class functions  
        function [g_cell, J_cell, F, Bq, K]  = FD(obj , q , u)
            %% statics

            [Xs, Ws, nip] = GaussQuadrature(obj.nGauss); %This script is for computing definite integrals using Legendre-Gauss Quadrature.

            % dof = 2;
            ndof = 10; % I changed it myself
            F = zeros(ndof,1);
            g_cell = cell(17,1); %(3 for uav, 7 for arm 1, 7 for arm 2)
            J_cell = cell(17,1);

            % There is a joint between frame 0 and frame 1

            J_here   = zeros(6,ndof); %8joints (6 for uav, 2 for arm1, 2 for arm 2)
            % Jd_here  = zeros(6,ndof);
            % eta_here = zeros(6,1);
            % Free joint
            xi_uav = q(1:6);
            xi_dot_uav = zeros(6,1);
            xi_dot_here = zeros(6,1);
            % g_joint is the transformation between the uav frame before and after
            % rotation
            [g_joint, Tg, Tgd] = variable_expmap_gTgTgd(xi_uav, xi_dot_uav);
            Ad_g_joint_inv = dinamico_Adjoint(ginv(g_joint));
            Tg_here = zeros(6,ndof);
            Tg_here(:,1:6)  = Tg;
            % Tg_dot_here = zeros(6,ndof);
            
            g_cell{1} = obj.g_ini * g_joint; %global pose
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
            % qd_here = qd(7:8);
            %scaling of quantities using the formula: Lscale m = 1 unit
            Lscale         = obj.larm;
            g_cell{4}(1:3,4)  = g_cell{4}(1:3,4)/Lscale;
            J_cell{4}(4:6,:)  = J_cell{4}(4:6,:)/Lscale;
            obj.G = obj.G/Lscale;
            % ========================================================================================
            % frames 5 to 11 (7 frames attached to the soft arm A + 1 for the base)
            % ========================================================================================
            TBGamma_here = zeros(6,ndof);
            % TBGammad_here = zeros(6,ndof);
            k = 5;
            
            for ii = 2 : nip %iterates from the base to the last significant point
                H = Xs(ii) - Xs(ii-1); %the distance between each two significant points
                xi_here = H * (obj.B*q_here + obj.xi_stars);
                [gh, Tg, Tgdot] = variable_expmap_gTgTgd(xi_here, xi_dot_here);
                TBGamma_here(:,7:8)  = Tg * H * obj.B;
                Ad_gh_inv  = dinamico_Adjoint(ginv(gh));
                %-----------------------------------------------------------------------------
                g_cell{k}     = g_cell{k-1}*gh; % is the global config
                J_cell{k}     = Ad_gh_inv * (J_cell{k-1} + TBGamma_here); % yields local twist.
                %itegrals evaluation
                if Ws(ii)>0
                    W_here  = Ws(ii);
                    Ms_here = obj.Ms;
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
            g_cell{end1} = g_cell{10}* obj.gf_s;
            J_cell{end1} = Ad_gf_inv*J_cell{end1};

            %% End of Discrete Kinematics and Calculation of M and C1, and F
            % ==================================================================
            q_here = q(7:8);
            J_here = J_cell{1}(1:6,:);
            S_here = J_here(:,1:6);
            Bq = zeros(10, 10); %diag(Bm, Ba1, Ba2)
            % % # Constants
            % rm = 0.23;
            % kd = 0.01;
            % % # Gamma matrix for underactuation platform
            % gamma_m =  [0,  rm,   0, -rm;
            %            -rm,   0,  rm,   0;
            %             kd, -kd,  kd, -kd;
            %              0,   0,   0,   0;
            %              0,   0,   0,   0;
            %              1,   1,   1,   1;];
            % %6 by 4
            % Bm = gamma_m; 

                        % Base parameters
            rm = 0.23;    % Arm length (m)
            kd = 0.01;    % Drag-to-thrust ratio
            alpha = 0.3;  % Tilt angle of the rotors in radians (approx 17 degrees)
            
            % Initialize an empty 6x6 Gamma matrix
            gamma_m = zeros(6, 6);
            
            % Loop through all 6 rotors to calculate their forces and torques
            for i = 1:6
                % Angle of the rotor arm on the XY plane (0, 60, 120, 180, 240, 300 degrees)
                theta = (i - 1) * (pi / 3); 
                
                % Alternating spin direction (1 for CCW, -1 for CW)
                spin_dir = (-1)^(i-1); 
                
                % Position vector of the rotor relative to the center of mass
                p_i = [rm * cos(theta); 
                       rm * sin(theta); 
                       0];
                       
                % Thrust vector (tilted by alpha around the arm's axis)
                % This alternates the tilt inward/outward or sideways depending on configuration
                v_i = [ -sin(alpha) * sin(theta);
                         sin(alpha) * cos(theta);
                         cos(alpha) ];
                         
                % 1. Forces (Fx, Fy, Fz)
                F_i = v_i;
                
                % 2. Torques (Tau_x, Tau_y, Tau_z)
                % Torque = (Position x Force) + Drag Torque
                Tau_i = cross(p_i, F_i) + spin_dir * kd * v_i;
                
                % Populate the i-th column of the Gamma matrix
                % Ordering matches your original: [Torques; Forces]
                gamma_m(:, i) = [Tau_i; F_i];
            end
            
            % disp('Fully Actuated Tilted Hexarotor Gamma Matrix:');
            % disp(gamma_m);
            Bq(1:6, 1:6) = S_here'*gamma_m;   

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
            % qd_here = qd(7:8);
            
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

            ndof = 10; % I changed it myself
            [Xs, Ws, nip] = GaussQuadrature(obj.nGauss); %This script is for computing definite integrals using Legendre-Gauss Quadrature.
            
            %updating g, Jacobian, Jacobian_dot and eta at X=0 of arm (b)
            Ad_gi_inv_2 = dinamico_Adjoint(ginv(obj.gi_s_2));
            
            g_cell{11}    = g_cell{3} * obj.gi_s_2; % since we have used cell 4 to 10 for the first arm
            J_cell{11}    = Ad_gi_inv_2 * J_cell{3};  
            q_here = q(9:10);
            Lscale         = obj.larm;
            g_cell{11}(1:3,4)  = g_cell{11}(1:3,4)/Lscale;
            J_cell{11}(4:6,:)  = J_cell{11}(4:6,:)/Lscale;
            obj.G = obj.G/Lscale;
            
            % ========================================================================================
            % frames 12 to 17 (6 frames attached to the soft arm B)
            % ========================================================================================
            TBGamma_here = zeros(6,ndof);
            k = 12;
            
            for ii = 2 : nip %iterates from the base to the last significant point
                H = Xs(ii) - Xs(ii-1); %the distance between each two significant points
                xi_here = H * (obj.B*q_here + obj.xi_stars);
                [gh, Tg, Tgdot] = variable_expmap_gTgTgd(xi_here, xi_dot_here);
                TBGamma_here(:,9:10)  = Tg * H * obj.B;
                Ad_gh_inv  = dinamico_Adjoint(ginv(gh));
                %-----------------------------------------------------------------------------
                %updating g, Jacobian, Jacobian_dot and eta
                g_cell{k}     = g_cell{k-1}*gh; % is the global config
                J_cell{k}     = Ad_gh_inv * (J_cell{k-1} + TBGamma_here); % yields local twist.
                %itegrals evaluation
                if Ws(ii)>0
                    W_here  = Ws(ii);
                    Ms_here = obj.Ms;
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
            % ==================================================================
            % Bq for the second arm 
            % ================================================================== 
            q_here = q(9:10);
            % qd_here = qd(9:10);
            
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

        % =============================================================================
        function c_vec = get_env_constraint(obj, g1, g2, J1, J2, D, Z0)

            % Extract positions (first 3 rows, 4th column of transformation matrix)
            p1 = g1(1:3, 4); 
            p2 = g2(1:3, 4);
            
            % % Get target values from your environment struct (passed into the function)
            % D = envs.rv; % Desired distance between arms
            % Z0 = envs.hv;  % Desired global Z height
            
            % --- 1. Evaluate the Constraint Vector c(q) ---
            c_dist = (p1 - p2)' * (p1 - p2) - D^2; % Squared distance error
            c_z1 = p1(3) - Z0;                     % Z-height error arm 1
            c_z2 = p2(3) - Z0;                     % Z-height error arm 2
            
            % Assemble the constraint vector (This corresponds to ceq2 in your main constraints)
            c_vec = [c_dist; 
                     c_z1; 
                     c_z2];
            
            % --- 2. Evaluate the Constraint Jacobian A ---
            Jv1 = J1(1:3, :);
            Jv2 = J2(1:3, :);
            
            dp = p1 - p2;
            A_dist = 2 * dp' * (Jv1 - Jv2); 
            A_z1 = Jv1(3, :); 
            A_z2 = Jv2(3, :); 
            
            % Assemble the full constraint Jacobian matrix A
            A = [A_dist; 
                 A_z1; 
                 A_z2];

            
        end

        function Gamma_principal = get_principal_twist(obj, Gamma)
            % 1. Use your existing function to get the target transformation 'g'
            % (We pass Gamma twice just to satisfy your function's signature)
            [g, ~, ~] = variable_expmap_gTgTgd(Gamma, Gamma); 
            
            R = g(1:3, 1:3);
            p = g(1:3, 4);
            
            % 2. Find the principal rotation angle (guaranteed between 0 and pi)
            theta = acos((trace(R) - 1) / 2);
            
            if theta < 1e-6
                % If there is essentially zero rotation, the twist is just pure translation
                Gamma_principal = [0; 0; 0; p];
                return;
            end
            
            % 3. Extract the principal rotation axis (omega)
            omega_hat = (R - R') / (2 * sin(theta));
            omega = [omega_hat(3,2); omega_hat(1,3); omega_hat(2,1)];
            
            % 4. Calculate the V_inverse matrix for the new principal angle
            % This handles the non-linear coupling that broke the previous attempt
            omega_hat_sq = omega_hat * omega_hat;
            V_inv = eye(3) - 0.5 * theta * omega_hat + ...
                    (1 - (theta * cos(theta/2)) / (2 * sin(theta/2))) * omega_hat_sq;
                    
            % 5. Calculate the true principal translational twist component
            v_theta = V_inv * p;
            
            % 6. Assemble the principal Gamma (smaller, identical pose)
            Gamma_principal = [omega * theta; v_theta];
            
            % Make sure it's a column vector if your original was a column vector
            if size(Gamma, 1) == 1
                Gamma_principal = Gamma_principal'; 
            end
        end

        % ================================================================================

    end
end

