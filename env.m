classdef env
    % -----------------------------------------------------------
    properties
        environment_mdl;
        stiffness;
        damping;
        arm_a_index;
        
        % FIX 2: Added the missing properties for Hunt-Crossley
        stiffness_h;
        damping_ratio_h;
        n;
    end
    % -----------------------------------------------------------
    methods
        function obj = env() 
            obj.environment_mdl = "hunt_crossley";
            obj.stiffness = 1e4;
            obj.damping  = 1;   % Damping factor (Viscosity)
            obj.arm_a_index = 10;
            
            % Hunt-Crossley parameters
            obj.stiffness_h = 500; 
            obj.damping_ratio_h = 10; 
            obj.n = 1.5;
        end
        % -----------------------------------------------------------
        function [F, Fext_y_1] = interaction_force(obj, g_cell, eta_cell, J_cell, larm, F)
            
            % NEW FIX: Pre-allocate output to prevent "unassigned output" errors
            Fext_y_1 = 0; 
            
            Lscale = larm;
            ytip = g_cell{obj.arm_a_index}(2,4); 
            
            % NEW FIX: Check this index! It is likely 5 (or 2) for Y-velocity, not 4.
            % Assuming [wx, wy, wz, vx, vy, vz] convention for now:
            vtip = eta_cell{obj.arm_a_index}(5); 
            y_eq = -0.2;
            
            % --- 3. Force Calculation ---
            % NEW FIX: Use strcmp for safer text comparison
            if strcmp(obj.environment_mdl, "stiffness")
                if (ytip > y_eq)
                    F_spring  = -obj.stiffness * (ytip - y_eq)  - obj.damping * vtip ;
                else
                    F_spring = 0;  
                end
                Fext_y_1 = F_spring;
                
            elseif strcmp(obj.environment_mdl, "hunt_crossley")
                if (ytip > y_eq)
                    delta = ytip - y_eq; 
                    
                    % FIX 4: Use the specific Hunt-Crossley properties
                    F_k = -obj.stiffness_h * (delta ^ obj.n);
                    F_d = -obj.damping_ratio_h * (delta ^ obj.n) * vtip;
                    
                    F_spring = F_k + F_d;
                    
                    if F_spring > 0
                        F_spring = 0; % Unilateral constraint (push only, no pull)
                    end
                else
                    F_spring = 0;  
                end
                
                % FIX 3: Assign the result so Fp_vec doesn't crash
                Fext_y_1 = F_spring;
            end
            
            Fp_vec = [0 0 0 0 Fext_y_1 0]';
            Fp_vec(1:3) = Fp_vec(1:3)/Lscale^2;
            Fp_vec(4:6) = Fp_vec(4:6)/Lscale;
            
            % -----------------------------------------------------------
            % To answer your "whyyyy????" comment:
            % This zeroes out the translation vector so the Adjoint matrix 
            % only applies a pure rotation to the force vector, preventing 
            % unwanted moment generation from local offsets.
            g_here_without_translation = [g_cell{obj.arm_a_index}(:,1:3), [0,0,0,1]']; 
            Ad_g_here_inv = dinamico_Adjoint(ginv(g_here_without_translation)); 
            % -----------------------------------------------------------
            
            Fext = J_cell{obj.arm_a_index}' * Ad_g_here_inv * Fp_vec * Lscale^2;
            F = F + Fext;
        end
    end
end