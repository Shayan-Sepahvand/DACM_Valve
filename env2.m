classdef env2
    % -----------------------------------------------------------
    properties
        stiffness_h;
        damping_ratio_h;
        n;
    end
    % -----------------------------------------------------------
    methods
        function obj = env2()             
            % Hunt-Crossley parameters
            obj.stiffness_h = 500; 
            obj.damping_ratio_h = 10; 
            obj.n = 1.5;
        end
        % -----------------------------------------------------------
        function [F, Fext_y_2] = interaction_force(obj, g_cell, eta_cell, J_cell, larm, F)
            
            % Pre-allocate output 
            Fext_y_2 = 0; 
            
            Lscale = larm;
            
            % Extract kinematics for the end effector
            ytip2 = g_cell{end}(2,4); 
            vtip2 = eta_cell{end}(5); 
            y_eq2 = 0.2;
            
            % --- Force Calculation ---
            if (ytip2 < y_eq2)
                delta2 = abs(ytip2 - y_eq2); 
                
                % Hunt-Crossley calculation
                F_k2 = obj.stiffness_h * (delta2 ^ obj.n);
                F_d2 = -obj.damping_ratio_h * (delta2 ^ obj.n) * vtip2;
                
                F_spring2 = F_k2 + F_d2;
                
                % Unilateral constraint (push only, no pull)
                if F_spring2 < 0
                    F_spring2 = 0; 
                end
                
                % FIX 1: Actually assign the calculated force to the output variable!
                Fext_y_2 = F_spring2; 
            else
                F_spring2 = 0;  
            end
               
            Fp_vec = [0 0 0 0 F_spring2 0]';
            Fp_vec(1:3) = Fp_vec(1:3)/Lscale^2;
            Fp_vec(4:6) = Fp_vec(4:6)/Lscale;
            
            % -----------------------------------------------------------
            % Adjoint mapping to prevent unwanted moment generation
            g_here_without_translation = [g_cell{end}(:,1:3), [0,0,0,1]']; 
            Ad_g_here_inv = dinamico_Adjoint(ginv(g_here_without_translation)); 
            % -----------------------------------------------------------
            
            Fext = J_cell{end}' * Ad_g_here_inv * Fp_vec * Lscale^2;
            F = F + Fext;
        end
    end
end