classdef dualACM
    
    % ======================================================
    properties
        % CRs
        Rho;        % Density [kg/m^3]         
        E;          % Young's modulus [Pa]     
        Poi;        % Poisson's ratio [-]      
        Eta;        % Material Damping [Pa.s]  
        Gsh;        % Shear modulus [Pa]
        larm;       % Assining the length of each divisions of the link (soft link) [m]
        r_arm;
        xi_stars;
        B;
        Ms;
        Es;
        Gs;

        % UAV
        r_uav;
        L_uav;
        A_uav;
        M_r;
        cz;
        
    end
    % ======================================================
    methods

         function obj = dualACM()
            % ARMs
            obj.Rho = [6450, 1000];                
            obj.E = 50e9;                     
            obj.Poi = 0.33;                    
            obj.Eta = 1e9;                 
            obj.Gsh = obj.E / (2 * (1 + obj.Poi)); 
            obj.larm = 1;
            obj.r_arm = 0.001;
            obj.B = [1, 0, 0, 0, 0, 0; 0, 1, 0, 0, 0, 0]';       %(6xdof) Base matrix calculated at lumped joints or ((6xnGauss)xdof) base matrices computed at every significant points of a soft division
            obj.xi_stars  = [0, 0, 0, 0, 0, 1]';
            % UAV
            obj.r_uav = 0.05;
            obj.L_uav = 0.3;
            obj.A_uav = pi*obj.r_uav^2;
            obj = obtain_moment_intertia(obj);
         end

         function obj = obtain_moment_intertia(obj)
            [Xs_r,Ws_r,nGauss_r] = GaussQuadrature(10);
            V      = 0;  % Volume [m^3]
            M_area = 0;
            for ii = 2:nGauss_r-1
                V      = V + Ws_r(ii) * obj.L_uav * obj.A_uav;   % The distribution of significant points are not uniform.
                M_area = M_area + Ws_r(ii) * obj.L_uav* obj.A_uav * Xs_r(ii)*obj.r_uav;
            end

            obj.cz   = M_area/V;  %center of mass coordinates
            mass = V * obj.Rho(2);
            Ix = 0;
            Iz = 0;

            for ii = 2:nGauss_r-1
                Ix     = Ix + Ws_r(ii)*obj.L_uav*((pi/4)*obj.r_uav^4 + pi*obj.r_uav^2*(Xs_r(ii)*obj.L_uav-obj.cz)^2);
                Iz     = Iz + Ws_r(ii)*obj.L_uav*((pi/2)*obj.r_uav^4);
            end

            Iy = Ix;
            Ix = Ix * obj.Rho(2);
            Iy = Iy * obj.Rho(2);
            Iz = Iz * obj.Rho(2);
            obj.M_r   = double( ...
                           [Ix 0 0 0 0 0; ...
                            0 Iy 0 0 0 0; ...
                            0 0 Iz 0 0 0;...
                            0 0 0 mass 0 0; ...
                            0 0 0 0 mass 0; ...
                            0 0 0 0 0 mass] ...
                            );

            % Compute Ms, Es, and Gs for a given Xs for each division of the link (script:MEG)
            Ix_p = (pi/4)*obj.r_arm^4;
            Iy_p = Ix_p;
            Iz_p = Ix_p + Iy_p;
            A_p  = pi * obj.r_arm^2;
            obj.Ms = obj.Rho(1) * diag([Ix_p, Iy_p, Iz_p, A_p, A_p, A_p]);
            obj.Es = diag([obj.E * Ix_p, obj.E*Iy_p, obj.Gsh * Iz_p, obj.Gsh * A_p, obj.Gsh * A_p, obj.E * A_p]);
            obj.Gs = obj.Eta*diag([3 * Ix_p, 3 * Iy_p, Iz_p, A_p, A_p, 3 * A_p]);

         end
    % ======================================================



    end


end