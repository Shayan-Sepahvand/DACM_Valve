% =========================================================================
% SYMBOLIC DERIVATION: Robot Constrained to a Sphere (3D Surface)
% =========================================================================
clc
clear all
close all

% 1. Define real symbolic variables to keep the math clean
syms x y z R real
syms roll pitch yaw real

% 2. Define the State Vectors (Eq 4)
chi = [x; y; z];             % The constrained position (3x1)
eta = [roll; pitch; yaw];    % The unconstrained orientation (3x1)

% 3. The Manifold (Eq 5)
% Equation of a sphere centered at origin with radius R
phi = x^2 + y^2 + z^2 - R^2; 

% 4. The Gradient & Constraint Jacobian (Eq 6 & 7)
% jacobian(phi, chi) takes the partial derivatives w.r.t [x, y, z]
% We manually divide by 2*R because the length of the gradient vector
% [2x, 2y, 2z] on the sphere is always exactly 2*R.
J = jacobian(phi, chi) / (2*R);

disp('--- Constraint Jacobian (J) ---');
disp(J); % Expected output: [ x/R, y/R, z/R ]

% 5. The Tangent Space / Null Space (S_t)
% This finds the basis vectors for the safe sliding directions.
% Because we are in 3D space with 1 constraint, this will output 
% a 3x2 matrix (two vectors that span the 2D tangent plane).
S_t = null(J);

disp('--- Tangent Space Basis (S_t) ---');
disp(S_t); 

% 6. The Orthogonal Projection Matrix (P)
% Formula: P = I - J^T * inv(J * J^T) * J
I = eye(3);
P_raw = I - J.' * inv(J * J.') * J;

% 7. The Mathematical Magic Trick (Simplification)
% MATLAB doesn't automatically know that x^2 + y^2 + z^2 = R^2 
% when doing algebraic simplification. We have to force it to substitute
% that rule so the projection matrix collapses elegantly, just like we 
% did on paper.
P_clean = simplify(subs(P_raw, x^2 + y^2 + z^2, R^2));

disp('--- Orthogonal Projection Matrix (P) ---');
disp(P_clean);


% ===========================================================

% =========================================================================
% NUMERICAL SIMULATION: 3D Velocity Projection on a Spherical Manifold
% =========================================================================
clear; clc; close all;

%% 1. Define the Environment and Robot State
R = 1.0; % Radius of the spherical wall

% Let's place the robot tip at a specific point on the sphere
% (Using spherical coordinates to guarantee it's exactly on the surface)
theta = 0; % 45 degrees
phi = 0;   % 45 degrees
x = R * sin(phi) * cos(theta);
y = R * sin(phi) * sin(theta);
z = R * cos(phi);

% The current constrained position (3x1 vector)
chi = [x; y; z];

%% 2. Calculate the Matrices at this specific point
% The Constraint Jacobian (1x3 Row Vector)
% Normalized by dividing by R so its length is exactly 1
J = [x/R, y/R, z/R]; 

% The Orthogonal Projection Matrix (3x3 Matrix)
% Formula: P = I - J^T * inv(J*J^T) * J
% Since J is normalized, J*J^T = 1, so the formula simplifies:
I = eye(3);
P = I - (J' * J);

%% 3. Apply the Safety Filter (The Projection)
% Let's simulate the user pushing a joystick directly "Left and Down".
% This is a DANGEROUS command because it points straight into the sphere.
chi_dot_cmd = [0; -1; -1]; % 3x1 column vector

% Run the command through our projection matrix filter
chi_dot_safe = P * chi_dot_cmd;

% Verify it mathematically (J * velocity must = 0)
constraint_check = J * chi_dot_safe;
disp(['Constraint Check (Should be 0): ', num2str(constraint_check)]);

%% 4. Visualize the Result in 3D
figure('Color', 'w', 'Name', 'Manifold Projection');
hold on; grid on; axis equal; view(135, 30);

% Draw the Manifold (Sphere)
[sx, sy, sz] = sphere(40);
surf(sx*R, sy*R, sz*R, 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'FaceColor', '#808080');

% Draw the Robot Tip
plot3(x, y, z, 'ko', 'MarkerSize', 8, 'MarkerFaceColor', 'k');

% Draw the Vectors (using quiver3)
scale = 0.5; % Make the arrows long enough to see

% Draw J (Normal Vector) - RED
quiver3(x, y, z, J(1), J(2), J(3), scale, 'r', 'LineWidth', 3, 'MaxHeadSize', 0.5);

% Draw the Dangerous Commanded Velocity - BLUE
quiver3(x, y, z, chi_dot_cmd(1), chi_dot_cmd(2), chi_dot_cmd(3), scale, 'b', 'LineWidth', 1.5, 'LineStyle', '--');

% Draw the Safe Projected Velocity - GREEN
quiver3(x, y, z, chi_dot_safe(1), chi_dot_safe(2), chi_dot_safe(3), scale, 'g', 'LineWidth', 3, 'MaxHeadSize', 0.5);

% Formatting
legend('Manifold (\phi = 0)', 'Robot Tip (\chi)', 'Jacobian (Normal)', 'Raw Command (\chi_{dot})', 'Safe Command (P * \chi_{dot})', 'Location', 'best');
xlabel('X'); ylabel('Y'); zlabel('Z');
title('Real-time Velocity Projection');