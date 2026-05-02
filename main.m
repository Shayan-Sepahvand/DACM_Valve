
clc
clear all
close all
%% ====================================================================
global ef_history ef_history2  iter 
qini = load("qin.mat");
qini = qini.qqd_opt(end,:);
iter = 0;
ei = {zeros(10,1)};
addpath("./utility/")
options = odeset('RelTol',1e-6,'AbsTol',1e-6);% default values'RelTol',1e-3,'AbsTol',1e-6
steptime = 1e-3;
tmax = 10;
qqd0 = [qini'; zeros(4,1)]; %for the first scenraio % (case 1)
u = zeros(10,1);


%% initialize the dualACM and instantiate the initial values. 
acm = dualACM();
cnt = controller();
dyn = dualACM_FD();
envs = env();
envs2 = env2();

%% ==========================================================================
[t, qqd_opt] = ode45(@(t,qqd) ode_d_adaptive(t, qqd, u, acm, cnt, dyn, envs, envs2), 0:steptime:tmax, qqd0, options);


%% ==========================================visualization

% 1. Create figure with exact IEEE single-column dimensions
% Position vector: [left, bottom, width, height]
fig = figure('Units', 'inches', 'Position', [1, 1, 3.5, 2.5]);

% 2. Data
t = linspace(0, tmax, numel(ef_history));

% 3. Plotting (1.5pt is generally best for IEEE readability)
plot(t, ef_history', 'r', 'LineWidth', 1.5)
hold on
plot(t, ef_history2', 'b', 'LineWidth', 1.5)

% 4. Labels (10pt matches standard IEEE body text)
ylabel('Force Error [N]', 'Interpreter', 'latex', 'FontSize', 12)
xlabel('Time [s]', 'Interpreter', 'latex', 'FontSize', 12);

% 5. Axes formatting (8pt or 9pt for ticks prevents overlapping)
ax = gca;
set(ax, 'FontSize', 12, 'TickLabelInterpreter', 'latex');

% 6. Legend (8pt is standard for IEEE legends)
legend( '$e_{f_a}$', '$e_{f_b}$', ...
       'Location', 'north', ...
       'NumColumns', 2, ...
       'Interpreter', 'latex', ...
       'FontSize', 12);

% 7. Final touches
grid on
box on

% Optional: Force Math Mode on Ticks for the true Computer Modern look
ax.XTickLabel = strcat('$', ax.XTickLabel, '$');
ax.YTickLabel = strcat('$', ax.YTickLabel, '$');