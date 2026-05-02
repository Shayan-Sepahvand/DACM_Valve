clc; close all; clear;



% =============================================== get the first figure and make the second figures size as the same



% --- Assume fig1 and fig2 already exist ---
fig1 = openfig("9e.fig"); % first figure
fig2 = openfig("6b.fig"); % second figure

% --- Copy figure size ---
pos1 = get(fig1, 'Position');          % [left bottom width height]
paperPos1 = get(fig1, 'PaperPosition');

set(fig2, 'Position', pos1);
set(fig2, 'PaperPosition', paperPos1);

% --- Copy axes properties ---
ax1 = findall(fig1, 'Type', 'axes');  % get axes from fig1
ax2 = findall(fig2, 'Type', 'axes');  % get axes from fig2

for k = 1:min(length(ax1), length(ax2))
    % Copy normalized position
    set(ax2(k), 'Position', get(ax1(k), 'Position'));
    
    % Copy limits
    % set(ax2(k), 'XLim', get(ax1(k), 'XLim'));
    % set(ax2(k), 'YLim', get(ax1(k), 'YLim'));
    % set(ax2(k), 'ZLim', get(ax1(k), 'ZLim'));
    
    % Copy labels
    set(get(ax2(k), 'XLabel'), 'String', get(get(ax1(k), 'XLabel'), 'String'));
    % set(get(ax2(k), 'YLabel'), 'String', get(get(ax1(k), 'YLabel'), 'String'));
    % set(get(ax2(k), 'ZLabel'), 'String', get(get(ax1(k), 'ZLabel'), 'String'));
    
    % Copy font size, tick length, and other formatting
    set(ax2(k), 'FontSize', get(ax1(k), 'FontSize'));
    set(ax2(k), 'TickLength', get(ax1(k), 'TickLength'));
    set(ax2(k), 'LineWidth', get(ax1(k), 'LineWidth'));
end