%% =========================================================
%  FULL-CAR ACTIVE SUSPENSION SYSTEM
%  FILE 2: Open-Loop Stability Analysis (IEEE CLEAN VERSION)
% =========================================================

clear; clc; close all;
load('suspension_params.mat');

fprintf('=======================================================\n');
fprintf('  OPEN-LOOP STABILITY ANALYSIS\n');
fprintf('=======================================================\n\n');

%% ── CHECK MATRIX A ───────────────────────────────────────
if ~exist('A','var')
    error('Matrix A not found in suspension_params.mat');
end

n = size(A,1);
eig_A = eig(A);

%% ── PRINT EIGENVALUES CLEANLY ────────────────────────────
fprintf('Open-Loop Eigenvalues of A:\n');
fprintf('  %-5s   %-20s   %-12s   %-12s\n', ...
        'No.', 'Eigenvalue', 'Real Part', 'Imag Part');
fprintf('  %s\n', repmat('-',1,60));

for i = 1:n
    eig_str = sprintf('%.4f%+.4fi', real(eig_A(i)), imag(eig_A(i)));
    fprintf('  %-5d   %-20s   %-12.4f   %-12.4f\n', ...
            i, eig_str, real(eig_A(i)), imag(eig_A(i)));
end

%% ── STABILITY SUMMARY ────────────────────────────────────
max_real = max(real(eig_A));

fprintf('\n=======================================================\n');
fprintf('STABILITY SUMMARY\n');
fprintf('=======================================================\n');
fprintf('Maximum real part of eigenvalues: %.6f\n', max_real);

if all(real(eig_A) < 0)
    fprintf('RESULT: Open-loop system is ASYMPTOTICALLY STABLE.\n');
elseif all(real(eig_A) <= 0)
    fprintf('RESULT: Open-loop system is MARGINALLY STABLE.\n');
else
    fprintf('RESULT: Open-loop system is UNSTABLE.\n');
end

%% ── GROUP CONJUGATE MODES ────────────────────────────────
visited = false(n,1);
modes = {};
mode_count = 0;

for i = 1:n
    if visited(i), continue; end
    
    if abs(imag(eig_A(i))) > 1e-6
        for j = i+1:n
            if abs(eig_A(j) - conj(eig_A(i))) < 1e-6
                mode_count = mode_count + 1;
                modes{mode_count} = [eig_A(i), eig_A(j)];
                visited(j) = true;
                break;
            end
        end
    else
        mode_count = mode_count + 1;
        modes{mode_count} = eig_A(i);
    end
    
    visited(i) = true;
end

%% ── MODAL ANALYSIS ───────────────────────────────────────
fprintf('\n=======================================================\n');
fprintf('MODAL ANALYSIS\n');
fprintf('=======================================================\n');
fprintf('  %-5s   %-14s   %-14s   %-10s\n', ...
        'Mode', 'wn [rad/s]', 'fn [Hz]', 'zeta');
fprintf('  %s\n', repmat('-',1,55));

for k = 1:length(modes)
    pole = modes{k}(1);
    if abs(imag(pole)) > 1e-6
        wn   = abs(pole);
        fn   = wn/(2*pi);
        zeta = -real(pole)/wn;
        fprintf('  %-5d   %-14.4f   %-14.4f   %-10.4f\n', ...
                k, wn, fn, zeta);
    end
end

%% =========================================================
%  FIGURE 1: FULL POLE MAP (CLEAN IEEE STYLE)
% =========================================================
figure('Color','w','Position',[100 100 900 650]);
hold on; grid on; box on;

markers = {'o','s','d','^','v','>','<'};
colors  = lines(length(modes));

legend_entries = {};

for k = 1:length(modes)
    poles = modes{k};
    
    if length(poles) == 2
        % Conjugate pair
        scatter(real(poles(1)), imag(poles(1)), 140, ...
            markers{k}, 'LineWidth', 2.2, ...
            'MarkerEdgeColor', colors(k,:), ...
            'MarkerFaceColor', 'none');
        
        scatter(real(poles(2)), imag(poles(2)), 140, ...
            markers{k}, 'LineWidth', 2.2, ...
            'MarkerEdgeColor', colors(k,:), ...
            'MarkerFaceColor', 'none');
        
        legend_entries{end+1} = sprintf('Mode %d', k);
    else
        scatter(real(poles), imag(poles), 160, ...
            'x', 'LineWidth', 2.2, 'MarkerEdgeColor', 'k');
        legend_entries{end+1} = sprintf('Real Pole %d', k);
    end
end

xline(0,'k--','LineWidth',1.5);
yline(0,'k-','LineWidth',1.2);

xlabel('Real Axis','FontSize',14,'FontWeight','bold');
ylabel('Imaginary Axis','FontSize',14,'FontWeight','bold');
title('Open-Loop Pole Locations of the 7-DOF Full-Car Suspension System', ...
      'FontSize',15,'FontWeight','bold');

set(gca,'FontSize',12,'LineWidth',1.2);

xlim([min(real(eig_A))-2, max(real(eig_A))+2]);
ylim([min(imag(eig_A))-8, max(imag(eig_A))+8]);

legend(legend_entries, 'Location', 'eastoutside', 'FontSize', 10);

% Save figure
exportgraphics(gcf, 'open_loop_poles_full.png', 'Resolution', 300);

%% =========================================================
%  FIGURE 2: ZOOMED LOW-FREQUENCY MODES (ONLY IMPORTANT LABELS)
% =========================================================
figure('Color','w','Position',[150 120 850 600]);
hold on; grid on; box on;

zoom_modes = [];
for k = 1:length(modes)
    pole = modes{k}(1);
    if abs(imag(pole)) < 15
        zoom_modes = [zoom_modes, k];
    end
end

for idx = 1:length(zoom_modes)
    k = zoom_modes(idx);
    poles = modes{k};
    
    if length(poles) == 2
        scatter(real(poles(1)), imag(poles(1)), 160, ...
            markers{k}, 'LineWidth', 2.5, ...
            'MarkerEdgeColor', colors(k,:), ...
            'MarkerFaceColor', 'none');
        
        scatter(real(poles(2)), imag(poles(2)), 160, ...
            markers{k}, 'LineWidth', 2.5, ...
            'MarkerEdgeColor', colors(k,:), ...
            'MarkerFaceColor', 'none');
        
        % label only upper pole
        upper_pole = poles(imag(poles) > 0);
        if ~isempty(upper_pole)
            text(real(upper_pole)+0.35, imag(upper_pole)+0.6, ...
                 sprintf('Mode %d', k), ...
                 'FontSize', 11, ...
                 'FontWeight', 'bold', ...
                 'Color', colors(k,:));
        end
    end
end

xline(0,'k--','LineWidth',1.5);
yline(0,'k-','LineWidth',1.2);

xlabel('Real Axis','FontSize',14,'FontWeight','bold');
ylabel('Imaginary Axis','FontSize',14,'FontWeight','bold');
title('Zoomed View of Low-Frequency Open-Loop Modes', ...
      'FontSize',15,'FontWeight','bold');

set(gca,'FontSize',12,'LineWidth',1.2);

xlim([-4.5 0.5]);
ylim([-10 10]);

exportgraphics(gcf, 'open_loop_poles_zoomed.png', 'Resolution', 300);

%% =========================================================
%  FIGURE 3: DAMPING RATIO PLOT (BONUS FOR REPORT)
% =========================================================
figure('Color','w','Position',[180 130 850 550]);
hold on; grid on; box on;

mode_num = [];
freq_hz  = [];
zeta_val = [];

for k = 1:length(modes)
    pole = modes{k}(1);
    if abs(imag(pole)) > 1e-6
        wn   = abs(pole);
        fn   = wn/(2*pi);
        zeta = -real(pole)/wn;
        
        mode_num(end+1) = k;
        freq_hz(end+1)  = fn;
        zeta_val(end+1) = zeta;
    end
end

yyaxis left
stem(mode_num, freq_hz, 'filled', 'LineWidth', 2);
ylabel('Natural Frequency [Hz]', 'FontSize', 13, 'FontWeight','bold');

yyaxis right
plot(mode_num, zeta_val, 'o--', 'LineWidth', 2, 'MarkerSize', 8);
ylabel('Damping Ratio \zeta', 'FontSize', 13, 'FontWeight','bold');

xlabel('Mode Number', 'FontSize', 13, 'FontWeight','bold');
title('Modal Properties of Open-Loop Suspension System', ...
      'FontSize',15,'FontWeight','bold');

set(gca,'FontSize',12,'LineWidth',1.2);

exportgraphics(gcf, 'open_loop_modal_properties.png', 'Resolution', 300);

%% ── SAVE RESULTS ─────────────────────────────────────────
save('suspension_params.mat', '-append', 'eig_A', 'modes');

fprintf('\n=======================================================\n');
fprintf('OPEN-LOOP STABILITY ANALYSIS COMPLETED SUCCESSFULLY\n');
fprintf('Figures saved:\n');
fprintf('  1. open_loop_poles_full.png\n');
fprintf('  2. open_loop_poles_zoomed.png\n');
fprintf('  3. open_loop_modal_properties.png\n');
fprintf('=======================================================\n');