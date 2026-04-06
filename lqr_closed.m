%% =========================================================
%  FULL-CAR ACTIVE SUSPENSION SYSTEM
%  FILE 5: LQR Design and Closed-Loop Stability Verification
%
%  Computes optimal state-feedback gain K via LQR, forms
%  closed-loop matrix A_cl = A - Bu*K, verifies stability,
%  performs Lyapunov stability confirmation, and generates
%  IEEE-style comparison plots.
%
%  IMPORTANT:
%  Save this file as:
%      05_lqr_closed_loop.m
%  DO NOT save it as:
%      lqr.m
% =========================================================

clear; clc; close all;
load('suspension_params.mat');

fprintf('=======================================================\n');
fprintf('  LQR DESIGN AND CLOSED-LOOP STABILITY\n');
fprintf('=======================================================\n\n');

%% ── CHECK REQUIRED MATRICES ──────────────────────────────
if ~exist('A','var')
    error('Matrix A not found in suspension_params.mat');
end

if ~exist('Bu','var')
    error('Matrix Bu not found in suspension_params.mat');
end

n = size(A,1);
m = size(Bu,2);

fprintf('System order n = %d\n', n);
fprintf('Number of control inputs m = %d\n\n', m);

%% ── DEFINE LQR WEIGHT MATRICES ───────────────────────────
% State order:
% x = [z_s, dz_s, theta, dtheta, phi, dphi,
%      z_ufl, dz_ufl, z_ufr, dz_ufr,
%      z_url, dz_url, z_urr, dz_urr]^T

Q = diag([
    5e4, 5e2, ...   % z_s, z_s_dot
    2e4, 5e2, ...   % theta, theta_dot
    2e4, 5e2, ...   % phi, phi_dot
    5e3, 50, ...    % z_ufl, z_ufl_dot
    5e3, 50, ...    % z_ufr, z_ufr_dot
    5e3, 50, ...    % z_url, z_url_dot
    5e3, 50         % z_urr, z_urr_dot
]);

R = 1e-3 * eye(4);

fprintf('LQR weight matrices defined:\n');
fprintf('Q diagonal entries:\n');
disp(diag(Q)');

fprintf('R matrix:\n');
disp(R);

%% ── COMPUTE LQR GAIN ─────────────────────────────────────
% IMPORTANT:
% Use MATLAB built-in LQR function
[K, P_lqr, eig_cl_lqr] = lqr(A, Bu, Q, R);

fprintf('\n=======================================================\n');
fprintf('LQR GAIN COMPUTED SUCCESSFULLY\n');
fprintf('=======================================================\n');

fprintf('LQR gain matrix K [4x14]:\n');
disp(K);

fprintf('Riccati solution P positive definite? %s\n', ...
        string(all(eig(P_lqr) > 0)));

%% ── CLOSED-LOOP MATRIX ───────────────────────────────────
A_cl = A - Bu*K;
eig_ol = eig(A);
eig_cl = eig(A_cl);

%% ── CLOSED-LOOP EIGENVALUE CHECK ─────────────────────────
fprintf('\n=======================================================\n');
fprintf('CLOSED-LOOP EIGENVALUES\n');
fprintf('=======================================================\n');

fprintf('  %-5s   %-20s   %-12s   %-12s\n', ...
        'No.', 'Eigenvalue', 'Real Part', 'Imag Part');
fprintf('  %s\n', repmat('-',1,60));

for i = 1:length(eig_cl)
    eig_str = sprintf('%.4f%+.4fi', real(eig_cl(i)), imag(eig_cl(i)));
    fprintf('  %-5d   %-20s   %-12.4f   %-12.4f\n', ...
            i, eig_str, real(eig_cl(i)), imag(eig_cl(i)));
end

max_real_cl = max(real(eig_cl));

fprintf('\n=======================================================\n');
fprintf('CLOSED-LOOP STABILITY SUMMARY\n');
fprintf('=======================================================\n');
fprintf('Maximum real part of closed-loop poles: %.6f\n', max_real_cl);

if all(real(eig_cl) < 0)
    fprintf('RESULT: Closed-loop system is ASYMPTOTICALLY STABLE.\n');
    fprintf('        All poles lie in the open left-half plane.\n');
else
    fprintf('RESULT: Closed-loop system has unstable poles.\n');
end

%% ── LYAPUNOV STABILITY VERIFICATION ──────────────────────
fprintf('\n=======================================================\n');
fprintf('LYAPUNOV STABILITY VERIFICATION\n');
fprintf('=======================================================\n');

% Solve: A_cl'P + P*A_cl = -I
P_lyap = lyap(A_cl', eye(n));
eig_Ply = eig(P_lyap);

fprintf('Solving: A_cl^T P + P A_cl = -I\n');
fprintf('Minimum eigenvalue of P : %.6e\n', min(real(eig_Ply)));
fprintf('Maximum eigenvalue of P : %.6e\n', max(real(eig_Ply)));

if all(real(eig_Ply) > 0)
    fprintf('RESULT: P is positive definite -> Lyapunov confirms stability.\n');
else
    fprintf('RESULT: P is not positive definite -> Lyapunov stability not confirmed.\n');
end

%% ── CLOSED-LOOP MODAL ANALYSIS ───────────────────────────
fprintf('\n=======================================================\n');
fprintf('CLOSED-LOOP MODAL ANALYSIS\n');
fprintf('=======================================================\n');

fprintf('  %-5s   %-14s   %-14s   %-10s\n', ...
        'Mode', 'wn [rad/s]', 'fn [Hz]', 'zeta');
fprintf('  %s\n', repmat('-',1,55));

mode_idx = 1;
visited = false(size(eig_cl));

for i = 1:length(eig_cl)
    if visited(i), continue; end

    if abs(imag(eig_cl(i))) > 1e-6
        wn   = abs(eig_cl(i));
        fn   = wn / (2*pi);
        zeta = -real(eig_cl(i)) / wn;

        fprintf('  %-5d   %-14.4f   %-14.4f   %-10.4f\n', ...
                mode_idx, wn, fn, zeta);

        for j = i+1:length(eig_cl)
            if abs(eig_cl(j) - conj(eig_cl(i))) < 1e-6
                visited(j) = true;
                break;
            end
        end
        mode_idx = mode_idx + 1;
    end

    visited(i) = true;
end

%% =========================================================
%  FIGURE 1: OPEN-LOOP VS CLOSED-LOOP POLE COMPARISON
% =========================================================
figure('Color','w','Position',[100 100 900 650]);
hold on; grid on; box on;

scatter(real(eig_ol), imag(eig_ol), 140, ...
    'x', 'LineWidth', 2.2, 'MarkerEdgeColor', [0.85 0.1 0.1], ...
    'DisplayName', 'Open-Loop Poles');

scatter(real(eig_cl), imag(eig_cl), 120, ...
    'o', 'LineWidth', 2.2, 'MarkerEdgeColor', [0.1 0.3 0.85], ...
    'MarkerFaceColor', 'none', ...
    'DisplayName', 'Closed-Loop Poles (LQR)');

xline(0,'k--','LineWidth',1.5);
yline(0,'k-','LineWidth',1.2);

xlabel('Real Axis','FontSize',14,'FontWeight','bold');
ylabel('Imaginary Axis','FontSize',14,'FontWeight','bold');
title('Open-Loop vs Closed-Loop Pole Locations', ...
      'FontSize',15,'FontWeight','bold');

legend('Location','best');
set(gca,'FontSize',12,'LineWidth',1.2);

xlim([min([real(eig_ol); real(eig_cl)])-2, 2]);
ylim([min([imag(eig_ol); imag(eig_cl)])-10, max([imag(eig_ol); imag(eig_cl)])+10]);

exportgraphics(gcf, 'lqr_pole_comparison.png', 'Resolution', 300);

%% =========================================================
%  FIGURE 2: REAL PART SHIFT OF POLES
% =========================================================
figure('Color','w','Position',[120 120 850 550]);
hold on; grid on; box on;

plot(1:n, sort(real(eig_ol),'descend'), 'rx--', 'LineWidth', 2, ...
     'MarkerSize', 8, 'DisplayName', 'Open-Loop');
plot(1:n, sort(real(eig_cl),'descend'), 'bo--', 'LineWidth', 2, ...
     'MarkerSize', 8, 'DisplayName', 'Closed-Loop');

xlabel('Pole Index','FontSize',13,'FontWeight','bold');
ylabel('Real Part of Pole','FontSize',13,'FontWeight','bold');
title('Shift in Pole Real Parts Due to LQR Control', ...
      'FontSize',15,'FontWeight','bold');

legend('Location','best');
set(gca,'FontSize',12,'LineWidth',1.2);

exportgraphics(gcf, 'lqr_real_part_shift.png', 'Resolution', 300);

%% =========================================================
%  FIGURE 3: CLOSED-LOOP DAMPING RATIOS
% =========================================================
zeta_vals = [];
freq_vals = [];

for i = 1:length(eig_cl)
    if imag(eig_cl(i)) > 1e-6
        wn = abs(eig_cl(i));
        zeta = -real(eig_cl(i))/wn;
        freq = wn/(2*pi);

        zeta_vals(end+1) = zeta;
        freq_vals(end+1) = freq;
    end
end

figure('Color','w','Position',[140 130 850 550]);
yyaxis left
stem(1:length(freq_vals), freq_vals, 'filled', 'LineWidth', 2);
ylabel('Natural Frequency [Hz]', 'FontSize', 13, 'FontWeight','bold');

yyaxis right
plot(1:length(zeta_vals), zeta_vals, 'o--', 'LineWidth', 2, 'MarkerSize', 8);
ylabel('Damping Ratio \zeta', 'FontSize', 13, 'FontWeight','bold');

xlabel('Closed-Loop Mode Number', 'FontSize', 13, 'FontWeight','bold');
title('Closed-Loop Modal Properties After LQR Control', ...
      'FontSize',15,'FontWeight','bold');

grid on; box on;
set(gca,'FontSize',12,'LineWidth',1.2);

exportgraphics(gcf, 'lqr_modal_properties.png', 'Resolution', 300);

%% ── SAVE RESULTS ─────────────────────────────────────────
save('suspension_params.mat', '-append', ...
     'K', 'A_cl', 'eig_cl', 'P_lqr', 'P_lyap');

fprintf('\n=======================================================\n');
fprintf('LQR DESIGN AND CLOSED-LOOP ANALYSIS COMPLETED\n');
fprintf('Figures saved:\n');
fprintf('  1. lqr_pole_comparison.png\n');
fprintf('  2. lqr_real_part_shift.png\n');
fprintf('  3. lqr_modal_properties.png\n');
fprintf('=======================================================\n');