%% =========================================================
%  FULL-CAR ACTIVE SUSPENSION SYSTEM
%  FILE 3: Controllability Analysis (FINAL CLEAN VERSION)
%
%  Tests whether the pair (A, Bu) is controllable using:
%    1) Kalman rank condition
%    2) SVD / conditioning analysis
%    3) PBH test
%
%  NOTE:
%  For large-scale suspension systems, the controllability
%  matrix may be numerically ill-conditioned even if the
%  system is theoretically controllable.
% =========================================================

clear; clc; close all;
load('suspension_params.mat');

fprintf('=======================================================\n');
fprintf('  CONTROLLABILITY ANALYSIS\n');
fprintf('=======================================================\n\n');

%% ── BASIC CHECKS ─────────────────────────────────────────
if ~exist('A','var')
    error('Matrix A not found in suspension_params.mat');
end

if ~exist('Bu','var')
    error('Control input matrix Bu not found in suspension_params.mat');
end

n = size(A,1);
m = size(Bu,2);

fprintf('System order n = %d\n', n);
fprintf('Number of control inputs m = %d\n\n', m);

%% ── BUILD CONTROLLABILITY MATRIX ─────────────────────────
Co = ctrb(A, Bu);

fprintf('Controllability matrix Co:\n');
fprintf('  Expected size : %d x %d\n', n, n*m);
fprintf('  Actual size   : %d x %d\n', size(Co,1), size(Co,2));

%% ── RANK TEST (RAW + TOLERANCE BASED) ───────────────────
rk_Co_default = rank(Co);

% More explicit tolerance
sv = svd(Co);
tol = max(size(Co)) * eps(max(sv));
rk_Co_tol = sum(sv > tol);

fprintf('\n=======================================================\n');
fprintf('RANK TEST\n');
fprintf('=======================================================\n');
fprintf('rank(Co) using MATLAB default tolerance : %d\n', rk_Co_default);
fprintf('rank(Co) using explicit SVD tolerance   : %d\n', rk_Co_tol);
fprintf('Required rank n                         : %d\n', n);

%% ── NUMERICAL CONDITIONING ───────────────────────────────
cond_Co = cond(Co);

fprintf('\n=======================================================\n');
fprintf('NUMERICAL CONDITIONING\n');
fprintf('=======================================================\n');
fprintf('Condition number of Co : %.4e\n', cond_Co);

if cond_Co > 1e12
    fprintf('WARNING: Co is highly ill-conditioned.\n');
    fprintf('         Direct rank(Co) may under-estimate controllability.\n');
    fprintf('         PBH test is more reliable in this case.\n');
else
    fprintf('Conditioning is acceptable for numerical computations.\n');
end

%% ── SINGULAR VALUE ANALYSIS ──────────────────────────────
fprintf('\n=======================================================\n');
fprintf('SINGULAR VALUE ANALYSIS\n');
fprintf('=======================================================\n');

fprintf('Largest  singular values: ');
fprintf('%.4e  ', sv(1:min(5,end)));
fprintf('\n');

fprintf('Smallest singular values: ');
fprintf('%.4e  ', sv(max(1,end-4):end));
fprintf('\n');

fprintf('sv_max / sv_min = %.4e\n', sv(1)/sv(end));

%% ── PBH TEST ─────────────────────────────────────────────
fprintf('\n=======================================================\n');
fprintf('PBH TEST (Per Eigenvalue)\n');
fprintf('=======================================================\n');
fprintf('  %-5s   %-22s   %-10s   %-12s\n', ...
        'Mode', 'Eigenvalue', 'PBH rank', 'Controllable?');
fprintf('  %s\n', repmat('-',1,60));

eig_A = eig(A);
all_ctrl = true;

for i = 1:n
    lam = eig_A(i);
    PBH_mat = [A - lam*eye(n), Bu];
    rk_pbh = rank(PBH_mat);
    is_ctrl = (rk_pbh == n);

    if ~is_ctrl
        all_ctrl = false;
    end

    fprintf('  %-5d   %-22s   %-10d   %-12s\n', ...
            i, ...
            sprintf('%.4f%+.4fi', real(lam), imag(lam)), ...
            rk_pbh, ...
            char(string(is_ctrl)));
end

%% ── FINAL INTERPRETATION ─────────────────────────────────
fprintf('\n=======================================================\n');
fprintf('FINAL CONTROLLABILITY INTERPRETATION\n');
fprintf('=======================================================\n');

if all_ctrl
    fprintf(['PBH RESULT: All modes are individually controllable.\n' ...
             'Therefore, the system is THEORETICALLY CONTROLLABLE.\n']);
else
    fprintf(['PBH RESULT: One or more modes are uncontrollable.\n' ...
             'Therefore, the system is NOT fully controllable.\n']);
end

if rk_Co_default < n && all_ctrl
    fprintf('\nIMPORTANT NOTE:\n');
    fprintf(['Although rank(Co) < n numerically, the PBH test confirms\n' ...
             'that the system is controllable in theory.\n' ...
             'The discrepancy is caused by severe ill-conditioning and\n' ...
             'poor numerical scaling of the controllability matrix.\n']);
elseif rk_Co_default == n && all_ctrl
    fprintf('\nThe Kalman rank test and PBH test are consistent.\n');
end

%% =========================================================
%  IEEE-QUALITY FIGURE 1: SINGULAR VALUES OF Co
% =========================================================
figure('Color','w','Position',[100 100 850 550]);
semilogy(1:length(sv), sv, 'o-', 'LineWidth', 2, 'MarkerSize', 7);
grid on; box on;

xlabel('Singular Value Index', 'FontSize', 13, 'FontWeight', 'bold');
ylabel('Singular Value (log scale)', 'FontSize', 13, 'FontWeight', 'bold');
title('Singular Values of the Controllability Matrix $C_o$', ...
      'Interpreter','latex', 'FontSize', 15, 'FontWeight', 'bold');

set(gca, 'FontSize', 12, 'LineWidth', 1.2);

exportgraphics(gcf, 'controllability_singular_values.png', 'Resolution', 300);

%% =========================================================
%  IEEE-QUALITY FIGURE 2: NORMALIZED SINGULAR VALUES
% =========================================================
figure('Color','w','Position',[130 120 850 550]);
bar(log10(sv), 'FaceColor', [0.2 0.5 0.8], 'EdgeColor', 'k', 'LineWidth', 1.2);
grid on; box on;

xlabel('Singular Value Index', 'FontSize', 13, 'FontWeight', 'bold');
ylabel('$\log_{10}(\sigma_i)$', 'Interpreter','latex', ...
       'FontSize', 13, 'FontWeight', 'bold');
title('Logarithmic Spread of Singular Values of $C_o$', ...
      'Interpreter','latex', 'FontSize', 15, 'FontWeight', 'bold');

set(gca, 'FontSize', 12, 'LineWidth', 1.2);

exportgraphics(gcf, 'controllability_log_singular_values.png', 'Resolution', 300);

%% =========================================================
%  IEEE-QUALITY FIGURE 3: PBH RANK CHECK
% =========================================================
pbh_ranks = zeros(n,1);
for i = 1:n
    lam = eig_A(i);
    PBH_mat = [A - lam*eye(n), Bu];
    pbh_ranks(i) = rank(PBH_mat);
end

figure('Color','w','Position',[150 130 850 550]);
bar(1:n, pbh_ranks, 'FaceColor', [0.85 0.33 0.10], ...
    'EdgeColor', 'k', 'LineWidth', 1.2);
hold on;
yline(n, 'k--', 'LineWidth', 2);

grid on; box on;
xlabel('Eigenvalue / Mode Number', 'FontSize', 13, 'FontWeight', 'bold');
ylabel('PBH Rank', 'FontSize', 13, 'FontWeight', 'bold');
title('PBH Rank Test for Each Mode', 'FontSize', 15, 'FontWeight', 'bold');

set(gca, 'FontSize', 12, 'LineWidth', 1.2);

exportgraphics(gcf, 'controllability_pbh_rank.png', 'Resolution', 300);

%% ── SAVE RESULTS ─────────────────────────────────────────
rk_Co = rk_Co_default;   % keep compatibility with later scripts

save('suspension_params.mat', '-append', ...
     'Co', 'rk_Co', 'rk_Co_default', 'rk_Co_tol', ...
     'cond_Co', 'sv', 'eig_A', 'pbh_ranks');

fprintf('\n=======================================================\n');
fprintf('CONTROLLABILITY ANALYSIS COMPLETED SUCCESSFULLY\n');
fprintf('Figures saved:\n');
fprintf('  1. controllability_singular_values.png\n');
fprintf('  2. controllability_log_singular_values.png\n');
fprintf('  3. controllability_pbh_rank.png\n');
fprintf('=======================================================\n');