%% =========================================================
%  FULL-CAR ACTIVE SUSPENSION SYSTEM
%  FILE 4: Observability Analysis (FINAL CLEAN VERSION)
%
%  Tests whether the pair (A, C) is observable using:
%    1) Kalman observability matrix rank
%    2) SVD / conditioning analysis
%    3) PBH test
%    4) Observability Gramian
%
%  NOTE:
%  For large-scale suspension systems, the observability
%  matrix may be numerically ill-conditioned even if the
%  system is theoretically observable.
% =========================================================

clear; clc; close all;
load('suspension_params.mat');

fprintf('=======================================================\n');
fprintf('  OBSERVABILITY ANALYSIS\n');
fprintf('=======================================================\n\n');

%% ── BASIC CHECKS ─────────────────────────────────────────
if ~exist('A','var')
    error('Matrix A not found in suspension_params.mat');
end

if ~exist('C','var')
    error('Output matrix C not found in suspension_params.mat');
end

n = size(A,1);
p = size(C,1);

fprintf('System order n = %d\n', n);
fprintf('Number of measured outputs p = %d\n\n', p);

%% ── BUILD OBSERVABILITY MATRIX ───────────────────────────
Ob = obsv(A, C);

fprintf('Observability matrix Ob:\n');
fprintf('  Expected size : %d x %d\n', n*p, n);
fprintf('  Actual size   : %d x %d\n', size(Ob,1), size(Ob,2));

%% ── RANK TEST (RAW + TOLERANCE BASED) ───────────────────
rk_Ob_default = rank(Ob);

sv = svd(Ob);
tol = max(size(Ob)) * eps(max(sv));
rk_Ob_tol = sum(sv > tol);

fprintf('\n=======================================================\n');
fprintf('RANK TEST\n');
fprintf('=======================================================\n');
fprintf('rank(Ob) using MATLAB default tolerance : %d\n', rk_Ob_default);
fprintf('rank(Ob) using explicit SVD tolerance   : %d\n', rk_Ob_tol);
fprintf('Required rank n                         : %d\n', n);

%% ── NUMERICAL CONDITIONING ───────────────────────────────
cond_Ob = cond(Ob);

fprintf('\n=======================================================\n');
fprintf('NUMERICAL CONDITIONING\n');
fprintf('=======================================================\n');
fprintf('Condition number of Ob : %.4e\n', cond_Ob);

if cond_Ob > 1e12
    fprintf('WARNING: Ob is highly ill-conditioned.\n');
    fprintf('         Direct rank(Ob) may under-estimate observability.\n');
    fprintf('         PBH and Gramian tests are more reliable here.\n');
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
        'Mode', 'Eigenvalue', 'PBH rank', 'Observable?');
fprintf('  %s\n', repmat('-',1,60));

eig_A = eig(A);
all_obs = true;
pbh_ranks = zeros(n,1);

for i = 1:n
    lam = eig_A(i);
    PBH_mat = [A - lam*eye(n); C];
    rk_pbh = rank(PBH_mat);
    pbh_ranks(i) = rk_pbh;
    is_obs = (rk_pbh == n);

    if ~is_obs
        all_obs = false;
    end

    fprintf('  %-5d   %-22s   %-10d   %-12s\n', ...
            i, ...
            sprintf('%.4f%+.4fi', real(lam), imag(lam)), ...
            rk_pbh, ...
            char(string(is_obs)));
end

if all_obs
    fprintf('\nPBH RESULT: Every mode is individually observable.\n');
else
    fprintf('\nPBH RESULT: One or more modes are NOT observable.\n');
end

%% ── OBSERVABILITY GRAMIAN ────────────────────────────────
fprintf('\n=======================================================\n');
fprintf('OBSERVABILITY GRAMIAN ANALYSIS\n');
fprintf('=======================================================\n');

gramian_success = false;

try
    % For stable A: A'Wo + WoA = -C'C
    Wo = lyap(A', C'*C);
    eig_Wo = eig(Wo);

    fprintf('Minimum eigenvalue of Wo : %.4e\n', min(real(eig_Wo)));
    fprintf('Maximum eigenvalue of Wo : %.4e\n', max(real(eig_Wo)));

    if all(real(eig_Wo) > 0)
        fprintf('Wo is positive definite -> system is observable.\n');
    else
        fprintf('Wo is NOT positive definite -> possible loss of observability.\n');
    end

    gramian_success = true;

catch ME
    fprintf('Gramian computation failed: %s\n', ME.message);
    fprintf('(This can happen if A is not sufficiently stable numerically.)\n');
end

%% ── FINAL INTERPRETATION ─────────────────────────────────
fprintf('\n=======================================================\n');
fprintf('FINAL OBSERVABILITY INTERPRETATION\n');
fprintf('=======================================================\n');

if all_obs
    fprintf(['PBH RESULT: All modes are individually observable.\n' ...
             'Therefore, the system is THEORETICALLY OBSERVABLE.\n']);
else
    fprintf(['PBH RESULT: One or more modes are unobservable.\n' ...
             'Therefore, the system is NOT fully observable.\n']);
end

if rk_Ob_default < n && all_obs
    fprintf('\nIMPORTANT NOTE:\n');
    fprintf(['Although rank(Ob) < n numerically, the PBH test confirms\n' ...
             'that the system is observable in theory.\n' ...
             'The discrepancy is caused by severe ill-conditioning and\n' ...
             'poor numerical scaling of the observability matrix.\n']);
elseif rk_Ob_default == n && all_obs
    fprintf('\nThe Kalman rank test and PBH test are consistent.\n');
end

if gramian_success
    if all(real(eig_Wo) > 0)
        fprintf('The positive definite observability Gramian further confirms observability.\n');
    end
end

%% =========================================================
%  IEEE-QUALITY FIGURE 1: SINGULAR VALUES OF Ob
% =========================================================
figure('Color','w','Position',[100 100 850 550]);
semilogy(1:length(sv), sv, 'o-', 'LineWidth', 2, 'MarkerSize', 7);
grid on; box on;

xlabel('Singular Value Index', 'FontSize', 13, 'FontWeight', 'bold');
ylabel('Singular Value (log scale)', 'FontSize', 13, 'FontWeight', 'bold');
title('Singular Values of the Observability Matrix $O_b$', ...
      'Interpreter','latex', 'FontSize', 15, 'FontWeight', 'bold');

set(gca, 'FontSize', 12, 'LineWidth', 1.2);

exportgraphics(gcf, 'observability_singular_values.png', 'Resolution', 300);

%% =========================================================
%  IEEE-QUALITY FIGURE 2: LOG SINGULAR VALUE SPREAD
% =========================================================
figure('Color','w','Position',[130 120 850 550]);
bar(log10(sv), 'FaceColor', [0.3 0.7 0.4], 'EdgeColor', 'k', 'LineWidth', 1.2);
grid on; box on;

xlabel('Singular Value Index', 'FontSize', 13, 'FontWeight', 'bold');
ylabel('$\log_{10}(\sigma_i)$', 'Interpreter','latex', ...
       'FontSize', 13, 'FontWeight', 'bold');
title('Logarithmic Spread of Singular Values of $O_b$', ...
      'Interpreter','latex', 'FontSize', 15, 'FontWeight', 'bold');

set(gca, 'FontSize', 12, 'LineWidth', 1.2);

exportgraphics(gcf, 'observability_log_singular_values.png', 'Resolution', 300);

%% =========================================================
%  IEEE-QUALITY FIGURE 3: PBH RANK CHECK
% =========================================================
figure('Color','w','Position',[150 130 850 550]);
bar(1:n, pbh_ranks, 'FaceColor', [0.85 0.33 0.10], ...
    'EdgeColor', 'k', 'LineWidth', 1.2);
hold on;
yline(n, 'k--', 'LineWidth', 2);

grid on; box on;
xlabel('Eigenvalue / Mode Number', 'FontSize', 13, 'FontWeight', 'bold');
ylabel('PBH Rank', 'FontSize', 13, 'FontWeight', 'bold');
title('PBH Observability Rank Test for Each Mode', ...
      'FontSize', 15, 'FontWeight', 'bold');

set(gca, 'FontSize', 12, 'LineWidth', 1.2);

exportgraphics(gcf, 'observability_pbh_rank.png', 'Resolution', 300);

%% =========================================================
%  IEEE-QUALITY FIGURE 4: OBSERVABILITY GRAMIAN EIGENVALUES
% =========================================================
if gramian_success
    figure('Color','w','Position',[180 140 850 550]);
    stem(1:length(eig_Wo), sort(real(eig_Wo),'descend'), 'filled', 'LineWidth', 2);
    grid on; box on;

    xlabel('Eigenvalue Index', 'FontSize', 13, 'FontWeight', 'bold');
    ylabel('Eigenvalue of $W_o$', 'Interpreter','latex', ...
           'FontSize', 13, 'FontWeight', 'bold');
    title('Eigenvalues of the Observability Gramian $W_o$', ...
          'Interpreter','latex', 'FontSize', 15, 'FontWeight', 'bold');

    set(gca, 'FontSize', 12, 'LineWidth', 1.2);

    exportgraphics(gcf, 'observability_gramian_eigenvalues.png', 'Resolution', 300);
end

%% ── SAVE RESULTS ─────────────────────────────────────────
rk_Ob = rk_Ob_default;   % compatibility

save('suspension_params.mat', '-append', ...
     'Ob', 'rk_Ob', 'rk_Ob_default', 'rk_Ob_tol', ...
     'cond_Ob', 'sv', 'eig_A', 'pbh_ranks');

if gramian_success
    save('suspension_params.mat', '-append', 'Wo', 'eig_Wo');
end

fprintf('\n=======================================================\n');
fprintf('OBSERVABILITY ANALYSIS COMPLETED SUCCESSFULLY\n');
fprintf('Figures saved:\n');
fprintf('  1. observability_singular_values.png\n');
fprintf('  2. observability_log_singular_values.png\n');
fprintf('  3. observability_pbh_rank.png\n');
if gramian_success
    fprintf('  4. observability_gramian_eigenvalues.png\n');
end
fprintf('=======================================================\n');