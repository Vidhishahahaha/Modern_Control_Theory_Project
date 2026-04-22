%% =========================================================
%  FULL-CAR ACTIVE SUSPENSION SYSTEM
%  FILE 7: OPTIMALLY TUNED LUENBERGER OBSERVER DESIGN
%
%  This script:
%   1) Designs a full-order observer for the 7-DOF full-car model
%   2) Tunes observer poles automatically instead of using fixed 3x rule
%   3) Selects the best observer using RMS-based performance cost
%   4) Builds the 28-state augmented closed-loop system
%   5) Verifies separation principle and stability
%   6) Simulates all four disturbance scenarios
%   7) Compares observer-based control vs full-state LQR
%   8) Plots FULL outputs and FULL estimation errors for ALL scenarios
%   9) Automatically saves all figures for LaTeX report
%
%  Requires:
%    suspension_params.mat
%    (must contain A, Bu, Bw, C, K, n)
% =========================================================

clear; clc; close all;
load('suspension_params.mat');

%% =========================================================
%  CREATE FOLDER FOR LATEX FIGURES
% =========================================================
figFolder = 'latex_figures';
if ~exist(figFolder, 'dir')
    mkdir(figFolder);
end

fprintf('=======================================================\n');
fprintf('   OPTIMAL LUENBERGER OBSERVER DESIGN\n');
fprintf('=======================================================\n\n');

%% =========================================================
%  STEP 1: LOAD CLOSED-LOOP SYSTEM
% =========================================================
A_cl    = A - Bu*K;
eig_lqr = eig(A_cl);

fprintf('LQR closed-loop poles loaded.\n');
fprintf('Max real part of LQR poles: %.6f\n\n', max(real(eig_lqr)));

%% =========================================================
%  STEP 2: SIMULATION SETTINGS
% =========================================================
dt = 0.001;
t  = (0:dt:4)';
Nt = length(t);

% Output labels
out_labels = {'z_s [mm]', '\theta [mrad]', '\phi [mrad]', ...
              '\Delta z_{fl} [mm]', '\Delta z_{fr} [mm]', ...
              '\Delta z_{rl} [mm]', '\Delta z_{rr} [mm]'};

out_names  = {'z_s','theta','phi','Defl FL','Defl FR','Defl RL','Defl RR'};
scales     = ones(1,7)*1e3;

% Error state labels
e_names = {'$e_{z_s}$','$e_{\dot z_s}$','$e_{\theta}$','$e_{\dot \theta}$', ...
           '$e_{\phi}$','$e_{\dot \phi}$', ...
           '$e_{z_{ufl}}$','$e_{\dot z_{ufl}}$', ...
           '$e_{z_{ufr}}$','$e_{\dot z_{ufr}}$', ...
           '$e_{z_{url}}$','$e_{\dot z_{url}}$', ...
           '$e_{z_{urr}}$','$e_{\dot z_{urr}}$'};

% Full-state reference system
sys_sf = ss(A_cl, Bw, C, zeros(size(C,1), size(Bw,2)));

%% =========================================================
%  STEP 3: DEFINE DISTURBANCE SCENARIOS
% =========================================================
w1 = zeros(Nt,4);     % Scenario 1: Front-left bump
w1(t >= 0.5 & t < 0.6, 1) = 0.05;

w2 = zeros(Nt,4);     % Scenario 2: Front axle bump
w2(t >= 0.5 & t < 0.6, 1) = 0.04;
w2(t >= 0.5 & t < 0.6, 2) = 0.04;

w3 = zeros(Nt,4);     % Scenario 3: Left-side bump
w3(t >= 0.5 & t < 0.6, 1) = 0.04;
w3(t >= 0.5 & t < 0.6, 3) = 0.04;

w4 = zeros(Nt,4);     % Scenario 4: All-wheel bump
w4(t >= 0.5 & t < 0.6, :) = 0.04;

W_all = {w1, w2, w3, w4};
scenario_names = {'FL Bump','Front-Axle Bump','Left-Side Bump','All-Wheel Bump'};

% Reference outputs from full-state feedback
Ysf_all = cell(1,4);
for sc = 1:4
    Ysf_all{sc} = lsim(sys_sf, W_all{sc}, t);
end

%% =========================================================
%  STEP 4: OPTIMAL OBSERVER POLE TUNING
% =========================================================
fprintf('=======================================================\n');
fprintf('   OBSERVER POLE TUNING\n');
fprintf('=======================================================\n');

% Candidate observer speed scales
scale_candidates = [1.5 2 2.5 3 3.5 4 5 6];

% Storage
J_all      = inf(size(scale_candidates));
L_all      = cell(size(scale_candidates));
Aobs_all   = cell(size(scale_candidates));
Aaug_all   = cell(size(scale_candidates));
eigobs_all = cell(size(scale_candidates));

% Cost weights
w_heave   = 1.0;
w_pitch   = 1.0;
w_roll    = 1.0;
w_defl    = 0.5;
w_gain    = 1e-4;   % penalty on overly large observer gain

best_idx = 1;
best_J   = inf;

for s = 1:length(scale_candidates)

    scale = scale_candidates(s);

    fprintf('\nTrying observer pole scale = %.2f ...\n', scale);

    % -----------------------------------------------------
    % Candidate observer poles
    % -----------------------------------------------------
    obs_poles = scale*real(eig_lqr) + 1i*scale*imag(eig_lqr);
    obs_poles = sort(obs_poles, 'ComparisonMethod', 'real');

    % Small perturbation for repeated poles
    for i = 2:length(obs_poles)
        if abs(obs_poles(i) - obs_poles(i-1)) < 1e-8
            obs_poles(i) = obs_poles(i) - 1e-5*i;
        end
    end

    % -----------------------------------------------------
    % Compute observer gain
    % -----------------------------------------------------
    try
        L_test = place(A', C', obs_poles)';
    catch
        fprintf('  place() failed at scale %.2f -> skipped\n', scale);
        continue;
    end

    % Observer dynamics
    A_obs_test = A - L_test*C;
    eig_obs_test = eig(A_obs_test);

    % Stability check
    if any(real(eig_obs_test) >= 0)
        fprintf('  Observer unstable at scale %.2f -> skipped\n', scale);
        continue;
    end

    % -----------------------------------------------------
    % Augmented system
    % -----------------------------------------------------
    A_aug_test = [A - Bu*K,   Bu*K;
                  zeros(n),   A - L_test*C];

    Bw_aug_test = [Bw;
                   Bw];

    C_aug_test = [C, zeros(size(C,1),n)];
    D_aug_test = zeros(size(C,1), size(Bw,2));

    eig_aug_test = eig(A_aug_test);

    if any(real(eig_aug_test) >= 0)
        fprintf('  Augmented system unstable at scale %.2f -> skipped\n', scale);
        continue;
    end

    sys_aug_test = ss(A_aug_test, Bw_aug_test, C_aug_test, D_aug_test);

    % -----------------------------------------------------
    % Performance evaluation over all 4 scenarios
    % -----------------------------------------------------
    total_cost = 0;

    for sc = 1:4
        y_test = lsim(sys_aug_test, W_all{sc}, t);

        % RMS outputs
        rms_vals = rms(y_test);

        % Cost structure
        J_sc = ...
            w_heave * rms_vals(1)^2 + ...
            w_pitch * rms_vals(2)^2 + ...
            w_roll  * rms_vals(3)^2 + ...
            w_defl  * sum(rms_vals(4:7).^2);

        total_cost = total_cost + J_sc;
    end

    % Gain penalty
    gain_penalty = w_gain * norm(L_test, 'fro')^2;

    J = total_cost + gain_penalty;

    fprintf('  Cost J = %.6e\n', J);
    fprintf('  Max real part of observer poles = %.6f\n', max(real(eig_obs_test)));
    fprintf('  ||L||_F = %.4f\n', norm(L_test,'fro'));

    % Store
    J_all(s)      = J;
    L_all{s}      = L_test;
    Aobs_all{s}   = A_obs_test;
    Aaug_all{s}   = A_aug_test;
    eigobs_all{s} = eig_obs_test;

    if J < best_J
        best_J   = J;
        best_idx = s;
    end
end

%% =========================================================
%  STEP 5: BEST OBSERVER SELECTION
% =========================================================
best_scale = scale_candidates(best_idx);
L          = L_all{best_idx};
A_obs      = Aobs_all{best_idx};
A_aug      = Aaug_all{best_idx};
eig_obs    = eigobs_all{best_idx};

Bw_aug = [Bw; Bw];
C_aug  = [C, zeros(size(C,1),n)];
D_aug  = zeros(size(C,1), size(Bw,2));

fprintf('\n=======================================================\n');
fprintf('   BEST OBSERVER SELECTED\n');
fprintf('=======================================================\n');
fprintf('Best scale factor = %.2f\n', best_scale);
fprintf('Best cost J       = %.6e\n', best_J);
fprintf('||L||_F           = %.4f\n', norm(L,'fro'));
fprintf('Max real eig(A-LC)= %.6f\n', max(real(eig_obs)));

%% =========================================================
%  STEP 6: PRINT BEST OBSERVER POLES
% =========================================================
fprintf('\n--- Best Observer Eigenvalues (A - L*C) ---\n');
fprintf('  %-5s   %-24s   %-12s\n', 'Mode', 'Eigenvalue', 'Real Part');
fprintf('  %s\n', repmat('-',1,50));

for i = 1:length(eig_obs)
    fprintf('  %-5d   %9.4f%+9.4fi   %-12.4f\n', ...
            i, real(eig_obs(i)), imag(eig_obs(i)), real(eig_obs(i)));
end

if all(real(eig_obs) < 0)
    fprintf('\nRESULT: Observer is ASYMPTOTICALLY STABLE.\n');
else
    fprintf('\nWARNING: Observer has unstable poles.\n');
end

% Lyapunov check
P2 = lyap(A_obs', eye(n));
if all(eig(P2) > 0)
    fprintf('Lyapunov check (observer): P2 > 0 -> STABLE.\n');
else
    fprintf('Lyapunov check (observer): FAILED.\n');
end

%% =========================================================
%  STEP 7: VERIFY SEPARATION PRINCIPLE
% =========================================================
eig_aug = eig(A_aug);
eig_lqr_s = sort(eig_lqr);
eig_obs_s = sort(eig_obs);
eig_aug_s = sort(eig_aug);
eig_both  = sort([eig_lqr_s; eig_obs_s]);

max_diff = max(abs(eig_aug_s - eig_both));

fprintf('\n--- Augmented System (Separation Principle) ---\n');
fprintf('Augmented state dimension: %d\n', size(A_aug,1));
fprintf('All eigenvalues in LHP: %s\n', string(all(real(eig_aug)<0)));
fprintf('Max real part: %.6f\n', max(real(eig_aug)));
fprintf('Separation principle mismatch: %.4e\n', max_diff);

P_aug = lyap(A_aug', eye(size(A_aug,1)));
if all(eig(P_aug) > 0)
    fprintf('Lyapunov (augmented): P_aug > 0 -> STABLE.\n');
else
    fprintf('Lyapunov (augmented): FAILED.\n');
end

%% =========================================================
%  STEP 8: POLE COMPARISON PLOT
% =========================================================
eig_ol = eig(A);

figure('Name','Pole Locations: Open-loop / LQR / Optimal Observer', ...
       'NumberTitle','off','Position',[100 100 900 600]);

scatter(real(eig_ol), imag(eig_ol), 120, 'rx', 'LineWidth', 2.5, ...
        'DisplayName','Open-loop poles');
hold on;
scatter(real(eig_lqr), imag(eig_lqr), 120, 'bo', 'LineWidth', 2.0, ...
        'DisplayName','LQR poles');
scatter(real(eig_obs), imag(eig_obs), 120, 'g^', 'LineWidth', 2.0, ...
        'DisplayName','Optimal observer poles');

xline(0,'k--','LineWidth',1.2,'HandleVisibility','off');
yline(0,'k-','LineWidth',0.8,'HandleVisibility','off');

xlabel('Real Axis');
ylabel('Imaginary Axis');
title({'Pole Locations: Open-Loop, LQR, and Optimally Tuned Observer', ...
       ['Optimal observer scale = ', num2str(best_scale)]});
legend('Location','best');
grid on;
hold off;

% SAVE POLE PLOT
exportgraphics(gcf, fullfile(figFolder, 'observer_pole_plot.png'), ...
               'Resolution', 300);

%% =========================================================
%  STEP 9: BUILD FINAL OBSERVER-BASED SYSTEM
% =========================================================
sys_aug = ss(A_aug, Bw_aug, C_aug, D_aug);

%% =========================================================
%  STEP 10: SIMULATE ALL SCENARIOS
% =========================================================
Yobs_all = cell(1,4);
Xaug_all = cell(1,4);

for sc = 1:4
    [y_temp,~,x_temp] = lsim(sys_aug, W_all{sc}, t);
    Yobs_all{sc} = y_temp;
    Xaug_all{sc} = x_temp;
end

%% =========================================================
%  STEP 11: FULL OUTPUT PLOTS + FULL ERROR PLOTS FOR ALL SCENARIOS
% =========================================================
for sc = 1:4

    %% -----------------------------------------------------
    % FULL OUTPUT PLOTS (ALL 7 OUTPUTS)
    % -----------------------------------------------------
    figure('Name',['Scenario ',num2str(sc),' — Full Outputs'], ...
           'NumberTitle','off','Position',[100 100 1200 800]);

    for k = 1:7
        subplot(4,2,k);
        plot(t, scales(k)*Ysf_all{sc}(:,k), 'b-', 'LineWidth',1.6, ...
             'DisplayName','Full-state feedback');
        hold on;
        plot(t, scales(k)*Yobs_all{sc}(:,k), 'r--', 'LineWidth',1.6, ...
             'DisplayName','Optimal observer-based');

        ylabel(out_labels{k}, 'Interpreter','tex');
        grid on;

        if k == 1
            legend('Location','best');
        end

        if k >= 6
            xlabel('Time [s]');
        end

        hold off;
    end

    sgtitle(['Scenario ',num2str(sc),' — ',scenario_names{sc}, ...
             ': Full-State vs Optimal Observer-Based'], ...
             'FontWeight','bold');

    % SAVE OUTPUT FIGURE
    exportgraphics(gcf, fullfile(figFolder, sprintf('scenario%d_outputs.png', sc)), ...
                   'Resolution', 300);

    %% -----------------------------------------------------
    % ESTIMATION ERROR PLOTS (ALL 14 STATES)
    % -----------------------------------------------------
    e_temp = Xaug_all{sc}(:, n+1:end);

    figure('Name',['Scenario ',num2str(sc),' — Estimation Errors'], ...
           'NumberTitle','off','Position',[150 150 1300 800]);

    for k = 1:14
        subplot(4,4,k);
        plot(t, 1e3*e_temp(:,k), 'k-', 'LineWidth',1.2);
        title(e_names{k}, 'Interpreter','latex', 'FontSize',9);
        xlabel('Time [s]');
        ylabel('Error');
        grid on;
    end

    sgtitle(['Observer Estimation Errors — Scenario ',num2str(sc), ...
             ' (', scenario_names{sc}, ')'], ...
             'FontWeight','bold');

    % SAVE ERROR FIGURE
    exportgraphics(gcf, fullfile(figFolder, sprintf('scenario%d_errors.png', sc)), ...
                   'Resolution', 300);
end

%% =========================================================
%  STEP 12: RMS COMPARISON TABLE
% =========================================================
fprintf('\n=======================================================\n');
fprintf('   RMS COMPARISON: FULL-STATE FEEDBACK vs OPTIMAL OBSERVER\n');
fprintf('=======================================================\n');

for sc = 1:4
    fprintf('\nScenario %d: %s\n', sc, scenario_names{sc});
    fprintf('  %-12s   %-14s   %-14s   %-10s\n', ...
            'Output','RMS (SF)','RMS (Obs)','Diff %%');
    fprintf('  %s\n', repmat('-',1,56));

    for k = 1:7
        r_sf  = rms(Ysf_all{sc}(:,k));
        r_obs = rms(Yobs_all{sc}(:,k));

        if r_sf > 1e-14
            pct = 100*abs(r_sf - r_obs)/r_sf;
        else
            pct = 0;
        end

        fprintf('  %-12s   %-14.4e   %-14.4e   %6.2f %%\n', ...
                out_names{k}, r_sf, r_obs, pct);
    end
end

%% =========================================================
%  STEP 13: ESTIMATION ERROR RMS SUMMARY
% =========================================================
fprintf('\n=======================================================\n');
fprintf('   ESTIMATION ERROR RMS SUMMARY\n');
fprintf('=======================================================\n');

for sc = 1:4
    e_temp = Xaug_all{sc}(:, n+1:end);

    fprintf('\nScenario %d: %s\n', sc, scenario_names{sc});
    fprintf('  RMS e_zs         = %.4e\n', rms(e_temp(:,1)));
    fprintf('  RMS e_dzs        = %.4e\n', rms(e_temp(:,2)));
    fprintf('  RMS e_theta      = %.4e\n', rms(e_temp(:,3)));
    fprintf('  RMS e_dtheta     = %.4e\n', rms(e_temp(:,4)));
    fprintf('  RMS e_phi        = %.4e\n', rms(e_temp(:,5)));
    fprintf('  RMS e_dphi       = %.4e\n', rms(e_temp(:,6)));
    fprintf('  RMS e_others     = %.4e\n', rms(e_temp(:,7:end), "all"));
end

%% =========================================================
%  STEP 14: TUNING COST PLOT
% =========================================================
figure('Name','Observer Pole Tuning Cost','NumberTitle','off', ...
       'Position',[300 200 700 450]);

plot(scale_candidates, J_all, 'ko-', 'LineWidth', 2, 'MarkerSize', 8);
hold on;
plot(best_scale, best_J, 'rp', 'MarkerSize', 14, 'LineWidth', 2);
xlabel('Observer Pole Scale Factor');
ylabel('Cost J');
title('Observer Pole Tuning: Cost vs Pole Speed');
grid on;
legend('Candidate scales','Best scale','Location','best');
hold off;

% SAVE TUNING COST PLOT
exportgraphics(gcf, fullfile(figFolder, 'observer_tuning_cost.png'), ...
               'Resolution', 300);

%% =========================================================
%  STEP 15: SAVE RESULTS
% =========================================================
save('suspension_params.mat', '-append', ...
     'L', 'A_obs', 'A_aug', 'Bw_aug', 'C_aug', ...
     'best_scale', 'J_all', 'scale_candidates', 'best_J', ...
     'Yobs_all', 'Xaug_all');

fprintf('\n=======================================================\n');
fprintf('Optimal observer results saved to suspension_params.mat\n');
fprintf('All observer figures generated successfully.\n');
fprintf('All figures saved automatically in folder: %s\n', figFolder);
fprintf('Use these files directly in your LaTeX report.\n');
fprintf('=======================================================\n');