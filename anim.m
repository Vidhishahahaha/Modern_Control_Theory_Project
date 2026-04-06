%% =========================================================
%  FULL-CAR ACTIVE SUSPENSION SYSTEM
%  FINAL TIME-DOMAIN SIMULATION + FULL RESPONSE PLOTS
%  (All 4 scenarios with FULL 7-output plots)
% =========================================================

clear; clc; close all;
load('suspension_params.mat');   % Must contain A, Bu, Bw

fprintf('=======================================================\n');
fprintf('  TIME-DOMAIN SIMULATION: PASSIVE vs ACTIVE LQR\n');
fprintf('=======================================================\n\n');

%% =========================================================
%  STATE ORDERING
%  x = [ z_s, z_s_dot, theta, theta_dot, phi, phi_dot,
%        z_ufl, z_ufl_dot, z_ufr, z_ufr_dot,
%        z_url, z_url_dot, z_urr, z_urr_dot ]^T
%% =========================================================

n = size(A,1);

%% =========================================================
%  VEHICLE GEOMETRY
%% =========================================================
a    = 1.2;    % CG to front axle [m]
b    = 1.3;    % CG to rear axle  [m]
h_tf = 0.75;   % half front track [m]
h_tr = 0.75;   % half rear track  [m]

%% =========================================================
%  OUTPUT MATRIX
%  y = [ z_s, theta, phi,
%        (z_s,fl-z_ufl), (z_s,fr-z_ufr),
%        (z_s,rl-z_url), (z_s,rr-z_urr) ]^T
%% =========================================================
C = zeros(7,14);

% Body outputs
C(1,1) = 1;   % z_s
C(2,3) = 1;   % theta
C(3,5) = 1;   % phi

% Suspension deflections
% FL
C(4,1) = 1;
C(4,3) = a;
C(4,5) = h_tf;
C(4,7) = -1;

% FR
C(5,1) = 1;
C(5,3) = a;
C(5,5) = -h_tf;
C(5,9) = -1;

% RL
C(6,1) = 1;
C(6,3) = -b;
C(6,5) = h_tr;
C(6,11) = -1;

% RR
C(7,1) = 1;
C(7,3) = -b;
C(7,5) = -h_tr;
C(7,13) = -1;

Dw = zeros(7,4);

%% =========================================================
%  FINAL AGGRESSIVE LQR TUNING
%% =========================================================
Q = diag([5e5 5e3 2e5 2e3 2e5 2e3 ...
          1e3 10 1e3 10 1e3 10 1e3 10]);

R = 1e-5 * eye(4);

[K,~,eig_cl] = lqr(A, Bu, Q, R);
Acl = A - Bu*K;

fprintf('LQR controller computed successfully.\n');
fprintf('Maximum real part of closed-loop poles = %.6f\n\n', max(real(eig_cl)));

%% =========================================================
%  SYSTEM DEFINITIONS
%% =========================================================
sys_ol   = ss(A,   Bw, C, Dw);     % Passive
sys_cl   = ss(Acl, Bw, C, Dw);     % Active
sys_x_cl = ss(Acl, Bw, eye(n), zeros(n,4));

%% =========================================================
%  TIME VECTOR
%% =========================================================
t  = 0:0.001:4;
Nt = length(t);

%% =========================================================
%  ROAD INPUT SCENARIOS
%% =========================================================
bump_on = (t >= 0.5 & t < 0.6);

% ---------------------------------------------------------
% Scenario 1: Front-left bump only
% ---------------------------------------------------------
w1 = zeros(Nt,4);
w1(bump_on,1) = 0.05;

% ---------------------------------------------------------
% Scenario 2: Front-axle bump (pitch dominant)
% ---------------------------------------------------------
w2 = zeros(Nt,4);
w2(bump_on,1) = 0.04;
w2(bump_on,2) = 0.04;

% ---------------------------------------------------------
% Scenario 3: Left-side bump (roll dominant)
% ---------------------------------------------------------
w3 = zeros(Nt,4);
w3(bump_on,1) = 0.04;
w3(bump_on,3) = 0.04;

% ---------------------------------------------------------
% Scenario 4: All-wheel bump (pure heave)
% ---------------------------------------------------------
w4 = zeros(Nt,4);
w4(bump_on,1) = 0.04;
w4(bump_on,2) = 0.04;
w4(bump_on,3) = 0.04;
w4(bump_on,4) = 0.04;

%% =========================================================
%  SIMULATE
%% =========================================================
% Scenario 1
y_ol1 = lsim(sys_ol, w1, t);
y_cl1 = lsim(sys_cl, w1, t);
x_cl1 = lsim(sys_x_cl, w1, t);

% Scenario 2
y_ol2 = lsim(sys_ol, w2, t);
y_cl2 = lsim(sys_cl, w2, t);
x_cl2 = lsim(sys_x_cl, w2, t);

% Scenario 3
y_ol3 = lsim(sys_ol, w3, t);
y_cl3 = lsim(sys_cl, w3, t);
x_cl3 = lsim(sys_x_cl, w3, t);

% Scenario 4
y_ol4 = lsim(sys_ol, w4, t);
y_cl4 = lsim(sys_cl, w4, t);
x_cl4 = lsim(sys_x_cl, w4, t);

%% =========================================================
%  ACTUATOR FORCES
%% =========================================================
u_cl1 = (-K*x_cl1')';
u_cl2 = (-K*x_cl2')';
u_cl3 = (-K*x_cl3')';
u_cl4 = (-K*x_cl4')';

%% =========================================================
%  SYMMETRY CHECKS
%% =========================================================
fprintf('=======================================================\n');
fprintf('SYMMETRY CHECKS\n');
fprintf('=======================================================\n');

fprintf('\nScenario 2 (Front-axle bump):\n');
fprintf('  Max roll angle phi   = %.6e rad\n', max(abs(y_cl2(:,3))));

fprintf('\nScenario 4 (All-wheel bump):\n');
fprintf('  Max pitch angle theta = %.6e rad\n', max(abs(y_cl4(:,2))));
fprintf('  Max roll angle phi    = %.6e rad\n\n', max(abs(y_cl4(:,3))));

%% =========================================================
%  PLOT SETTINGS
%% =========================================================
set(0,'DefaultAxesFontSize',12);
set(0,'DefaultAxesFontName','Times New Roman');
set(0,'DefaultTextFontName','Times New Roman');
set(0,'DefaultLineLineWidth',2);

passiveStyle = {'r--','LineWidth',2};
activeStyle  = {'b-','LineWidth',2};

%% =========================================================
%  PLOT ALL 4 SCENARIOS (FULL 7 OUTPUTS)
%% =========================================================
plotScenarioFull(t, y_ol1, y_cl1, ...
    'Scenario 1 — Front-Left Step Bump (5 cm, 100 ms)', ...
    'scenario1_FL_bump_response.png', passiveStyle, activeStyle);

plotScenarioFull(t, y_ol2, y_cl2, ...
    'Scenario 2 — Front-Axle Bump (Pitch-Dominant)', ...
    'scenario2_front_axle_bump_response.png', passiveStyle, activeStyle);

plotScenarioFull(t, y_ol3, y_cl3, ...
    'Scenario 3 — Left-Side Bump (Roll-Dominant)', ...
    'scenario3_left_side_bump_response.png', passiveStyle, activeStyle);

plotScenarioFull(t, y_ol4, y_cl4, ...
    'Scenario 4 — All-Wheel Bump (Pure Heave Excitation)', ...
    'scenario4_all_wheel_bump_response.png', passiveStyle, activeStyle);

%% =========================================================
%  CONTROL FORCE PLOTS
%% =========================================================
plot_control_forces(t, u_cl1, 'Scenario 1 — FL Bump', 'control_forces_scenario1.png');
plot_control_forces(t, u_cl2, 'Scenario 2 — Front-Axle Bump', 'control_forces_scenario2.png');
plot_control_forces(t, u_cl3, 'Scenario 3 — Left-Side Bump', 'control_forces_scenario3.png');
plot_control_forces(t, u_cl4, 'Scenario 4 — All-Wheel Bump', 'control_forces_scenario4.png');

%% =========================================================
%  MAX CONTROL FORCES
%% =========================================================
fprintf('=======================================================\n');
fprintf('MAX CONTROL FORCES [N]\n');
fprintf('=======================================================\n');

fprintf('\nScenario 1:\n');
fprintf('u_fl = %.2f N\n', max(abs(u_cl1(:,1))));
fprintf('u_fr = %.2f N\n', max(abs(u_cl1(:,2))));
fprintf('u_rl = %.2f N\n', max(abs(u_cl1(:,3))));
fprintf('u_rr = %.2f N\n', max(abs(u_cl1(:,4))));

fprintf('\nScenario 2:\n');
fprintf('u_fl = %.2f N\n', max(abs(u_cl2(:,1))));
fprintf('u_fr = %.2f N\n', max(abs(u_cl2(:,2))));
fprintf('u_rl = %.2f N\n', max(abs(u_cl2(:,3))));
fprintf('u_rr = %.2f N\n', max(abs(u_cl2(:,4))));

fprintf('\nScenario 3:\n');
fprintf('u_fl = %.2f N\n', max(abs(u_cl3(:,1))));
fprintf('u_fr = %.2f N\n', max(abs(u_cl3(:,2))));
fprintf('u_rl = %.2f N\n', max(abs(u_cl3(:,3))));
fprintf('u_rr = %.2f N\n', max(abs(u_cl3(:,4))));

fprintf('\nScenario 4:\n');
fprintf('u_fl = %.2f N\n', max(abs(u_cl4(:,1))));
fprintf('u_fr = %.2f N\n', max(abs(u_cl4(:,2))));
fprintf('u_rl = %.2f N\n', max(abs(u_cl4(:,3))));
fprintf('u_rr = %.2f N\n', max(abs(u_cl4(:,4))));

fprintf('\n=======================================================\n');
fprintf('SIMULATION COMPLETED SUCCESSFULLY\n');
fprintf('Saved figures:\n');
fprintf('  1. scenario1_FL_bump_response.png\n');
fprintf('  2. scenario2_front_axle_bump_response.png\n');
fprintf('  3. scenario3_left_side_bump_response.png\n');
fprintf('  4. scenario4_all_wheel_bump_response.png\n');
fprintf('  5. control_forces_scenario1.png\n');
fprintf('  6. control_forces_scenario2.png\n');
fprintf('  7. control_forces_scenario3.png\n');
fprintf('  8. control_forces_scenario4.png\n');
fprintf('=======================================================\n');

%% =========================================================
%  LOCAL FUNCTIONS
%% =========================================================
function plotScenarioFull(t, y_ol, y_cl, titleText, fileName, passiveStyle, activeStyle)

    figure('Color','w','Position',[100 50 1400 950]);
    sgtitle(titleText, 'FontSize',22,'FontWeight','bold');

    titles = {
        'Sprung Mass Heave $z_s$', ...
        'Pitch Angle $\theta$', ...
        'Roll Angle $\phi$', ...
        'FL Suspension Deflection', ...
        'FR Suspension Deflection', ...
        'RL Suspension Deflection', ...
        'RR Suspension Deflection'
    };

    ylabels = {
        '$z_s$ [mm]', ...
        '$\theta$ [mrad]', ...
        '$\phi$ [mrad]', ...
        '$\Delta z_{fl}$ [mm]', ...
        '$\Delta z_{fr}$ [mm]', ...
        '$\Delta z_{rl}$ [mm]', ...
        '$\Delta z_{rr}$ [mm]'
    };

    scale = [1000 1000 1000 1000 1000 1000 1000];

    for k = 1:7
        subplot(4,2,k)
        plot(t, y_ol(:,k)*scale(k), passiveStyle{:}); hold on;
        plot(t, y_cl(:,k)*scale(k), activeStyle{:});
        title(titles{k}, 'Interpreter','latex');
        ylabel(ylabels{k}, 'Interpreter','latex');
        grid on;
        legend('Passive (OL)','Active LQR (CL)','Location','northeast');
    end

    subplot(4,2,7)
    xlabel('Time [s]');

    saveas(gcf,fileName);
end

function plot_control_forces(t, u, scenarioTitle, fileName)

    figure('Color','w','Position',[160 120 1200 800]);
    sgtitle(['Control Force Histories — ' scenarioTitle], ...
        'FontSize',20,'FontWeight','bold');

    corner_names = {'fl','fr','rl','rr'};

    for i = 1:4
        subplot(2,2,i)
        plot(t, u(:,i), 'b-', 'LineWidth',2); hold on;
        yline(0,'k:');
        title(['Actuator force $u_{',corner_names{i},'}$'], ...
            'Interpreter','latex');
        ylabel('Force [N]');
        xlabel('Time [s]');
        grid on;
    end

    saveas(gcf,fileName);
end
%% =========================================================
% SAVE DATA FOR ANIMATION
%% =========================================================
save('simulation_results.mat', ...
    't', ...
    'x_cl1','x_cl2','x_cl3','x_cl4', ...
    'y_cl1','y_cl2','y_cl3','y_cl4', ...
    'u_cl1','u_cl2','u_cl3','u_cl4');

fprintf('\nSimulation data saved to simulation_results.mat\n');