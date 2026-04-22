%% =========================================================
%  LUENBERGER OBSERVER + NOISE EFFECT ANALYSIS
% =========================================================

clear; clc; close all;
load('suspension_params.mat');

%% =========================================================
% SETTINGS
% =========================================================
dt = 0.001;
t  = (0:dt:4)';
Nt = length(t);

ny = size(C,1);

scales = ones(1,7)*1e3;
out_labels = {'z_s [mm]', '\theta [mrad]', '\phi [mrad]', ...
              '\Delta z_{fl}', '\Delta z_{fr}', '\Delta z_{rl}', '\Delta z_{rr}'};

%% =========================================================
% DISTURBANCES
% =========================================================
w1 = zeros(Nt,4); w1(t>=0.5 & t<0.6,1)=0.05;
w2 = zeros(Nt,4); w2(t>=0.5 & t<0.6,1:2)=0.04;
w3 = zeros(Nt,4); w3(t>=0.5 & t<0.6,[1 3])=0.04;
w4 = zeros(Nt,4); w4(t>=0.5 & t<0.6,:)=0.04;

W_all = {w1,w2,w3,w4};
scenario_names = {'FL','Front','Left','All'};

%% =========================================================
% LQR SYSTEM
% =========================================================
A_cl = A - Bu*K;
sys_sf = ss(A_cl, Bw, C, zeros(size(C,1), size(Bw,2)));

%% =========================================================
% DESIGN LUENBERGER (reuse your L)
% =========================================================
eig_lqr = eig(A_cl);
obs_poles = 1.5 * eig_lqr;   % use your optimal alpha
L = place(A',C',obs_poles)';

A_aug = [A - Bu*K, Bu*K;
         zeros(n), A - L*C];

Bw_aug = [Bw; Bw];
C_aug  = [C zeros(ny,n)];

%% =========================================================
% ADD NOISE MATRICES
% =========================================================
B_eta = [eye(n); zeros(n)];       % process noise
B_v   = [zeros(n,ny); L];         % measurement noise

B_aug = [Bw_aug, B_eta, B_v];
sys_aug = ss(A_aug, B_aug, C_aug, 0);

%% =========================================================
% STORAGE
% =========================================================
Y_clean = cell(1,4);
Y_noise = cell(1,4);

%% =========================================================
% SIMULATION
% =========================================================
proc_noise_std = 5e-3;
meas_noise_std = 5e-3;

for sc = 1:4

    % -------- CLEAN --------
    U_clean = [W_all{sc}, zeros(Nt,n), zeros(Nt,ny)];
    Y_clean{sc} = lsim(sys_aug, U_clean, t);

    % -------- NOISE --------
    ETA = randn(Nt,n)*proc_noise_std;
    V   = randn(Nt,ny)*meas_noise_std;

    U_noise = [W_all{sc}, ETA, V];
    Y_noise{sc} = lsim(sys_aug, U_noise, t);

end

%% =========================================================
% PLOTS: NOISE EFFECT
% =========================================================
for sc = 1:4

    figure('Color','w','Position',[100 100 1000 700]);

    for k = 1:4

        subplot(2,2,k)

        plot(t, scales(k)*Y_clean{sc}(:,k),'b','LineWidth',1.8); hold on;
        plot(t, scales(k)*Y_noise{sc}(:,k),'r--','LineWidth',1.6);

        grid on
        xlabel('Time [s]')
        ylabel(out_labels{k})

        if k==1
            legend('No Noise','With Noise')
        end

        title(out_labels{k})
    end

    sgtitle(['Noise Effect — Scenario ',num2str(sc)])

end

%% =========================================================
% ESTIMATION ERROR (CORRECT)
% =========================================================
for sc = 1:4

    % simulate again to get states
    ETA = randn(Nt,n)*proc_noise_std;
    V   = randn(Nt,ny)*meas_noise_std;

    U_noise = [W_all{sc}, ETA, V];
    [~,~,x_aug] = lsim(sys_aug, U_noise, t);

    x_true = x_aug(:,1:n);
    x_hat  = x_aug(:,n+1:end);

    e = x_hat - x_true;

    figure('Color','w','Position',[100 100 900 600]);

    for k = 1:6
        subplot(3,2,k)
        plot(t,1e3*e(:,k),'k','LineWidth',1.2)
        grid on
        title(['Error state ',num2str(k)])
    end

    sgtitle(['Estimation Error — Scenario ',num2str(sc)])

end