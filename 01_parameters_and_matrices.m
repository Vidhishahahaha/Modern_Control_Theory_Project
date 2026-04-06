%% =========================================================
%  FULL-CAR ACTIVE SUSPENSION SYSTEM
%  FILE 1: Physical Parameters and System Matrix Assembly
%  
%  State vector x (14x1):
%   x1  = z_s       (sprung mass heave displacement)
%   x2  = dz_s      (sprung mass heave velocity)
%   x3  = theta     (pitch angle)
%   x4  = dtheta    (pitch rate)
%   x5  = phi       (roll angle)
%   x6  = dphi      (roll rate)
%   x7  = z_ufl     (front-left unsprung mass displacement)
%   x8  = dz_ufl    (front-left unsprung mass velocity)
%   x9  = z_ufr     (front-right unsprung mass displacement)
%   x10 = dz_ufr    (front-right unsprung mass velocity)
%   x11 = z_url     (rear-left unsprung mass displacement)
%   x12 = dz_url    (rear-left unsprung mass velocity)
%   x13 = z_urr     (rear-right unsprung mass displacement)
%   x14 = dz_urr    (rear-right unsprung mass velocity)
%
%  Control input u (4x1):  [u_fl, u_fr, u_rl, u_rr]
%  Disturbance   w (4x1):  [w_fl, w_fr, w_rl, w_rr]
% =========================================================

clear; clc;

%% ── PHYSICAL PARAMETERS (representative mid-size sedan) ──────────────

% Sprung mass and inertias
Ms   = 1500;            % sprung mass [kg]
Ix   = 600;             % roll  moment of inertia [kg.m^2]
Iy   = 2000;            % pitch moment of inertia [kg.m^2]

% Unsprung masses [kg]
Mufl = 45;
Mufr = 45;
Murl = 40;
Murr = 40;

% Geometry [m]
a  = 1.2;               % CG to front axle
b  = 1.4;               % CG to rear  axle
tf = 1.5;               % front track width
tr = 1.5;               % rear  track width
hf = tf/2;              % front half-track
hr = tr/2;              % rear  half-track

% Suspension stiffness [N/m]
ks_fl = 18000;
ks_fr = 18000;
ks_rl = 16000;
ks_rr = 16000;

% Suspension damping [N.s/m]
cs_fl = 1500;
cs_fr = 1500;
cs_rl = 1200;
cs_rr = 1200;

% Tyre stiffness [N/m]
kt_fl = 180000;
kt_fr = 180000;
kt_rl = 160000;
kt_rr = 160000;

fprintf('Parameters loaded successfully.\n');
fprintf('  Sprung mass Ms = %.0f kg\n', Ms);
fprintf('  Geometry: a=%.2f m, b=%.2f m, hf=%.3f m, hr=%.3f m\n', a,b,hf,hr);

%% ── ASSEMBLE SYSTEM MATRIX A (14x14) ──────────────────────────────────

n = 14;
A = zeros(n);

% ── Kinematic rows (velocity = derivative of displacement) ──
A(1,2)  = 1;    % dz_s/dt    = dot_z_s
A(3,4)  = 1;    % dtheta/dt  = dot_theta
A(5,6)  = 1;    % dphi/dt    = dot_phi
A(7,8)  = 1;    % dz_ufl/dt  = dot_z_ufl
A(9,10) = 1;    % dz_ufr/dt  = dot_z_ufr
A(11,12)= 1;    % dz_url/dt  = dot_z_url
A(13,14)= 1;    % dz_urr/dt  = dot_z_urr

% ── Row 2: Heave acceleration  ddot_z_s ─────────────────────
A(2,1)  = -(ks_fl+ks_fr+ks_rl+ks_rr)/Ms;
A(2,2)  = -(cs_fl+cs_fr+cs_rl+cs_rr)/Ms;
A(2,3)  = -(a*(ks_fl+ks_fr) - b*(ks_rl+ks_rr))/Ms;
A(2,4)  = -(a*(cs_fl+cs_fr) - b*(cs_rl+cs_rr))/Ms;
A(2,5)  = -(hf*(ks_fl-ks_fr) + hr*(ks_rl-ks_rr))/Ms;
A(2,6)  = -(hf*(cs_fl-cs_fr) + hr*(cs_rl-cs_rr))/Ms;
A(2,7)  =  ks_fl/Ms;   A(2,8)  = cs_fl/Ms;
A(2,9)  =  ks_fr/Ms;   A(2,10) = cs_fr/Ms;
A(2,11) =  ks_rl/Ms;   A(2,12) = cs_rl/Ms;
A(2,13) =  ks_rr/Ms;   A(2,14) = cs_rr/Ms;

% ── Row 4: Pitch acceleration  ddot_theta ───────────────────
A(4,1)  = -(a*(ks_fl+ks_fr) - b*(ks_rl+ks_rr))/Iy;
A(4,2)  = -(a*(cs_fl+cs_fr) - b*(cs_rl+cs_rr))/Iy;
A(4,3)  = -(a^2*(ks_fl+ks_fr) + b^2*(ks_rl+ks_rr))/Iy;
A(4,4)  = -(a^2*(cs_fl+cs_fr) + b^2*(cs_rl+cs_rr))/Iy;
A(4,5)  = -(a*hf*(ks_fl-ks_fr) - b*hr*(ks_rl-ks_rr))/Iy;
A(4,6)  = -(a*hf*(cs_fl-cs_fr) - b*hr*(cs_rl-cs_rr))/Iy;
A(4,7)  =  a*ks_fl/Iy;   A(4,8)  =  a*cs_fl/Iy;
A(4,9)  =  a*ks_fr/Iy;   A(4,10) =  a*cs_fr/Iy;
A(4,11) = -b*ks_rl/Iy;   A(4,12) = -b*cs_rl/Iy;
A(4,13) = -b*ks_rr/Iy;   A(4,14) = -b*cs_rr/Iy;

% ── Row 6: Roll acceleration  ddot_phi ──────────────────────
A(6,1)  = -(hf*(ks_fl-ks_fr) + hr*(ks_rl-ks_rr))/Ix;
A(6,2)  = -(hf*(cs_fl-cs_fr) + hr*(cs_rl-cs_rr))/Ix;
A(6,3)  = -(a*hf*(ks_fl-ks_fr) - b*hr*(ks_rl-ks_rr))/Ix;
A(6,4)  = -(a*hf*(cs_fl-cs_fr) - b*hr*(cs_rl-cs_rr))/Ix;
A(6,5)  = -(hf^2*(ks_fl+ks_fr) + hr^2*(ks_rl+ks_rr))/Ix;
A(6,6)  = -(hf^2*(cs_fl+cs_fr) + hr^2*(cs_rl+cs_rr))/Ix;
A(6,7)  =  hf*ks_fl/Ix;   A(6,8)  =  hf*cs_fl/Ix;
A(6,9)  = -hf*ks_fr/Ix;   A(6,10) = -hf*cs_fr/Ix;
A(6,11) =  hr*ks_rl/Ix;   A(6,12) =  hr*cs_rl/Ix;
A(6,13) = -hr*ks_rr/Ix;   A(6,14) = -hr*cs_rr/Ix;

% ── Row 8: Front-left wheel acceleration  ddot_z_ufl ────────
A(8,1)  =  ks_fl/Mufl;    A(8,2)  =  cs_fl/Mufl;
A(8,3)  =  a*ks_fl/Mufl;  A(8,4)  =  a*cs_fl/Mufl;
A(8,5)  =  hf*ks_fl/Mufl; A(8,6)  =  hf*cs_fl/Mufl;
A(8,7)  = -(ks_fl+kt_fl)/Mufl;
A(8,8)  = -cs_fl/Mufl;

% ── Row 10: Front-right wheel acceleration  ddot_z_ufr ──────
A(10,1) =  ks_fr/Mufr;    A(10,2) =  cs_fr/Mufr;
A(10,3) =  a*ks_fr/Mufr;  A(10,4) =  a*cs_fr/Mufr;
A(10,5) = -hf*ks_fr/Mufr; A(10,6) = -hf*cs_fr/Mufr;
A(10,9) = -(ks_fr+kt_fr)/Mufr;
A(10,10)= -cs_fr/Mufr;

% ── Row 12: Rear-left wheel acceleration  ddot_z_url ────────
A(12,1) =  ks_rl/Murl;    A(12,2) =  cs_rl/Murl;
A(12,3) = -b*ks_rl/Murl;  A(12,4) = -b*cs_rl/Murl;
A(12,5) =  hr*ks_rl/Murl; A(12,6) =  hr*cs_rl/Murl;
A(12,11)= -(ks_rl+kt_rl)/Murl;
A(12,12)= -cs_rl/Murl;

% ── Row 14: Rear-right wheel acceleration  ddot_z_urr ───────
A(14,1) =  ks_rr/Murr;    A(14,2) =  cs_rr/Murr;
A(14,3) = -b*ks_rr/Murr;  A(14,4) = -b*cs_rr/Murr;
A(14,5) = -hr*ks_rr/Murr; A(14,6) = -hr*cs_rr/Murr;
A(14,13)= -(ks_rr+kt_rr)/Murr;
A(14,14)= -cs_rr/Murr;

%% ── ASSEMBLE CONTROL INPUT MATRIX Bu (14x4) ───────────────────────────
%  Columns:  [u_fl,  u_fr,  u_rl,  u_rr]

Bu = zeros(14,4);
Bu(2,:)  = [ 1/Ms,    1/Ms,    1/Ms,    1/Ms  ];   % heave
Bu(4,:)  = [ a/Iy,    a/Iy,   -b/Iy,   -b/Iy ];   % pitch
Bu(6,:)  = [ hf/Ix,  -hf/Ix,   hr/Ix,  -hr/Ix];   % roll
Bu(8,1)  = -1/Mufl;    % front-left  wheel (Newton 3rd law)
Bu(10,2) = -1/Mufr;    % front-right wheel
Bu(12,3) = -1/Murl;    % rear-left   wheel
Bu(14,4) = -1/Murr;    % rear-right  wheel

%% ── ASSEMBLE ROAD DISTURBANCE MATRIX Bw (14x4) ────────────────────────
%  Columns:  [w_fl,  w_fr,  w_rl,  w_rr]
%  Road input enters only through tyre springs at wheel acceleration rows

Bw = zeros(14,4);
Bw(8,1)  = kt_fl/Mufl;
Bw(10,2) = kt_fr/Mufr;
Bw(12,3) = kt_rl/Murl;
Bw(14,4) = kt_rr/Murr;

%% ── ASSEMBLE OUTPUT MATRIX C (7x14) ───────────────────────────────────
%  Outputs:
%   y1 = z_s
%   y2 = theta
%   y3 = phi
%   y4 = z_{s,fl} - z_ufl  =  z_s + a*theta + hf*phi - z_ufl
%   y5 = z_{s,fr} - z_ufr  =  z_s + a*theta - hf*phi - z_ufr
%   y6 = z_{s,rl} - z_url  =  z_s - b*theta + hr*phi - z_url
%   y7 = z_{s,rr} - z_urr  =  z_s - b*theta - hr*phi - z_urr

C = zeros(7,14);
C(1,1)  =  1;                                          % y1 = z_s
C(2,3)  =  1;                                          % y2 = theta
C(3,5)  =  1;                                          % y3 = phi
C(4,1)  =  1; C(4,3)  =  a;  C(4,5)  =  hf; C(4,7)  = -1;  % y4
C(5,1)  =  1; C(5,3)  =  a;  C(5,5)  = -hf; C(5,9)  = -1;  % y5
C(6,1)  =  1; C(6,3)  = -b;  C(6,5)  =  hr; C(6,11) = -1;  % y6
C(7,1)  =  1; C(7,3)  = -b;  C(7,5)  = -hr; C(7,13) = -1;  % y7

Du = zeros(7,4);   % no direct feedthrough from u
Dw = zeros(7,4);   % no direct feedthrough from w

fprintf('\nSystem matrices assembled:\n');
fprintf('  A  : %dx%d\n', size(A,1),  size(A,2));
fprintf('  Bu : %dx%d\n', size(Bu,1), size(Bu,2));
fprintf('  Bw : %dx%d\n', size(Bw,1), size(Bw,2));
fprintf('  C  : %dx%d\n', size(C,1),  size(C,2));
fprintf('  Du : %dx%d  (zero feedthrough)\n', size(Du,1), size(Du,2));
fprintf('  Dw : %dx%d  (zero feedthrough)\n', size(Dw,1), size(Dw,2));

% Save workspace for use by other scripts
save('suspension_params.mat');
fprintf('\nWorkspace saved to suspension_params.mat\n');
