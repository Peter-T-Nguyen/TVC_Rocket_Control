%% Controller + Observer Design with LQR
clear; clc; close all;

matricies = load("state_space_matricies.mat");
A = matricies.A;
B = matricies.B;
C = matricies.C;

% State: [x y z vx vy vz ex ey ez p q r]
Q = diag([ ...
    0.05, 0.05,  2.0, ...   % x,  y,  z       (z heavier to reduce dip)
    0.01, 0.01,  0.5, ...   % vx, vy, vz
    100,  100,  80,  ...    % ex, ey, ez      (don't tilt, don't yaw!)
    30,   30,   20]);       % p,  q,  r       (damp angular rates)

% Inputs: [alpha_x, alpha_y, T_main, T_rcs]
R = diag([ 1.0, 1.0, 0.2, 0.3]);

% LQR gain
K = lqr(A, B, Q, R);

poles_desired_L = 2 * eig(A - B*K);
L = place(A', C', poles_desired_L).';

At = [ A,         -B*K;
       L*C,  A - B*K - L*C ];

Bt = [ B;
       B ];

Ct = [ C, zeros(size(C)) ];
Dt = 0;

cl_sys = ss(At, Bt, Ct, Dt);

% DC gain prefilter
tf_cl  = tf(cl_sys);
dc_gain = evalfr(tf_cl,0);
dc_gain = pinv(dc_gain);

Controlled_System = ss(At, Bt*dc_gain, Ct, Dt);

save('observer_Controller_Sys','Controlled_System','K','L');

