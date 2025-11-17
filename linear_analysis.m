%% Analysis of Linear System 

clear; clc; close all;

% Controller + Observer System
Controlled_System = load("observer_Controller_Sys.mat");
controller_Observer_System = Controlled_System.Controlled_System;

t = 0:0.01:10;
N = numel(t);

desired_X   = 10;
desired_Y   = 10;
desired_Z   = 5;
desired_Q_x = 0;
desired_Q_y = 0;
desired_Q_z = 0;

% Reference inputs: [x_ref, y_ref, z_ref, e_x_ref, e_y_ref, e_z_ref]
u = [ones(N,1)*desired_X, ...
     ones(N,1)*desired_Y, ...
     ones(N,1)*desired_Z, ...
     ones(N,1)*desired_Q_x, ...
     ones(N,1)*desired_Q_y, ...
     ones(N,1)*desired_Q_z];

% --- Controller + observer (good initial estimate: xhat(0)=x(0)=0) ---
x0_aug = zeros(24,1);    % [x; xhat]
[y_obs, ~] = lsim(controller_Observer_System, u, t, x0_aug);

% --- Controller + observer with bad initial state estimate ---
l_err = 1;
x0_aug_err = [ zeros(12,1);           % true state
               l_err*ones(12,1) ];    % observer state error on all states

[y_obs_err, ~] = lsim(controller_Observer_System, u, t, x0_aug_err);

% Extract position outputs
x_obs      = y_obs(:,1);      y_obs_out      = y_obs(:,2);      z_obs      = y_obs(:,3);
x_obs_err  = y_obs_err(:,1);  y_obs_err_out  = y_obs_err(:,2);  z_obs_err  = y_obs_err(:,3);

% Extract attitude error outputs (e_x, e_y, e_z)
ex_obs      = y_obs(:,4);     ey_obs      = y_obs(:,5);     ez_obs      = y_obs(:,6);
ex_obs_err  = y_obs_err(:,4); ey_obs_err  = y_obs_err(:,5); ez_obs_err  = y_obs_err(:,6);

%% --- Position plots ---
figure;
subplot(3,1,1);
hold on
title('X coordinate response')
plot(t, x_obs, '--')
plot(t, x_obs_err)
yline(desired_X)
ylabel('x [m]')

subplot(3,1,2);
hold on
title('Y coordinate response')
plot(t, y_obs_out, '--')
plot(t, y_obs_err_out)
yline(desired_Y)
ylabel('y [m]')

subplot(3,1,3);
hold on
title('Z coordinate response')
plot(t, z_obs, '--')
plot(t, z_obs_err)
yline(desired_Z)
ylabel('z [m]')
xlabel('Time [s]')

legend('Controller+Observer', 'Controller+Observer w/ Error', ...
       'Location','southeast');
sgtitle('3D Rocket Linear Position Tracking Responses')

%% --- Attitude error plots ---
figure;
subplot(3,1,1);
hold on
title('Attitude Error e_x')
plot(t, ex_obs, '--')
plot(t, ex_obs_err)
yline(0)
ylabel('e_x [rad]')

subplot(3,1,2);
hold on
title('Attitude Error e_y')
plot(t, ey_obs, '--')
plot(t, ey_obs_err)
yline(0)
ylabel('e_y [rad]')

subplot(3,1,3);
hold on
title('Attitude Error e_z')
plot(t, ez_obs, '--')
plot(t, ez_obs_err)
yline(0)
ylabel('e_z [rad]')
xlabel('Time [s]')

legend('Controller+Observer', 'Controller+Observer w/ Error', ...
       'Location','southeast');
sgtitle('3D Rocket Attitude Error Responses')

