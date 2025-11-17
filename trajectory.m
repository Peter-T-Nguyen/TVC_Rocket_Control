%% 3D Rocket Animation from Linear Model (no actuator saturation)
clear; clc; close all;

%% --- Load closed-loop system ---
S = load("observer_Controller_Sys.mat");
cl_sys = S.Controlled_System;      % 24-state [x; xhat] system

A_cl = cl_sys.A;
B_cl = cl_sys.B;
C_cl = cl_sys.C;
D_cl = cl_sys.D;

%% --- Time vector ---
Ts = 0.025;                % 50 Hz
t_seg = 5;                 % seconds per waypoint
num_seg = 3;               % number of segments / waypoints
t = 0:Ts:(num_seg*t_seg);
N = numel(t);

%% --- Define waypoints [x y z] ---
waypoints = [...
    10   10  50;   % WP1
    20    0  70;   % WP2
     0   -5   40];  % WP3
% size(waypoints) = [num_seg x 3]

% Attitude error references: keep zero (upright)
ex_ref = 0;
ey_ref = 0;
ez_ref = 0;

%% --- Build reference input u(t) for all time steps ---
u = zeros(N, 6);   % [x_ref y_ref z_ref ex_ref ey_ref ez_ref]

for k = 1:N
    tk = t(k);
    
    % Figure out which segment we're in: 0–5s → seg1, 5–10s → seg2, etc.
    seg_idx = floor(tk / t_seg) + 1;
    if seg_idx > num_seg
        seg_idx = num_seg;
    end
    
    % Use that waypoint as the reference for this time step
    x_ref = waypoints(seg_idx, 1);
    y_ref = waypoints(seg_idx, 2);
    z_ref = waypoints(seg_idx, 3);
    
    u(k,:) = [x_ref, y_ref, z_ref, ex_ref, ey_ref, ez_ref];
end

%% --- Simulate closed loop (good IC: xhat(0)=x(0)=0) ---
x0_aug = zeros(24,1);
[y, ~, x_aug] = lsim(cl_sys, u, t, x0_aug);

% Outputs (true plant outputs)
% assuming: [x, y, z, ex, ey, ez]
x_pos = y(:,1);
y_pos = y(:,2);
z_pos = y(:,3);

ex = y(:,4);
ey = y(:,5);
ez = y(:,6);

% ... (everything below here: rocket geometry, figure, animation loop)


%% --- Build rocket geometry in body frame ---
rocket_radius = 0.2;   % m
rocket_length = 1.5;   % m
n_c = 20;
n_z    = 10;

[theta_c, z_c] = meshgrid( linspace(0,2*pi,n_c), linspace(0,rocket_length,n_z) );
Xb = rocket_radius * cos(theta_c);   % body-frame cylinder
Yb = rocket_radius * sin(theta_c);
Zb = z_c;

% Body axes in body frame (arrows from origin)
axis_len = 0.5;
ex_b = [axis_len; 0; 0];
ey_b = [0; axis_len; 0];
ez_b = [0; 0; axis_len];


%% --- Figure setup ---
figure('Color','k');
ax = axes('Projection','perspective');
axis equal
grid on
hold on
xlabel('X [m]'); ylabel('Y [m]'); zlabel('Z [m]');
title('3D Rocket Linear Model Animation','Color','w');

ax.XColor = 'w'; ax.YColor = 'w'; ax.ZColor = 'w';
ax.GridColor = [0.3 0.3 0.3];

% Pre-create graphics objects for speed
rocket_surf = surf(nan(size(Xb)), nan(size(Yb)), nan(size(Zb)), ...
                   'FaceColor',[0.8 0.8 0.8], 'EdgeColor','none');

hx = quiver3(0,0,0,0,0,0,'r','LineWidth',2); % body x-axis
hy = quiver3(0,0,0,0,0,0,'g','LineWidth',2); % body y-axis
hz = quiver3(0,0,0,0,0,0,'b','LineWidth',2); % body z-axis

light('Position',[5 5 10],'Style','infinite');
campos([15 15 8]);
camtarget([5 5 3]);
camup([0 0 1]);

% helper for skew-symmetric matrix
skew = @(v)[   0   -v(3)  v(2);
              v(3)   0   -v(1);
             -v(2)  v(1)   0 ];



%% --- Animation loop ---
for k = 1:N
    % Position
    pk = [x_pos(k); y_pos(k); z_pos(k)];
    
    % Attitude error vector (treated as rotation vector)
    ek = [ex(k); ey(k); ez(k)];
    ang = norm(ek);
    if ang < 1e-6
        R = eye(3);
    else
        k_hat = ek / ang;
        Kx = skew(k_hat);
        R = eye(3) + sin(ang)*Kx + (1-cos(ang))*(Kx^2);
    end
    
    % Rotate cylinder vertices
    XYZo = [Xb(:)'; Yb(:)'; Zb(:)'];            % 3 x (npts)
    XYZw = R*XYZo + pk;                         % 3 x npts
    Xw = reshape(XYZw(1,:), size(Xb));
    Yw = reshape(XYZw(2,:), size(Yb));
    Zw = reshape(XYZw(3,:), size(Zb));
    
    set(rocket_surf, 'XData', Xw, 'YData', Yw, 'ZData', Zw);
    
    % Rotate and translate body axes
    ex_w = R*ex_b;
    ey_w = R*ey_b;
    ez_w = R*ez_b;
    
    set(hx, 'XData', pk(1), 'YData', pk(2), 'ZData', pk(3), ...
            'UData', ex_w(1), 'VData', ex_w(2), 'WData', ex_w(3));
    set(hy, 'XData', pk(1), 'YData', pk(2), 'ZData', pk(3), ...
            'UData', ey_w(1), 'VData', ey_w(2), 'WData', ey_w(3));
    set(hz, 'XData', pk(1), 'YData', pk(2), 'ZData', pk(3), ...
            'UData', ez_w(1), 'VData', ez_w(2), 'WData', ez_w(3));
    
    % update axes limits to follow rocket
    margin = 2;
    xlim([min(x_pos)-margin, max(x_pos)+margin]);
    ylim([min(y_pos)-margin, max(y_pos)+margin]);
    zlim([0, max(z_pos)+margin]);
    
    drawnow;
end
