clear; clc; close all;
syms x y z x_dot y_dot z_dot
syms q_w q_x q_y q_z p q r
syms alpha_x alpha_y T_main T_rcs 

% constants
l_main = [0; 0; -0.61966806];  % m
l_rcs = .15;                   % m
m = 17.026;                    % kg
I = diag([3.518, .029, 3.518]);
g = 9.81;                      % m/s^2

% --- symbolic gimbal rotation (XYZ with yaw=0) ---
R_x = [ 1,            0,             0;
        0,  cos(alpha_x), -sin(alpha_x);
        0,  sin(alpha_x),  cos(alpha_x)];

R_y = [ cos(alpha_y), 0, sin(alpha_y);
        0,           1,           0;
       -sin(alpha_y), 0, cos(alpha_y)];

R_gimbal = R_x * R_y;          % 'XYZ' with zero yaw
t_main   = R_gimbal * l_main;  % thrust line in engine frame

% --- thrust in engine frame ---
F_main_body = -T_main * t_main / 0.61966806;

% --- rotate by symbolic quaternion to (say) body/world frame ---
% Use rotation matrix from quaternion (scalar-first, q = [q_w q_x q_y q_z])
s = q_w^2 + q_x^2 + q_y^2 + q_z^2;   % allows non-unit symbolic quaternions
R_q = [ ( q_w^2+q_x^2-q_y^2-q_z^2), 2*(q_x*q_y - q_w*q_z),   2*(q_x*q_z + q_w*q_y);
        2*(q_x*q_y + q_w*q_z),      ( q_w^2-q_x^2+q_y^2-q_z^2), 2*(q_y*q_z - q_w*q_x);
        2*(q_x*q_z - q_w*q_y),      2*(q_y*q_z + q_w*q_x),   ( q_w^2-q_x^2-q_y^2+q_z^2) ];
R_q = R_q / s;   % normalize if quaternion isn't unit

% Rotate force
F_main_world = R_q * F_main_body;

% gravity direction (choose convention; here +z up):
g_vec = [0; 0; -g];

% translational dynamics (symbolic)
v_dot = (1/m) * F_main_world + g_vec;

big_omega = [0, -p, -q, -r;
             p, 0, r, -q;
             q, -r, 0, p;
             r, q, -p, 0];

quat = [q_w; q_x; q_y; q_z];
quat_dot = 1/2 * big_omega * quat;

M_rcs_body = [0;0; l_rcs*T_rcs];
omega_body = [p;q;r];

omega_dot_body = I\(cross(l_main, F_main_body) + M_rcs_body-cross(omega_body, (I*omega_body)));

L = [x_dot;
     y_dot;
     z_dot;
     v_dot(1);
     v_dot(2);
     v_dot(3);
     quat_dot(1);
     quat_dot(2);
     quat_dot(3);
     quat_dot(4);
     omega_dot_body(1);
     omega_dot_body(2);
     omega_dot_body(3)];

state_vec = [x; y; z; x_dot; y_dot; z_dot; q_w; q_x; q_y; q_z; p; q; r];

v = jacobian(L, state_vec);
A_unred = subs(v, [x y z x_dot y_dot z_dot q_w q_x q_y q_z p q r alpha_x alpha_y T_main T_rcs], [0 0 0 0 0 0 1 0 0 0 0 0 0 0 0 (m*g) 0]);

u_vec = [alpha_x; alpha_y; T_main; T_rcs];

u = jacobian(L, u_vec);
B_unred = subs(u, [x y z x_dot y_dot z_dot q_w q_x q_y q_z p q r alpha_x alpha_y T_main T_rcs], [0 0 0 0 0 0 1 0 0 0 0 0 0 0 0 (m*g) 0]);

keep_idx = [1:6, 8:13];   % indices in the original 13x1 state

A_red = A_unred(keep_idx, keep_idx);   % 12x12
B_red = B_unred(keep_idx, :);          % 12 x 4

% Now define new attitude-error states:
% e = 2 * [q_x; q_y; q_z], so old states = S * new states
% old_red = [pos,vel,qx,qy,qz,rates] = S * [pos,vel,e,rates]
S = diag([1,1,1,1,1,1, 1/2,1/2,1/2, 1,1,1]);   % x_old = S * x_err
S_inv = diag([1,1,1,1,1,1, 2,2,2, 1,1,1]);     % x_err = S_inv * x_old

% Similarity transform: x_err_dot = A_err x_err + B_err u
A_err = S_inv * A_red * S;
B_err = S_inv * B_red;

% --------- OUTPUT MATRIX USING QUATERNION ERROR ---------
% Let's output: [x; y; z; e_x; e_y; e_z]
C = zeros(6, 12);
C(1,1) = 1;   % x
C(2,2) = 1;   % y
C(3,3) = 1;   % z
C(4,7) = 1;   % e_x (2*q_x)
C(5,8) = 1;   % e_y
C(6,9) = 1;   % e_z

% --------- CONTROLLABILITY / OBSERVABILITY CHECKS ---------
wc = ctrb(A_err, B_err);
if rank(wc) == size(A_err,1)
    disp('Reduced error system is reachable');
else
    fprintf('Controllability rank = %d (of 12)\n', rank(wc));
end

wo = obsv(A_err, C);
if rank(wo) == size(A_err,1)
    disp('Reduced error system is observable');
else
    fprintf('Observability rank = %d (of 12)\n', rank(wo));
end

% Convert to numeric double
A = double(A_err);
B = double(B_err);
C = double(C);

save('state_space_matricies','A', 'B', 'C');

