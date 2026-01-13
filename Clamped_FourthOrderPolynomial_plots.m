% Define plate thickness coordinate
syms z

% Compute displacement components u and v
u_c_p4_x = -z * diff(w_c_p4_xy, x);
v_c_p4_y = -z * diff(w_c_p4_xy, y);

% Compute strain components
epsilon_c_p4_xx = diff(u_c_p4_x, x);
epsilon_c_p4_yy = diff(v_c_p4_y, y);
gamma_c_p4_xy = diff(u_c_p4_x, y) + diff(v_c_p4_y, x);

% Compute stress components
sigma_c_p4_xx = E * (epsilon_c_p4_xx + neu * epsilon_c_p4_yy) / (1 - neu^2);
sigma_c_p4_yy = E * (epsilon_c_p4_yy + neu * epsilon_c_p4_xx) / (1 - neu^2);
sigma_c_p4_xy = 0.5 * E * gamma_c_p4_xy / (1 + neu);

% Compute von Mises stress
sigma_c_p4_vm = sqrt(sigma_c_p4_xx^2 + sigma_c_p4_yy^2 - sigma_c_p4_xx * sigma_c_p4_yy + 3 * sigma_c_p4_xy^2);

% Convert to function handles for evaluation
sigma_c_p4_vm_func = matlabFunction(sigma_c_p4_vm, 'Vars', [x, y, z]);

% Generate grid for stress visualization
Z = t / 2; % Evaluate at top surface
sigma_c_p4_vm_values = sigma_c_p4_vm_func(X, Y, Z);

% Plot von Mises stress contour
figure;
contourf(X, Y, sigma_c_p4_vm_values, 20, 'LineColor', 'none');
colorbar;
xlabel('x (m)');
ylabel('y (m)');
title('Von Mises Stress Contour');

% Compute strain energy density function
strain_energy_density_c_fourth_order = 0.5 * (sigma_c_p4_xx * epsilon_c_p4_xx + sigma_c_p4_yy * epsilon_c_p4_yy + sigma_c_p4_xy * 0.5 * gamma_c_p4_xy);

% Integrate over volume to compute total strain energy
U_c_p4 = int(int(int(strain_energy_density_c_fourth_order, z, -t/2, t/2), x, 0, a), y, 0, b);
U_c_p4_num = double(U_c_p4); % Convert to numerical value

% Display the total strain energy
fprintf('Total strain energy in the plate: %.6f J\n', U_c_p4_num);

%% Plot sigma_xx, sigma_yy, sigma_xy vs. z at (x,y) = (0.20,0.20) 

% Convert stress components to function handles
sigma_c_p4_xx_func = matlabFunction(sigma_c_p4_xx, 'Vars', [x, y, z]);
sigma_c_p4_yy_func = matlabFunction(sigma_c_p4_yy, 'Vars', [x, y, z]);
sigma_c_p4_xy_func = matlabFunction(sigma_c_p4_xy, 'Vars', [x, y, z]);

% Define z range from -t/2 to t/2
z_vals = linspace(-t/2, t/2, 100);

% Evaluate stress at (x, y) = (0.20, 0.20)
x_target = 0.20;
y_target = 0.20;

sigma_c_p4_xx_vals = sigma_c_p4_xx_func(x_target, y_target, z_vals);
sigma_c_p4_yy_vals = sigma_c_p4_yy_func(x_target, y_target, z_vals);
sigma_c_p4_xy_vals = sigma_c_p4_xy_func(x_target, y_target, z_vals);

% Plot sigma_xx vs z
figure;
plot(z_vals, sigma_c_p4_xx_vals, 'r', 'LineWidth', 2);
xlabel('z (m)');
ylabel('\sigma_{xx} (Pa)');
title('\sigma_{xx} vs. z at (x, y) = (0.20, 0.20)');
grid on;

% Plot sigma_yy vs z
figure;
plot(z_vals, sigma_c_p4_yy_vals, 'b', 'LineWidth', 2);
xlabel('z (m)');
ylabel('\sigma_{yy} (Pa)');
title('\sigma_{yy} vs. z at (x, y) = (0.20, 0.20)');
grid on;

% Plot sigma_xy vs z
figure;
plot(z_vals, sigma_c_p4_xy_vals, 'g', 'LineWidth', 2);
xlabel('z (m)');
ylabel('\sigma_{xy} (Pa)');
title('\sigma_{xy} vs. z at (x, y) = (0.20, 0.20)');
grid on;

%% Plot u and v displacement contours

% Convert displacement functions to function handles
u_c_p4_x_func = matlabFunction(u_c_p4_x, 'Vars', [x, y, z]);
v_c_p4_y_func = matlabFunction(v_c_p4_y, 'Vars', [x, y, z]);

% Compute displacements at the mid-plane (z = 0)
Z_mid = t/2;
u_c_p4_x_values = u_c_p4_x_func(X, Y, Z_mid);
v_c_p4_y_values = v_c_p4_y_func(X, Y, Z_mid);

% Plot u displacement contour
figure;
contourf(X, Y, u_c_p4_x_values, 20, 'LineColor', 'none');
colorbar;
xlabel('x (m)');
ylabel('y (m)');
title('Displacement u Contour on top surface');

% Plot v displacement contour
figure;
contourf(X, Y, v_c_p4_y_values, 20, 'LineColor', 'none');
colorbar;
xlabel('x (m)');
ylabel('y (m)');
title('Displacement v Contour on top surface');

% Compute the derivatives of normal and shear stress components
d_sigmaxx_c_p4_dx = diff(sigma_c_p4_xx, x);
d_sigmaxy_c_p4_dy = diff(sigma_c_p4_xy, y);
d_sigmayy_c_p4_dy = diff(sigma_c_p4_yy, y);
d_sigmaxy_c_p4_dx = diff(sigma_c_p4_xy, x);

% Compute sigmazx and sigmazy using integration
sigma_c_p4_zx = -int(d_sigmaxx_c_p4_dx + d_sigmaxy_c_p4_dy, z, -t/2, z);
sigma_c_p4_zy = -int(d_sigmayy_c_p4_dy + d_sigmaxy_c_p4_dx, z, -t/2, z);

% Compute the derivative terms for sigmazz
d_sigmayz_c_p4_dy = diff(sigma_c_p4_zy, y);
d_sigmaxz_c_p4_dx = diff(sigma_c_p4_zx, x);

% Compute sigmazz using integration
sigma_c_p4_zz = -int(d_sigmayz_c_p4_dy + d_sigmaxz_c_p4_dx, z, -t/2, z);

% Convert stress components to function handles
sigma_c_p4_zx_func = matlabFunction(sigma_c_p4_zx, 'Vars', [x, y, z]);
sigma_c_p4_zy_func = matlabFunction(sigma_c_p4_zy, 'Vars', [x, y, z]);
sigma_c_p4_zz_func = matlabFunction(sigma_c_p4_zz, 'Vars', [x, y, z]);

% Evaluate stresses at (x, y) = (0.25, 0.25)
sigma_ss_zx_vals = sigma_c_p4_zx_func(x_target, y_target, z_vals);
sigma_ss_zy_vals = sigma_c_p4_zy_func(x_target, y_target, z_vals);
sigma_ss_zz_vals = sigma_c_p4_zz_func(x_target, y_target, z_vals);

% Plot sigma_zx vs z
figure;
plot(z_vals, sigma_ss_zx_vals, 'm', 'LineWidth', 2);
xlabel('z (m)');
ylabel('\sigma_{zx} (Pa)');
title('\sigma_{zx} vs. z at (x, y) = (0.20, 0.20)');
grid on;

% Plot sigma_zy vs z
figure;
plot(z_vals, sigma_ss_zy_vals, 'c', 'LineWidth', 2);
xlabel('z (m)');
ylabel('\sigma_{zy} (Pa)');
title('\sigma_{zy} vs. z at (x, y) = (0.20, 0.20)');
grid on;

% Plot sigma_zz vs z
figure;
plot(z_vals, sigma_ss_zz_vals, 'k', 'LineWidth', 2);
xlabel('z (m)');
ylabel('\sigma_{zz} (Pa)');
title('\sigma_{zz} vs. z at (x, y) = (0.20, 0.20)');
grid on;
