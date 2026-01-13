% Define plate thickness coordinate
syms z

% Compute displacement components u and v
u_c_x = -z * diff(w_c_xy, x);
v_c_y = -z * diff(w_c_xy, y);

% Compute strain components
epsilon_c_xx = diff(u_c_x, x);
epsilon_c_yy = diff(v_c_y, y);
gamma_c_xy = diff(u_c_x, y) + diff(v_c_y, x);

% Compute stress components
sigmac_xx = E * (epsilon_c_xx + neu * epsilon_c_yy) / (1 - neu^2);
sigmac_yy = E * (epsilon_c_yy + neu * epsilon_c_xx) / (1 - neu^2);
sigmac_xy = 0.5 * E * gamma_c_xy / (1 + neu);

% Compute von Mises stress
sigmac_vm = sqrt(sigmac_xx^2 + sigmac_yy^2 - sigmac_xx * sigmac_yy + 3 * sigmac_xy^2);

% Convert to function handles for evaluation
sigmac_vm_func = matlabFunction(sigmac_vm, 'Vars', [x, y, z]);

% Generate grid for stress visualization
Z = t / 2; % Evaluate at top surface
sigmac_vm_values = sigmac_vm_func(X, Y, Z);

% Plot von Mises stress contour
figure;
contourf(X, Y, sigmac_vm_values, 20, 'LineColor', 'none');
colorbar;
xlabel('x (m)');
ylabel('y (m)');
title('Von Mises Stress Contour');

% Compute strain energy density function
strain_energy_density_c = 0.5 * (sigmac_xx * epsilon_c_xx + sigmac_yy * epsilon_c_yy + sigmac_xy * 0.5 * gamma_c_xy);

% Integrate over volume to compute total strain energy
U_c = int(int(int(strain_energy_density_c, z, -t/2, t/2), x, 0, a), y, 0, b);
U_num_c = double(U_c); % Convert to numerical value

% Display the total strain energy
fprintf('Total strain energy in the plate: %.6f J\n', U_num_c);

%% Plot sigma_xx, sigma_yy, sigma_xy vs. z at (x,y) = (0.25,0.25) INDIVIDUALLY

% Convert stress components to function handles
sigmac_xx_func = matlabFunction(sigmac_xx, 'Vars', [x, y, z]);
sigmac_yy_func = matlabFunction(sigmac_yy, 'Vars', [x, y, z]);
sigmac_xy_func = matlabFunction(sigmac_xy, 'Vars', [x, y, z]);

% Define z range from -t/2 to t/2
z_vals = linspace(-t/2, t/2, 100);

% Evaluate stress at (x, y) = (0.25, 0.25)
x_target = 0.25;
y_target = 0.25;

sigmaxxc_vals = sigmac_xx_func(x_target, y_target, z_vals);
sigmayyc_vals = sigmac_yy_func(x_target, y_target, z_vals);
sigmaxyc_vals = sigmac_xy_func(x_target, y_target, z_vals);

% Plot sigma_xx vs z
figure;
plot(z_vals, sigmaxxc_vals, 'r', 'LineWidth', 2);
xlabel('z (m)');
ylabel('\sigma_{xx} (Pa)');
title('\sigma_{xx} vs. z at (x, y) = (0.25, 0.25)');
grid on;

% Plot sigma_yy vs z
figure;
plot(z_vals, sigmayyc_vals, 'b', 'LineWidth', 2);
xlabel('z (m)');
ylabel('\sigma_{yy} (Pa)');
title('\sigma_{yy} vs. z at (x, y) = (0.25, 0.25)');
grid on;

% Plot sigma_xy vs z
figure;
plot(z_vals, sigmaxyc_vals, 'g', 'LineWidth', 2);
xlabel('z (m)');
ylabel('\sigma_{xy} (Pa)');
title('\sigma_{xy} vs. z at (x, y) = (0.25, 0.25)');
grid on;

%% Plot u and v displacement contours

% Convert displacement functions to function handles
u_c_x_func = matlabFunction(u_c_x, 'Vars', [x, y, z]);
v_c_y_func = matlabFunction(v_c_y, 'Vars', [x, y, z]);

% Compute displacements at the mid-plane (z = 0)
Z_mid = t/2;
u_c_x_values = u_c_x_func(X, Y, Z_mid);
v_c_y_values = v_c_y_func(X, Y, Z_mid);

% Plot u displacement contour
figure;
contourf(X, Y, u_c_x_values, 20, 'LineColor', 'none');
colorbar;
xlabel('x (m)');
ylabel('y (m)');
title('Displacement u Contour on top surface');

% Plot v displacement contour
figure;
contourf(X, Y, v_c_y_values, 20, 'LineColor', 'none');
colorbar;
xlabel('x (m)');
ylabel('y (m)');
title('Displacement v Contour on top surface');

% Compute the derivatives of normal and shear stress components
d_sigmac_xx_dx = diff(sigmac_xx, x);
d_sigmac_xy_dy = diff(sigmac_xy, y);
d_sigmac_yy_dy = diff(sigmac_yy, y);
d_sigmac_xy_dx = diff(sigmac_xy, x);

% Compute sigmazx and sigmazy using integration
sigmac_zx = -int(d_sigmac_xx_dx + d_sigmac_xy_dy, z, -t/2, z);
sigmac_zy = -int(d_sigmac_yy_dy + d_sigmac_xy_dx, z, -t/2, z);

% Compute the derivative terms for sigmazz
d_sigmac_yz_dy = diff(sigmac_zy, y);
d_sigmac_xz_dx = diff(sigmac_zx, x);

% Compute sigmazz using integration
sigmac_zz = -int(d_sigmac_yz_dy + d_sigmac_xz_dx, z, -t/2, z);

% Convert stress components to function handles
sigmac_zx_func = matlabFunction(sigmac_zx, 'Vars', [x, y, z]);
sigmac_zy_func = matlabFunction(sigmac_zy, 'Vars', [x, y, z]);
sigmac_zz_func = matlabFunction(sigmac_zz, 'Vars', [x, y, z]);

% Evaluate stresses at (x, y) = (0.25, 0.25)
sigmac_zx_vals = sigmac_zx_func(x_target, y_target, z_vals);
sigmac_zy_vals = sigmac_zy_func(x_target, y_target, z_vals);
sigmac_zz_vals = sigmac_zz_func(x_target, y_target, z_vals);

% Plot sigma_zx vs z
figure;
plot(z_vals, sigmac_zx_vals, 'm', 'LineWidth', 2);
xlabel('z (m)');
ylabel('\sigma_{zx} (Pa)');
title('\sigma_{zx} vs. z at (x, y) = (0.25, 0.25)');
grid on;

% Plot sigma_zy vs z
figure;
plot(z_vals, sigmac_zy_vals, 'c', 'LineWidth', 2);
xlabel('z (m)');
ylabel('\sigma_{zy} (Pa)');
title('\sigma_{zy} vs. z at (x, y) = (0.25, 0.25)');
grid on;

% Plot sigma_zz vs z
figure;
plot(z_vals, sigmac_zz_vals, 'k', 'LineWidth', 2);
xlabel('z (m)');
ylabel('\sigma_{zz} (Pa)');
title('\sigma_{zz} vs. z at (x, y) = (0.25, 0.25)');
grid on;
