% Define plate thickness coordinate
syms z

% Compute displacement components u and v
u_x = -z * diff(w_xy, x);
v_y = -z * diff(w_xy, y);

% Compute strain components
epsilon_xx = diff(u_x, x);
epsilon_yy = diff(v_y, y);
gamma_xy = diff(u_x, y) + diff(v_y, x);

% Compute stress components
sigmaxx = E * (epsilon_xx + neu * epsilon_yy) / (1 - neu^2);
sigmayy = E * (epsilon_yy + neu * epsilon_xx) / (1 - neu^2);
sigmaxy = 0.5 * E * gamma_xy / (1 + neu);

% Compute von Mises stress
sigma_vm = sqrt(sigmaxx^2 + sigmayy^2 - sigmaxx * sigmayy + 3 * sigmaxy^2);

% Convert to function handles for evaluation
sigma_vm_func = matlabFunction(sigma_vm, 'Vars', [x, y, z]);

% Generate grid for stress visualization
Z = t / 2; % Evaluate at top surface
sigma_vm_values = sigma_vm_func(X, Y, Z);

% Plot von Mises stress contour
figure;
contourf(X, Y, sigma_vm_values, 20, 'LineColor', 'none');
colorbar;
xlabel('x (m)');
ylabel('y (m)');
title('Von Mises Stress Contour');

% Compute strain energy density function
strain_energy_density = 0.5 * (sigmaxx * epsilon_xx + sigmayy * epsilon_yy + sigmaxy * 0.5 * gamma_xy);

% Integrate over volume to compute total strain energy
U = int(int(int(strain_energy_density, z, -t/2, t/2), x, 0, a), y, 0, b);
U_num = double(U); % Convert to numerical value

% Display the total strain energy
fprintf('Total strain energy in the plate: %.6f J\n', U_num);

%% Plot sigma_xx, sigma_yy, sigma_xy vs. z at (x,y) = (0.25,0.25) INDIVIDUALLY

% Convert stress components to function handles
sigmaxx_func = matlabFunction(sigmaxx, 'Vars', [x, y, z]);
sigmayy_func = matlabFunction(sigmayy, 'Vars', [x, y, z]);
sigmaxy_func = matlabFunction(sigmaxy, 'Vars', [x, y, z]);

% Define z range from -t/2 to t/2
z_vals = linspace(-t/2, t/2, 100);

% Evaluate stress at (x, y) = (0.25, 0.25)
x_target = 0.25;
y_target = 0.25;

sigmaxx_vals = sigmaxx_func(x_target, y_target, z_vals);
sigmayy_vals = sigmayy_func(x_target, y_target, z_vals);
sigmaxy_vals = sigmaxy_func(x_target, y_target, z_vals);

% Plot sigma_xx vs z
figure;
plot(z_vals, sigmaxx_vals, 'r', 'LineWidth', 2);
xlabel('z (m)');
ylabel('\sigma_{xx} (Pa)');
title('\sigma_{xx} vs. z at (x, y) = (0.25, 0.25)');
grid on;

% Plot sigma_yy vs z
figure;
plot(z_vals, sigmayy_vals, 'b', 'LineWidth', 2);
xlabel('z (m)');
ylabel('\sigma_{yy} (Pa)');
title('\sigma_{yy} vs. z at (x, y) = (0.25, 0.25)');
grid on;

% Plot sigma_xy vs z
figure;
plot(z_vals, sigmaxy_vals, 'g', 'LineWidth', 2);
xlabel('z (m)');
ylabel('\sigma_{xy} (Pa)');
title('\sigma_{xy} vs. z at (x, y) = (0.25, 0.25)');
grid on;

%% Plot u and v displacement contours

% Convert displacement functions to function handles
u_x_func = matlabFunction(u_x, 'Vars', [x, y, z]);
v_y_func = matlabFunction(v_y, 'Vars', [x, y, z]);

% Compute displacements at the mid-plane (z = 0)
Z_mid = t/2;
u_x_values = u_x_func(X, Y, Z_mid);
v_y_values = v_y_func(X, Y, Z_mid);

% Plot u displacement contour
figure;
contourf(X, Y, u_x_values, 20, 'LineColor', 'none');
colorbar;
xlabel('x (m)');
ylabel('y (m)');
title('Displacement u Contour on top surface');

% Plot v displacement contour
figure;
contourf(X, Y, v_y_values, 20, 'LineColor', 'none');
colorbar;
xlabel('x (m)');
ylabel('y (m)');
title('Displacement v Contour on top surface');

% Compute the derivatives of normal and shear stress components
d_sigmaxx_dx = diff(sigmaxx, x);
d_sigmaxy_dy = diff(sigmaxy, y);
d_sigmayy_dy = diff(sigmayy, y);
d_sigmaxy_dx = diff(sigmaxy, x);

% Compute sigmazx and sigmazy using integration
sigmazx = -int(d_sigmaxx_dx + d_sigmaxy_dy, z, -t/2, z);
sigmazy = -int(d_sigmayy_dy + d_sigmaxy_dx, z, -t/2, z);

% Compute the derivative terms for sigmazz
d_sigmayz_dy = diff(sigmazy, y);
d_sigmaxz_dx = diff(sigmazx, x);

% Compute sigmazz using integration
sigmazz = -int(d_sigmayz_dy + d_sigmaxz_dx, z, -t/2, z);

% Convert stress components to function handles
sigmazx_func = matlabFunction(sigmazx, 'Vars', [x, y, z]);
sigmazy_func = matlabFunction(sigmazy, 'Vars', [x, y, z]);
sigmazz_func = matlabFunction(sigmazz, 'Vars', [x, y, z]);

% Evaluate stresses at (x, y) = (0.25, 0.25)
sigmazx_vals = sigmazx_func(x_target, y_target, z_vals);
sigmazy_vals = sigmazy_func(x_target, y_target, z_vals);
sigmazz_vals = sigmazz_func(x_target, y_target, z_vals);

% Plot sigma_zx vs z
figure;
plot(z_vals, sigmazx_vals, 'm', 'LineWidth', 2);
xlabel('z (m)');
ylabel('\sigma_{zx} (Pa)');
title('\sigma_{zx} vs. z at (x, y) = (0.25, 0.25)');
grid on;

% Plot sigma_zy vs z
figure;
plot(z_vals, sigmazy_vals, 'c', 'LineWidth', 2);
xlabel('z (m)');
ylabel('\sigma_{zy} (Pa)');
title('\sigma_{zy} vs. z at (x, y) = (0.25, 0.25)');
grid on;

% Plot sigma_zz vs z
figure;
plot(z_vals, sigmazz_vals, 'k', 'LineWidth', 2);
xlabel('z (m)');
ylabel('\sigma_{zz} (Pa)');
title('\sigma_{zz} vs. z at (x, y) = (0.25, 0.25)');
grid on;
