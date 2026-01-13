clc; clear; close all;

% Given parameters
a = 0.5;  % Side length in x-direction (m)
b = 0.5;  % Side length in y-direction (m)
t = 4e-3; % Thickness of the plate (m)
q0 = 1000; % Transverse load (N/m^2)
E = 200e9; % Young's Modulus (Pa)
neu = 0.3; % Poisson's ratio
D = E * (t^3) / (12 * (1 - neu^2)); % Flexural rigidity

% Define symbolic variables for x and y
syms x y

% Define Hermite cubic and additional 4th order basis functions
l_ex = a; % Characteristic length in x
l_ey = b; % Characteristic length in y

phi_c_p4_x = [((x - a)^2 / l_ex^2) * (1 + (2/l_ex) * (x - 0));
         ((x - a)^2 / l_ex^2) * ((x - 0));
         ((x - 0)^2 / l_ex^2) * (1 - (2/l_ex) * (x - a));
         (1 / l_ex^2) * ((x - 0)^2) * (x - a);
         16 * ((x - a)^2) * ((x - 0)^2) / (l_ex^4)];

phi_c_p4_y = [((y - b)^2 / l_ey^2) * (1 + (2/l_ey) * (y - 0));
         ((y - b)^2 / l_ey^2) * ((y - 0));
         ((y - 0)^2 / l_ey^2) * (1 - (2/l_ey) * (y - b));
         (1 / l_ey^2) * ((y - 0)^2) * (y - b);
         16 * ((y - b)^2) * ((y - 0)^2) / (l_ey^4)];

% Construct basis functions phi_I(x,y) = phi_i(x) * phi_j(y)
phi_c_p4 = sym(zeros(25,1));
for i = 1:5
    for j = 1:5
        I = 5*(i-1) + j; % Global index
        phi_c_p4(I) = phi_c_p4_x(i) * phi_c_p4_y(j);
    end
end

% Compute second derivatives for moment calculations
phi_c_p4_xx = diff(phi_c_p4, x, 2);
phi_c_p4_yy = diff(phi_c_p4, y, 2);
phi_c_p4_xy = diff(diff(phi_c_p4, x), y);

% Construct stiffness matrix K_ij
K_c_p4 = sym(zeros(25,25));
for i = 1:25
    for j = 1:25
        K_c_p4(i,j) = D * int(int( ...
            phi_c_p4_xx(j) * phi_c_p4_xx(i) + phi_c_p4_yy(j) * phi_c_p4_yy(i) + ...
            neu * (phi_c_p4_xx(j) * phi_c_p4_yy(i) + phi_c_p4_yy(j) * phi_c_p4_xx(i)) + ...
            2*(1-neu) * phi_c_p4_xy(j) * phi_c_p4_xy(i), ...
            x, 0, a), y, 0, b);
    end
end

% Construct force vector F_i
F_c_p4_ = sym(zeros(25,1));
for i = 1:25
    F_c_p4_(i) = int(int(q0 * phi_c_p4(i), x, 0, a), y, 0, b);
end

% Define indices of nonzero alpha values
nonzero_alphas_c_p4 = [];
for i = 1:5
    for j = 1:5
        I = 5*(i-1) + j;
        if ~(j == 1 || j == 2)
            nonzero_alphas_c_p4 = [nonzero_alphas_c_p4, I];
        end
    end
end

% Modify K and F according to boundary conditions
K_mod_c_p4 = K_c_p4;
F_mod_c_p4 = F_c_p4_;
alpha_c_p4 = sym('alpha', [25,1]); % Symbolic alpha vector

% Apply boundary conditions: Set alpha(I) = 0 for specified indices
for k = 1:25
    if ~ismember(k, nonzero_alphas_c_p4)  % If alpha(k) must be set to zero
        alpha_c_p4(k) = 0;  % Set specified alphas to zero
        F_mod_c_p4 = F_mod_c_p4 - K_mod_c_p4(:,k) * alpha_c_p4(k); % Update force vector
        K_mod_c_p4(:, k) = 0; % Zero out column k
        K_mod_c_p4(k, :) = 0; % Zero out row k
        K_mod_c_p4(k, k) = 1; % Identity-like modification
        F_mod_c_p4(k) = alpha_c_p4(k); % Ensure right-hand side is zero
    end
end

% Convert to numerical values
K_mod_num_c_p4 = double(vpa(K_mod_c_p4, 6)); % Convert to numeric with precision
F_mod_num_c_p4 = double(vpa(F_mod_c_p4, 6)); 

% Solve for unknown alpha values
sol_num_c_p4 = K_mod_num_c_p4 \ F_mod_num_c_p4;

% Display results
disp(['Rank of K_mod: ', num2str(rank(K_mod_num_c_p4))]);
disp('Stiffness Matrix K_mod:');
disp(vpa(K_mod_num_c_p4,4)); % Display with 4 decimal places

disp('Force Vector F:');
disp(vpa(F_mod_num_c_p4,4));

disp('Alpha values:');
for k = 1:25
    if ismember(k, nonzero_alphas_c_p4)
        fprintf('alpha(%d) = %.10f (Non-zero)\n', k, sol_num_c_p4(k));
    else
        fprintf('alpha(%d) = 0 (Zero due to boundary condition)\n', k);
    end
end

% Construct deflection function w_c(x,y) (clamped case)
w_c_p4_xy = sum(sol_num_c_p4 .* phi_c_p4);

% Convert to a function handle for plotting
w_c_p4_func = matlabFunction(w_c_p4_xy, 'Vars', [x, y]);

% Generate grid for contour plot
[X, Y] = meshgrid(linspace(0, a, 50), linspace(0, b, 50));
W = w_c_p4_func(X, Y);

% Plot contour of w_c(x,y)
figure;
contourf(X, Y, W, 20, 'LineColor', 'none');
colorbar;
xlabel('x (m)');
ylabel('y (m)');
title('Deflection Contour w_c(x,y) for one edge clamped Plate');
