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

% Define Hermite cubic basis functions
l_ex = a; % Characteristic length in x
l_ey = b; % Characteristic length in y

phi_c_x = [((x - a)^2 / l_ex^2) * (1 + (2/l_ex) * (x - 0));
         ((x - a)^2 / l_ex^2) * ((x - 0));
         ((x - 0)^2 / l_ex^2) * (1 - (2/l_ex) * (x - a));
         (1 / l_ex^2) * ((x - 0)^2) * (x - a)];

phi_c_y = [((y - b)^2 / l_ey^2) * (1 + (2/l_ey) * (y - 0));
         ((y - b)^2 / l_ey^2) * ((y - 0));
         ((y - 0)^2 / l_ey^2) * (1 - (2/l_ey) * (y - b));
         (1 / l_ey^2) * ((y - 0)^2) * (y - b)];

% Construct basis functions phi_I(x,y) = phi_i(x) * phi_j(y)
phi_c = sym(zeros(16,1));
for i = 1:4
    for j = 1:4
        I = 4*(i-1) + j; % Global index
        phi_c(I) = phi_c_x(i) * phi_c_y(j);
    end
end

% Compute second derivatives for moment calculations
phi_c_xx = diff(phi_c, x, 2);
phi_c_yy = diff(phi_c, y, 2);
phi_c_xy = diff(diff(phi_c, x), y);

% Construct stiffness matrix K_ij
K = sym(zeros(16,16));
for i = 1:16
    for j = 1:16
        K(i,j) = D * int(int( ...
            phi_c_xx(j) * phi_c_xx(i) + phi_c_yy(j) * phi_c_yy(i) + ...
            neu * (phi_c_xx(j) * phi_c_yy(i) + phi_c_yy(j) * phi_c_xx(i)) + ...
            2*(1-neu) * phi_c_xy(j) * phi_c_xy(i), ...
            x, 0, a), y, 0, b);
    end
end

% Construct force vector F_i
F_c = sym(zeros(16,1));
for i = 1:16
    F_c(i) = int(int(q0 * phi_c(i), x, 0, a), y, 0, b);
end

% Define indices of nonzero alpha values (One Edge Clamped Case)
nonzero_alphas_c = [3, 4, 7, 8, 11, 12, 15, 16]; % These alphas remain unknown

% Modify K and F according to the given algorithm
K_mod_c = K;
F_mod_c = F_c;
alpha_c = sym('alpha', [16,1]); % Symbolic alpha vector

% Apply boundary conditions: Set alpha(k) = 0 for specified indices
for k = 1:16
    if ~ismember(k, nonzero_alphas_c)  % If alpha(k) must be set to zero
        alpha_c(k) = 0;  % Set specified alphas to zero
        F_mod_c = F_mod_c - K_mod_c(:,k) * alpha_c(k); % Update force vector
        K_mod_c(:, k) = 0; % Zero out column k
        K_mod_c(k, :) = 0; % Zero out row k
        K_mod_c(k, k) = 1; % Identity-like modification
        F_mod_c(k) = alpha_c(k); % Ensure right-hand side is zero
    end
end

% Convert to numerical values
K_mod_c_num = double(K_mod_c); 
F_mod_c_num = double(F_mod_c); 

% Solve for unknown alpha values
sol_num_c = K_mod_c_num \ F_mod_c_num;

% Display results
disp(['Rank of K_mod: ', num2str(rank(K_mod_c_num))]);
disp('Stiffness Matrix K_mod:');
disp(vpa(K_mod_c_num,4)); % Display with 4 decimal places

disp('Force Vector F:');
disp(vpa(F_mod_c_num,4));

disp('Alpha values:');
for k = 1:16
    if ismember(k, nonzero_alphas_c)
        fprintf('alpha(%d) = %.10f (Non-zero)\n', k, sol_num_c(k));
    else
        fprintf('alpha(%d) = 0 (Zero due to clamped boundary condition)\n', k);
    end
end

% Construct deflection function w_c(x,y) (clamped case) without loops
w_c_xy = sum(sol_num_c .* phi_c);

% Convert to a function handle for plotting
w_c_func = matlabFunction(w_c_xy, 'Vars', [x, y]);

% Generate grid for contour plot
[X, Y] = meshgrid(linspace(0, a, 50), linspace(0, b, 50));
W_c = w_c_func(X, Y);

disp('Equation for deflection w_c(x,y):');
disp(vpa(w_c_xy, 4)); % Display with 4 decimal places

% Plot contour of w_c(x,y)
figure;
contourf(X, Y, W_c, 20, 'LineColor', 'none');
colorbar;
xlabel('x (m)');
ylabel('y (m)');
title('Deflection Contour w_c(x,y) for One Edge Clamped Plate');

% Display basis functions
for I = 1:16
    fprintf('Phi_%d(x,y) = %s\n', I, char(phi_c(I)));
end
