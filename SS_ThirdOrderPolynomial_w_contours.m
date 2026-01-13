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

% Define Hermite cubic basis functions in x and y directions
l_ex = a; % Characteristic length in x
l_ey = b; % Characteristic length in y

phi_x = [(x - a)^2 / l_ex^2 * (1 + 2*(x - 0)/l_ex);
         (x - a)^2 / l_ex^2 * (x - 0);
         (x - 0)^2 / l_ex^2 * (1 - 2*(x - a)/l_ex);
         (x - 0)^2 / l_ex^2 * (x - a)];

phi_y = [(y - b)^2 / l_ey^2 * (1 + 2*(y - 0)/l_ey);
         (y - b)^2 / l_ey^2 * (y - 0);
         (y - 0)^2 / l_ey^2 * (1 - 2*(y - b)/l_ey);
         (y - 0)^2 / l_ey^2 * (y - b)];

% Construct basis functions phi_I(x,y) = phi_ibar(x) * phi_jdoublebar(y)
phi = cell(16,1);
for i = 1:4
    for j = 1:4
        I = 4*(i - 1) + j;  % Indexing formula
        phi{I} = phi_x(i) * phi_y(j);
    end
end

% Compute second derivatives for moment calculations
phi_xx = diff(phi, x, 2);
phi_yy = diff(phi, y, 2);
phi_xy = diff(diff(phi, x), y);

% Construct stiffness matrix K_ij
K = sym(zeros(16,16));
for i = 1:16
    for j = 1:16
        K(i,j) = D * int(int( ...
            phi_xx(j) * phi_xx(i) + phi_yy(j) * phi_yy(i) + ...
            neu * (phi_xx(j) * phi_yy(i) + phi_yy(j) * phi_xx(i)) + ...
            2*(1-neu) * phi_xy(j) * phi_xy(i), ...
            x, 0, a), y, 0, b);
    end
end

% Construct force vector F_i
F = sym(zeros(16,1));
for i = 1:16
    F(i) = int(int(q0 * phi{i}, x, 0, a), y, 0, b);
end

% Define indices of nonzero alpha values (Simply Supported Case)
nonzero_alphas = [6, 8, 14, 16]; % These alphas remain unknown

% Modify K and F according to boundary conditions
K_mod = K;
F_mod = F;
alpha = sym('alpha', [16,1]); % Symbolic alpha vector

for k = 1:16
    if ~ismember(k, nonzero_alphas)  % If alpha(k) must be set to zero
        alpha(k) = 0;
        F_mod = F_mod - K_mod(:,k) * alpha(k);
        K_mod(:, k) = 0; 
        K_mod(k, :) = 0; 
        K_mod(k, k) = 1;
        F_mod(k) = alpha(k);
    end
end

% Convert to numerical values
K_mod_num = double(K_mod); 
F_mod_num = double(F_mod); 

% Solve for unknown alpha values
sol_num = K_mod_num \ F_mod_num;

% Display results
disp(['Rank of K_mod: ', num2str(rank(K_mod_num))]);
disp('Stiffness Matrix K_mod:');
disp(vpa(K_mod_num,4)); 

disp('Force Vector F:');
disp(vpa(F_mod_num,4));

disp('Alpha values:');
for k = 1:16
    if ismember(k, nonzero_alphas)
        fprintf('alpha(%d) = %.10f (Non-zero)\n', k, sol_num(k));
    else
        fprintf('alpha(%d) = 0 (Zero due to simply supported case)\n', k);
    end
end

% Construct deflection function w(x,y)
w_xy = 0;
for k = 1:16
    w_xy = w_xy + sol_num(k) * phi{k};
end

% Convert to a function handle for plotting
w_func = matlabFunction(w_xy, 'Vars', [x, y]);

% Generate grid for contour plot
[X, Y] = meshgrid(linspace(0, a, 50), linspace(0, b, 50));
W = w_func(X, Y);

% Plot contour of w(x,y)
figure;
contourf(X, Y, W, 20, 'LineColor', 'none');
colorbar;
xlabel('x (m)');
ylabel('y (m)');
title('Deflection Contour w(x,y)');
