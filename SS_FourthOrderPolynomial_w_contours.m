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
phi_x = [
    ((x - a)^2 / l_ex^2) * (1 + (2/l_ex) * (x - 0));
    ((x - a)^2 / l_ex^2) * ((x - 0));
    ((x - 0)^2 / l_ex^2) * (1 - (2/l_ex) * (x - a));
    (1 / l_ex^2) * ((x - 0)^2) * (x - a);
    16 * ((x - a)^2) * ((x - 0)^2) / (l_ex^4)
];

phi_y = [
    ((y - b)^2 / l_ey^2) * (1 + (2/l_ey) * (y - 0));
    ((y - b)^2 / l_ey^2) * ((y - 0));
    ((y - 0)^2 / l_ey^2) * (1 - (2/l_ey) * (y - b));
    (1 / l_ey^2) * ((y - 0)^2) * (y - b);
    16 * ((y - b)^2) * ((y - 0)^2) / (l_ey^4)
];

% Construct global basis functions
phip_4 = cell(25,1);
for i = 1:5
    for j = 1:5
        I = 5*(i-1) + j;
        phip_4{I} = phi_x(i) * phi_y(j);
    end
end

% Compute second derivatives for moment calculations
phip_4_xx = cellfun(@(phi) diff(phi, x, 2), phip_4, 'UniformOutput', false);
phip_4_yy = cellfun(@(phi) diff(phi, y, 2), phip_4, 'UniformOutput', false);
phip_4_xy = cellfun(@(phi) diff(diff(phi, x), y), phip_4, 'UniformOutput', false);

% Construct stiffness matrix K_ij
K = sym(zeros(25,25));
for i = 1:25
    for j = 1:25
        K(i,j) = D * int(int( ...
            phip_4_xx{j} * phip_4_xx{i} + phip_4_yy{j} * phip_4_yy{i} + ...
            neu * (phip_4_xx{j} * phip_4_yy{i} + phip_4_yy{j} * phip_4_xx{i}) + ...
            2*(1-neu) * phip_4_xy{j} * phip_4_xy{i}, ...
            x, 0, a), y, 0, b);
    end
end

% Construct force vector F_i
F_p_4 = sym(zeros(25,1));
for i = 1:25
    F_p_4(i) = int(int(q0 * phip_4{i}, x, 0, a), y, 0, b);
end

% Define indices of nonzero alpha values
nonzero_alphas = [];
for i = 1:5
    for j = 1:5
        I = 5*(i-1) + j;
        if ~(i == 1 || i == 3 || j == 1 || j == 3)
            nonzero_alphas = [nonzero_alphas, I];
        end
    end
end

% Modify K and F according to boundary conditions
K_mod_p_4 = K;
F_mod_p_4 = F_p_4;
alpha_p_4 = sym('alpha', [25,1]); % Symbolic alpha vector

% Apply boundary conditions
for k = 1:25
    if ~ismember(k, nonzero_alphas)  % If alpha(k) must be set to zero
        alpha_p_4(k) = 0;  
        F_mod_p_4 = F_mod_p_4 - K_mod_p_4(:,k) * alpha_p_4(k);
        K_mod_p_4(:, k) = 0; 
        K_mod_p_4(k, :) = 0;
        K_mod_p_4(k, k) = 1;
        F_mod_p_4(k) = alpha_p_4(k);
    end
end

% Convert to numerical values
K_mod_num_p_4 = double(K_mod_p_4); 
F_mod_num_p_4 = double(F_mod_p_4); 

% Solve for unknown alpha values
sol_num_p_4 = K_mod_num_p_4 \ F_mod_num_p_4;

% Display results
disp(['Rank of K_mod: ', num2str(rank(K_mod_num_p_4))]);
disp('Stiffness Matrix K_mod:');
disp(vpa(K_mod_num_p_4,4));

disp('Force Vector F:');
disp(vpa(F_mod_num_p_4,4));

disp('Alpha values:');
for k = 1:25
    if ismember(k, nonzero_alphas)
        fprintf('alpha(%d) = %.10f (Non-zero)\n', k, sol_num_p_4(k));
    else
        fprintf('alpha(%d) = 0 (Zero due to boundary condition)\n', k);
    end
end

% Construct deflection function w_c(x,y) (clamped case)
w_ss_xy = sum(sol_num_p_4 .* vertcat(phip_4{:}));

% Convert to a function handle for plotting
w_ss_func = matlabFunction(w_ss_xy, 'Vars', [x, y]);

% Generate grid for contour plot
[X, Y] = meshgrid(linspace(0, a, 50), linspace(0, b, 50));
W_ss = w_ss_func(X, Y);

% Plot contour of w_c(x,y)
figure;
contourf(X, Y, W_ss, 20, 'LineColor', 'none');
colorbar;
xlabel('x (m)');
ylabel('y (m)');
title('Deflection Contour w_ss(x,y) for Simply Supported Plate');
