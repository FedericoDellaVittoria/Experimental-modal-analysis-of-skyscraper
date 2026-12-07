%% CLEANING THE FILE
close all
clear all
clc


%% DATA
L = 1.2;                                          % length (m)
h = 0.008;                                        % thickness (m)
b = 0.04;                                         % width (m)
rho = 2700;                                       % density (kg/m^3)
E = 68e9;                                         % Young's modulus (Pa)
J = b*(h^3) / 12;                                 % inertia moment (m^4)
m = (rho)*b*h;                                    % mass per unit length (kg/m)
M = m*L;                                          % mass (kg)
EJ = E*J; 
df = 0.0001;                                      % (Hz)
f = 0:df:200;                                     % Region of the x axis
omega = 2*pi*f;                                   % (rad/s)
gamma = (m*(omega.^2) / (E*J)).^0.25;             % Known formula


%% CALCULATE THE EIGENFREQUENCIES
H = @(gamma) [1 0 1 0; 0 1 0 1; -cos(gamma*L) -sin(gamma*L) cosh(gamma*L) sinh(gamma*L); sin(gamma*L) -cos(gamma*L) sinh(gamma*L) cosh(gamma*L)]; % PROVED ON NOTES (TO BE ADDED TO LATEX)

% Define the roots of the determinant
for i = 1:length(gamma)
    d(i) = det(H(gamma(i)));                    
end

% Plot the determinant (minimum points = roots of the determinant)
figure;
semilogy(f, abs(d), '-b');
hold on;

% Store the omega values s.t. the determinant is a minimum
i_nat=[];
for i = 2:(length(d) - 1)
    if abs(d(i)) < abs(d(i-1)) && abs(d(i)) < abs(d(i+1))
        i_nat(end + 1) = i;
    end
end

% Define with red dots the minimum points of the determinant on the plot
plot(f(i_nat), abs(d(i_nat)), 'or');
xlabel('Frequency (Hz)', 'Interpreter', 'Latex');
ylabel('Determinant', 'Interpreter', 'Latex');
title('Natural frequencies', 'Interpreter', 'Latex');
grid on

% Define and save the values of omega_n, gamma_n, f_n
f_n = f(i_nat);
omega_n = omega(i_nat);
gamma_n = gamma(i_nat);

% Print on the command window the values
fprintf('Natural frequencies:\n');
fprintf('%f Hz \n', f_n);
fprintf('Natural angular frequencies:\n');
fprintf('%f rad/s \n', omega_n);


%% CALCULATE THE MODE SHAPES
% Define the N vector and the coefficients' vector
for j = 1:length(gamma_n)
    Hj = H(gamma_n(j));
    Nj_hat = Hj(2:end, 1);
    Hj_hat = Hj(2:end, 2:end);
    Cj_hat = -inv(Hj_hat)*Nj_hat;
    C_hat(:, j) = Cj_hat;
end

% Define the very first coefficient = 1 (it could be any number)
C = [ones(1, length(gamma_n)); C_hat];

% Define the space axis (necessary for the alluminium beam)
dx = 0.001;         % span of L = 1.2 m divided in subspaces each of 1 mm
x = 0:dx:L;

% Find all the mode shapes
for j = 1:length(gamma_n)
    phi(j, :) = C(1, j)*cos(gamma_n(j)*x) + C(2, j)*sin(gamma_n(j)*x) + C(3, j)*cosh(gamma_n(j)*x) + C(4, j)*sinh(gamma_n(j)*x);
end

% Normalize the mode shapes
phi_max = max(abs(phi), [], 2); % maximum element for each row
phi = phi./phi_max;

% Plot the behaviour of all the mode shapes along the beam 
figure;
plot(x, phi(1, :), x, phi(2, :), x, phi(3, :), x, phi(4, :));
hold on
xlabel('Longitudinal position (mm)', 'Interpreter', 'Latex');
ylabel('Transversal displacement (-)', 'Interpreter', 'Latex');
title('Mode shapes', 'Interpreter', 'Latex');
legend(['$\omega_1$ = ', num2str(omega_n(1)), ' rad/s'], ['$\omega_2$ = ', num2str(omega_n(2)), ' rad/s'], ['$\omega_3$ = ', num2str(omega_n(3)), ' rad/s'], ['$\omega_4$ = ', num2str(omega_n(4)), ' rad/s'], 'Interpreter', 'Latex', Location="northwest");
grid on;


%% COMPLETE MODAL ANALYSIS 
% Second derivative of the mode shape
ddphi = diff(phi, 2, 2)/dx/dx;

% Calculate the modal mass and the modal stiffness matrices
MM = m.*phi*phi'*dx;                                  % modal mass matrix
MK = EJ.*ddphi*ddphi'*dx;                             % modal stiffness matrix

% Define the alpha and beta values
alpha = 0.025;
beta = 0.00002;

% Calculate the modal damping
MD = alpha*MM + beta*MK;                              % modal damping matrix: structural damping (Raileigh's model)

% Find the adimensional damping coefficients
csi = zeros(1, length(omega_n));
for i = 1:length(omega_n)
    csi(i) = MD(i,i) / (2*MM(i,i)*omega_n(i));
end

% Define the output and input points
xi = 200;                                             % output point - sensor (mm)
xj = 1200;                                            % input point - force (mm)

% Calculate the analytical transfer function G
G = zeros(1, length(gamma));
for k = 1:length(gamma_n)
    G = G + (phi(k, xi).*phi(k, xj)/MM(k, k)) * (-(omega.^2)*MM(k, k) + 1i*omega*MD(k, k) + MK(k, k)).^-1;  % development of G_ij
end
G = G.'; 

% Plot the magnitude and the phase of the analytical transfer function
figure;
subplot(2, 1, 1);
semilogy(f, abs(G));
xlabel('Frequency (Hz)', 'Interpreter', 'Latex');
ylabel('Module (m/N)', 'Interpreter', 'Latex');
xlim tight;
grid on;
hold on;
xline(f_n, '--', LineWidth=1.5);
title(sprintf('FRF: Input force at %d\\,mm; Sensor at %d\\,mm', xj, xi), 'Interpreter', 'latex', 'FontSize', 14);

subplot(2, 1, 2);
plot(f, wrapTo2Pi(angle(G)));
xlabel('Frequency (Hz)', 'Interpreter', 'Latex');
ylabel('Phase (rad)', 'Interpreter', 'Latex');
xlim tight;
ylim padded;
yticks(0 : pi/2 : 2*pi);
grid on;
hold on;
xline(f_n, '--', LineWidth=1.5);


%% CALCULATE G_experimental 
% Choose the input (i.e. force) and output (i.e. sensor) points 
exp_test = [270 1200; 350 1200; 700 1200; 750 1200; 1200 1200]; % column 1: measurement xi (mm), column 2: force xj (mm) NOTE THAT: 1 mm correspond to 1 index position
[rows, columns] = size(exp_test);                               % Define the number of rows and columns of exp_test

% Calculate the Gexp matrix
Gexp = zeros(rows, length(gamma));
for i = 1:rows
    for k = 1:length(gamma_n)
        xi = exp_test(i, 1);
        xj = exp_test(i, 2);
        Gexp(i, :) = Gexp(i, :) + (phi(k, xi).*phi(k, xj)/MM(k, k)) * (-(omega.^2)*MM(k, k) + 1i*omega*MD(k, k) + MK(k, k)).^-1;
    end
end
Gexp = Gexp.'; % after transposition: rows: frequencies, columns: test channels 

% Plot of the magnitude and the phase of G_exp (note that here we have more curves associated to each channel)
figure; 
subplot(2, 1, 1);
semilogy(f, abs(Gexp));
xlabel('Frequency (Hz)', 'Interpreter', 'Latex');
ylabel('Module (m/N)', 'Interpreter', 'Latex');
xlim tight;
title(['Experimental setup: Input force at ', num2str(exp_test(1,2)), ' mm'], 'Interpreter', 'latex', 'FontSize', 14);
legend(['Sensor 1 at ', num2str(exp_test(1, 1)), ' mm'], ['Sensor 2 at ', num2str(exp_test(2, 1)), ' mm'], ['Sensor 3 at ', num2str(exp_test(3, 1)), ' mm'], ['Sensor 4 at ', num2str(exp_test(4, 1)), ' mm'], ['Sensor 5 at ', num2str(exp_test(5, 1)), ' mm'], 'Interpreter', 'latex');
grid on;

subplot(2, 1, 2);
plot(f, wrapTo2Pi(angle(Gexp)));
xlabel('Frequency (Hz)', 'Interpreter', 'Latex');
ylabel('Phase (rad)', 'Interpreter', 'Latex');
xlim tight;
ylim padded;
yticks(0 : pi/2 : 2*pi);
grid on;


%% CALCULATE OF Wi_exp
% To determine the eigenfrequencies, I use findpeaks
[~, f_exp] = findpeaks(abs(Gexp(:, 1)), f);           % to find the omega values
w_exp = 2*pi*f_exp;

% Find the indexes of w_exp
j = 1;
find = false;
idx_f_exp = zeros(1, length(f_exp));
for i = 1:length(f)
    if j < 5
        if f_exp(j) == f(i)            
            idx_f_exp(j) = i;
            find = true;
        end
    end
    if find == true    
        j = j + 1;
        find = false;
    end
end


%%  DETERMINATION OF CSI_exp
% Apply the derivative of the phase method
phase = wrapTo2Pi(angle(Gexp(:, 1)));             % Wrap the phase function so that it is represented properly    
dphase_df = gradient(phase, f);                   % Calculate the derivative of the phase

% Calculate the derivate for each eigenfrequency
dphase_at_f0 = zeros(1, length(f_exp));
for j = 1: length(f_exp)
    f0 = f_exp(j);
    [~, idx] = min(abs(f - f0)); 
    dphase_at_f0(j) = dphase_df(idx); 
end

% Calculate csi once the derivative is obtained
csi_exp = zeros(1, length(f_exp));
for i = 1:length(f_exp)
    csi_exp(i) = 1 / -(dphase_at_f0(i) * w_exp(i)); % csi _exp creaton vector
end
% Note that both csi and wi DON'T depend on the measurement channel


%% DEFINE Wmin, Wmax AND ALL THE CONSTANTS
% Extremes of cutting
f_min = [df 20 65 125]; % (Hz)
f_max = [9 36 91 185]; % (Hz)
idx_f_min = f_min/df;
idx_f_max = f_max/df;

% Analyze each mode
E45 = [];
phi_sens_matrix = [];
for i = 1:length(f_min)
    omega_capital = 2*pi*(f_min(i):df:f_max(i)); 

    % Define the Gexp only on the intervals of interest
    Gexp_cut = Gexp(idx_f_min(i):idx_f_max(i), :);

    % Define the constants
    A_real = zeros(rows, 1);
    A_imag = zeros(rows, 1);
    Rsx_real = zeros(rows, 1);
    Rdx_real = zeros(rows, 1);
    Rsx_imag = zeros(rows, 1);
    Rdx_imag = zeros(rows, 1);

    % Determine A for each sensor
    for r = 1:rows
        A_real(r) = real(Gexp(idx_f_exp(i), r).*(2*1i*csi_exp(i)*(w_exp(i)^2)));
        A_imag(r) = imag(Gexp(idx_f_exp(i), r).*(2*1i*csi_exp(i)*(w_exp(i)^2)));
    end  
    
    % Define the starting values
    x0 = [w_exp(i); csi_exp(i); A_real; A_imag; Rsx_real; Rsx_imag ; Rdx_real; Rdx_imag];
    param = x0;
    
    % Calculate the G numerical *before* the optimization (for comparison)
    Gnum_fitting_pre = G_numf(param, omega_capital, rows);
    
    % Apply the optimization algorithm 
    fun = @(param) (epsilon(param, omega_capital, rows, Gexp_cut));
    options = optimoptions('lsqnonlin', 'FunctionTolerance', 1e-10, 'StepTolerance', 1e-10);
    options.Algorithm = "levenberg-marquardt";
    opt_param = lsqnonlin(fun, x0, [], [], options);
    
    % Calculate the G numerical *after* the optimization (for comparison)
    Gnum_fitting = G_numf(opt_param, omega_capital, rows);

    % Store the optimized parameters of each mode (one column per mode)
    E45 = [E45 opt_param];

    % Plot all the comparisons for each mode
    step = 10000;
    
    figure;
    subplot(2, 1, 1);
    semilogy(f_min(i):df:f_max(i), abs(Gexp_cut(:, 1)), '-k', f_min(i):df:f_max(i), abs(Gnum_fitting_pre(:, 1)), '-b');
    hold on;
    semilogy(f_min(i):step*df:f_max(i), abs(Gnum_fitting(1:step:end, 1)), 'or');
    title(['Mode shape ', num2str(i)], 'Interpreter', 'latex');
    xlabel('Frequency (Hz)', 'Interpreter', 'Latex');
    ylabel('Module (m/N)', 'Interpreter', 'Latex');
    xlim tight;
    legend('Experimental TF', 'Pre-optimization TF', 'Post-optimization TF', 'Interpreter', 'Latex');
    grid on;
    
    subplot(2, 1, 2);
    plot(f_min(i):df:f_max(i), wrapTo2Pi(angle(Gexp_cut(:, 1))), '-k', f_min(i):df:f_max(i), wrapTo2Pi(angle(Gnum_fitting_pre(:, 1))), '-b');
    hold on;
    plot(f_min(i):step*df:f_max(i), wrapTo2Pi(angle(Gnum_fitting(1:step:end, 1))), 'or');
    xlabel('Frequency (Hz)', 'Interpreter', 'Latex');
    ylabel('Phase (rad)', 'Interpreter', 'Latex');
    xlim tight;
    ylim padded;
    yticks(0 : pi/2 : 2*pi);
    grid on;

    % ANALYZE THE MODE SHAPES
      
    % plot the first mode with model and experimental data to compare results
    idx_local = idx_f_exp(i) - idx_f_min(i) + 1; 

    if mod(i, 2) == 0
        phi_sens = -imag(Gnum_fitting(idx_local, :));
    else
        phi_sens = imag(Gnum_fitting(idx_local, :));
    end

    phi_sens_max = max(abs(phi_sens));
    phi_sens_norm = phi_sens/phi_sens_max;
    phi_sens_matrix = [phi_sens_matrix; phi_sens_norm];
    
    figure;
    plot(x, phi(i, :), x(exp_test(:, 1)), phi_sens_norm, 'or', 'MarkerFaceColor', 'r');
    xlabel('Longitudinal position (mm)', 'Interpreter', 'latex');
    ylabel('Transversal displacement (-)', 'Interpreter', 'latex');
    title(['Mode shape ', num2str(i)], 'Interpreter', 'latex');
    legend('Model', 'Identified', 'Interpreter', 'latex');
    grid on;
end



