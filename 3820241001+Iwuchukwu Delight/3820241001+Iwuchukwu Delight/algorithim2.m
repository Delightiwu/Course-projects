clc;
clear;
close all;

% Problem parameters
N = 100; % Number of time steps
V = 5; % UAV speed (m/s)
omega_max = deg2rad(20); % Maximum angular velocity (deg/s)

% Initial conditions
x0 = 0; y0 = 0; theta0 = deg2rad(0); theta01 = deg2rad(-45);

% Target position
xf = 110; yf = 0; thetaf = deg2rad(0); thetaf1 = deg2rad(45);

epsilon = 1e-2; % Tolerance for convergence

dx = (xf - x0) / (N - 1); % Discretization step size for x
x = linspace(x0, xf, N);
obs = [ 13, 4, 10, -9;
        28, -4, 15, -6;
        55, -6, 10, -6;
        77, 2, 8, 3;
        39, 6, 10, 3];
NumObs = size(obs, 1); % Number of obstacles

% bounds
l_up = zeros(NumObs, N); 
l_down = zeros(NumObs, N);

%Circular obstacles
x_c = obs(:, 1) + obs(:, 3) / 2; % Circle centers (x-coordinates)
y_c = obs(:, 2) + obs(:, 4) / 2; % Circle centers (y-coordinates)
r = sqrt(obs(:, 3).^2 + obs(:, 4).^2) / 2; % Circle radii

% upper and lower bounds for each obstacle
for i = 1:NumObs
    % Mask for valid x-values within the circle
    valid_x = (x >= (x_c(i) - r(i))) & (x <= (x_c(i) + r(i)));
    
    % Upper and lower bounds of the circle
    l_up(i, valid_x) = y_c(i) + sqrt(r(i)^2 - (x(valid_x) - x_c(i)).^2);
    l_down(i, valid_x) = y_c(i) - sqrt(r(i)^2 - (x(valid_x) - x_c(i)).^2);
end

% Linear constraint parameter
D = 1000;

max_iter = 1;
%profiles for each iteration
delta_k = 1.1 * ones(N, 1);
delta_profiles = zeros(max_iter, N);

% Define optimization variables in YALMIP
  y = sdpvar(N, 1);
  nu = sdpvar(N, 1);
  u = sdpvar(N, 1);
  delta = sdpvar(N, 1);
  eta = binvar(NumObs, N, 'full'); % Binary variables for collision avoidance

for iter = 1:max_iter
    constraints = [];
    
    % Objective function
    objective = sum(delta)/V * dx;
    
    % Initial conditions
    constraints = [constraints, y(1) == y0, nu(1) == tan(theta0)];
    % Enforce initial angular velocity (omega) to be 0
    constraints = [constraints, u(1) == 0];
    % Terminal conditions
    constraints = [constraints, y(N) == yf, nu(N) == tan(thetaf)];
    % Enforce final angular velocity (omega) to be 0
    constraints = [constraints, u(N) == 0];
    
    % Dynamics and SOC constraints
    for i = 1:N-1
        constraints = [constraints, y(i+1) - y(i) == nu(i) * dx];
        constraints = [constraints, nu(i+1) - nu(i) == u(i) * dx];
    end
    % SOC constraint for delta
    for i = 1:N
        constraints = [constraints, delta(i) >= sqrt(1 + nu(i)^2)];
         
    % Control constraint for u: |u| <= omega_max/ V) * (3 * delta_k(i)^2 * delta(i) - 2 * delta_k(i)^3)
        control_bound = (omega_max / V) * (3 * delta_k(i).^2.*delta(i) - 2 * delta_k(i).^3);
        constraints = [constraints, u(i) >= -control_bound, u(i) <= control_bound];
    end 
        
   % Collision avoidance constraints for each obstacle
   for j = 1:NumObs
        for i = 1:N
            if l_up(j, i) ~= 0 && l_down(j, i) ~= 0 % Check valid bounds
                constraints = [constraints, y(i) >= l_up(j, i) + D * (eta(j, i) - 1)];
                constraints = [constraints, y(i) <= l_down(j, i) + D * eta(j, i)];
            end
        end
    end
    options = sdpsettings('solver', 'mosek', 'verbose', 1);
    diagnostics = optimize(constraints, objective, options);

   delta_profile_2 = value(delta);
   y_opt2 = value(y);
   nu_opt2 = rad2deg(value(nu));  
   omega_profile2 = rad2deg(value(u)*V./value(delta).^3);
   % sqrt(1 + nu^2)
   sqrt_nu2 = sqrt(1 + nu_opt2.^2);
   
   %time of flight
  distance_travelled = sum(sqrt(diff(x).^2 + diff(y_opt2)).^2); % Total distance
  % Compute instantaneous speeds at each segment
  tf2 = (distance_travelled / V); 
  cumulative_time2 = [0, cumsum(tf2)/100]; % Add initial time of 0
  % Display the flight time
  fprintf("The flight time of UAV is %.2f seconds\n", tf2);
end
%% 
for iter = 1:max_iter
    constraints = [];
    
    % Objective function
    objective = sum(delta)/V * dx;
    
    % Initial conditions
    constraints = [constraints, y(1) == y0, nu(1) == tan(theta01)];
    
    % Terminal conditions
    constraints = [constraints, y(N) == yf, nu(N) == tan(thetaf1)];
    
    % Dynamics and SOC constraints
    for i = 1:N-1
        constraints = [constraints, y(i+1) - y(i) == nu(i) * dx];
        constraints = [constraints, nu(i+1) - nu(i) == u(i) * dx];
    end
    % SOC constraint for delta
    for i = 1:N
        constraints = [constraints, delta(i) >= sqrt(1 + nu(i)^2)];
         
    % Control constraint for u: |u| <= omega_max/ V) * (3 * delta_k(i)^2 * delta(i) - 2 * delta_k(i)^3)
        control_bound = (omega_max / V) * (3 * delta_k(i).^2.*delta(i) - 2 * delta_k(i).^3);
        constraints = [constraints, u(i) >= -control_bound, u(i) <= control_bound];
    end 
        
   % Collision avoidance constraints for each obstacle
   for j = 1:NumObs
        for i = 1:N
            if l_up(j, i) ~= 0 && l_down(j, i) ~= 0 % Check valid bounds
                constraints = [constraints, y(i) >= l_up(j, i) + D * (eta(j, i) - 1)];
                constraints = [constraints, y(i) <= l_down(j, i) + D * eta(j, i)];
            end
        end
    end
    options = sdpsettings('solver', 'mosek', 'verbose', 1);
    diagnostics = optimize(constraints, objective, options);

   delta_profile_21 = value(delta);
   y_opt21 = value(y);
   nu_opt21 = rad2deg(value(nu));  
   omega_profile21 = rad2deg(value(u)*V./value(delta).^3);
   % sqrt(1 + nu^2)
   sqrt_nu21 = sqrt(1 + nu_opt21.^2);
   
   %time of flight
  distance_travelled = sum(sqrt(diff(x).^2 + diff(y_opt21)).^2); % Total distance
  % Compute instantaneous speeds at each segment
  tf21 = (distance_travelled / V); 
  cumulative_time21 = [0, cumsum(tf21)/100]; % Add initial time of 0
  % Display the flight time
  fprintf("The flight time of UAV is %.2f seconds\n", tf2);
end

% Subplot 1: Optimized UAV Trajectory
figure;
hold on;
plot(x, y_opt2, 'b-', 'LineWidth', 2, 'DisplayName', 'Without initial and terminal constraints');
plot(x, y_opt21, 'g--', 'LineWidth', 2, 'DisplayName', 'With initial and terminal constraints');
for i = 1:NumObs
    % Plot the circular obstacles
    theta = linspace(0, 2*pi, 100);
    plot(x_c(i) + r(i)*cos(theta), y_c(i) + r(i)*sin(theta), 'k-','LineWidth', 1, 'HandleVisibility', 'off');
end
xlabel('x (meters)');
ylabel('y (meters)');
title('Trajectories obtained by Algorithm 2 for two missions');
legend('show');
grid on;
hold off;

figure
% Subplot 2: Heading Angle Profile
subplot(2, 1, 1);
hold on;
plot(cumulative_time2, nu_opt2, 'b-', 'LineWidth', 2, 'DisplayName', 'Without initial and terminal constraints');
plot(cumulative_time21, nu_opt21, 'g--', 'LineWidth', 2, 'DisplayName', 'With initial and terminal constraints');
xlabel('Time (seconds)');
ylabel('\theta (Heading Angle in degrees)');
title('Heading Angle obtained by Algorithm 2 for two missions');
legend('show');
grid on;
hold off;

% Subplot 3: Angular Velocity Profile
subplot(2, 1, 2);
hold on;
plot(cumulative_time2, omega_profile2, 'b-', 'LineWidth', 2, 'DisplayName', 'Without initial and terminal constraints');
plot(cumulative_time21, omega_profile21, 'g--', 'LineWidth', 2, 'DisplayName', 'With initial and terminal constraints');
xlabel('Time (seconds)');
ylabel('\omega (Angular Velocity in deg/s)');
title('Angular Velocity obtained by Algorithm 2 for two missions');
legend('show');
grid on;
hold off;
