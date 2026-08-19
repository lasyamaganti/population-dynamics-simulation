%% Lotka-Volterra System Analysis
% Simulation and control of predator-prey population dynamics
% using modified Lotka-Volterra equations and numerical methods.

clear;
close all;
clc;

%% Part 1: Modified Lotka-Volterra Model

% Initial populations
x0 = 5;
y0 = 5;
initialcond = [x0, y0];

% Simulation time
tspan = [0 5000];

% Model parameters
r = 0.1;
a = 0.1;
b = 0.3;
m = 0.2;
c = 0.01;
d = 0.01;

% Constant population inputs
C = @(x) c;
D = @(y) 0;

% Limit maximum integration step
options = odeset('MaxStep', 1);

% Solve modified Lotka-Volterra equations
[t, sol] = ode45( ...
    @(t,z) modifiedLV( ...
        t, z, r, a, b, m, C(z(1)), D(z(2))), ...
    tspan, initialcond, options);

x = sol(:,1);
y = sol(:,2);

% Plot population dynamics
figure('Position', [100, 100, 1200, 800]);

subplot(1,2,1);
plot(t, x, 'b', 'LineWidth', 0.5);
hold on;
plot(t, y, 'r', 'LineWidth', 0.5);

xlabel('Time');
ylabel('Population');
title('Modified Lotka-Volterra Dynamics');
legend('Prey', 'Predator');
grid on;

% Phase portrait
subplot(1,2,2);
plot(x, y, 'g', 'LineWidth', 0.5);

xlabel('Prey Population');
ylabel('Predator Population');
title('Predator-Prey Phase Portrait');
grid on;


%% Part 1: Population Stabilization Using Feedback Control

% Desired equilibrium populations
xstar = 3;
ystar = 1;

% Equilibrium control inputs
ustar = -(r*xstar - a*xstar*ystar + c);
vstar = -(b*xstar*ystar - m*ystar + d);

% Feedback gains
k1 = 1;
k2 = -0.1;
k3 = -0.1;
k4 = 0.8;

% Simulation parameters
tspan_control = 0:0.01:200;

x0 = 1;
y0 = 1;

initialconditions = [x0; y0];


%% System Without Feedback Control

ode_no_control = @(t,z) [ ...
    r*z(1) - a*z(1)*z(2) + c;
    b*z(1)*z(2) - m*z(2) + d ...
];

[t_no_control, z_no_control] = ...
    ode45(ode_no_control, ...
          tspan_control, ...
          initialconditions);

x_no_control = z_no_control(:,1);
y_no_control = z_no_control(:,2);


%% System With Feedback Control

ode_with_control = @(t,z) [ ...
    r*z(1) - a*z(1)*z(2) + c ...
    + k1*(xstar - z(1)) ...
    + k2*(ystar - z(2)) ...
    + ustar;

    b*z(1)*z(2) - m*z(2) + d ...
    + k3*(xstar - z(1)) ...
    + k4*(ystar - z(2)) ...
    + vstar ...
];

[t_with_control, z_with_control] = ...
    ode45(ode_with_control, ...
          tspan_control, ...
          initialconditions);

x_with_control = z_with_control(:,1);
y_with_control = z_with_control(:,2);


%% Compare Controlled and Uncontrolled Systems

figure;

subplot(2,1,1);

plot(t_no_control, x_no_control, ...
    'LineWidth', 1.5);
hold on;

plot(t_with_control, x_with_control, ...
    'LineWidth', 1.5);

yline(xstar, '--');

xlabel('Time');
ylabel('Prey Population');
title('Prey Population: Controlled vs. Uncontrolled');

legend( ...
    'Without Control', ...
    'With Control', ...
    'Target Population');

grid on;


subplot(2,1,2);

plot(t_no_control, y_no_control, ...
    'LineWidth', 1.5);
hold on;

plot(t_with_control, y_with_control, ...
    'LineWidth', 1.5);

yline(ystar, '--');

xlabel('Time');
ylabel('Predator Population');
title('Predator Population: Controlled vs. Uncontrolled');

legend( ...
    'Without Control', ...
    'With Control', ...
    'Target Population');

grid on;


%% Controlled vs. Uncontrolled Phase Portrait

figure;

plot(x_no_control, y_no_control, ...
    'LineWidth', 1.5);
hold on;

plot(x_with_control, y_with_control, ...
    'LineWidth', 1.5);

plot(xstar, ystar, 'ko', ...
    'MarkerFaceColor', 'k');

xlabel('Prey Population');
ylabel('Predator Population');

title('Predator-Prey Phase Portrait');

legend( ...
    'Without Control', ...
    'With Control', ...
    'Target Equilibrium');

grid on;


%% Part 2: Euler's Method

x0 = 1;

k_values = [-2, -1, 1, 2];
h_values = [0.1, 0.5, 1];

tmax = 10;

figure;

for i = 1:length(k_values)

    k = k_values(i);

    subplot(2,2,i);
    hold on;

    % Smooth analytical solution for comparison
    t_exact = linspace(0, tmax, 1000);

    x_exact = x0 * exp(k*t_exact);

    plot(t_exact, x_exact, ...
        'k-', ...
        'LineWidth', 2, ...
        'DisplayName', 'Exact Solution');


    % Euler approximations
    for j = 1:length(h_values)

        h = h_values(j);

        t = 0:h:tmax;

        x_euler = zeros(size(t));
        x_euler(1) = x0;

        for n = 1:length(t)-1

            x_euler(n+1) = ...
                x_euler(n) * (1 + h*k);

        end

        plot(t, x_euler, ...
            'DisplayName', ...
            ['h = ' num2str(h)]);

    end

    xlabel('Time');
    ylabel('x(t)');

    title(['k = ' num2str(k)]);

    legend('Location', 'best');
    grid on;

    hold off;

end

sgtitle('Euler Method vs. Exact Solution');


%% Modified Lotka-Volterra Function

function dzdt = modifiedLV(~, z, r, a, b, m, C, D)

    x = z(1);
    y = z(2);

    dxdt = r*x - a*x*y + C;
    dydt = b*x*y - m*y + D;

    dzdt = [dxdt; dydt];

end
