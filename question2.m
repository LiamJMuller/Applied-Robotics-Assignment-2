% 2.2
clear;clc;close all;

% parameters
m=5;
L=2;
g=9.821;
I=(1/3)*m*L^2; % moment of inertia about end effector

% starting conditions
d0=0;
theta0=pi/4;
ddot0=0;
thetadot0=0;

% time vector
tspan = [0 5];
y0 = [d0;theta0; 0.5; thetadot0];

% lagrange equation
odefun = @(t,y) prismatic_revolute_dynamics(t,y,m,L,g);

% solving ODE
options = odeset('RelTol',1e-6,'AbsTol',1e-8);
[t, Y] = ode45(odefun, tspan, y0, options);

d=Y(:,1);
theta=Y(:,2);
d_dot=Y(:,3);
theta_dot=Y(:,4);

% end effector positions
x_ee = d+L*cos(theta);
y_ee = L*sin(theta);

% plots
figure('Position',[100 100 1000 600]);

% subplot 1: joint variables
subplot(2,2,1);
plot(t,d,'b-', 'LineWidth', 1.5); hold on;
plot(t,theta,'r-', 'LineWidth', 1.5);
xlabel('Time (s)');ylabel('Position');
legend('d (m)', '\theta (rad)', 'Location', 'best');
title('Joint Variables');
grid on;

% subplot 2: joint velocities
subplot(2,2,2);
plot(t,d_dot,'b-', 'LineWidth', 1.5); hold on;
plot(t,theta_dot, 'r-', 'LineWidth', 1.5);
xlabel('Time (s)');ylabel('Velocity');
legend('\dot{d} (m/s)', '\dot{\theta} (rad/s)');
title('Joint Velocities');
grid on;

% subplot 3: end effector trajectory
subplot(2,2,[3,4]);
plot(x_ee, y_ee, 'k-', 'LineWidth', 2); 
hold on;
plot(x_ee(1), y_ee(1), 'go', 'MarkerFaceColor', 'g');
plot(x_ee(end), y_ee(end), 'ro', 'MarkerFaceColor', 'r');
xlabel('X position (m)'); ylabel('Y position (m)');
title('End Effector Trajectory');
axis equal; grid on;

% final positions
fprintf('Final d = %.4f m\n', d(end));
fprintf('Final theta = %.4f rad (%.1f deg)\n', theta(end), rad2deg(theta(end)));
fprintf('Final x_ee = %.4f m, y_ee = %.4f m\n', x_ee(end), y_ee(end));

% ODE function
function dydt = prismatic_revolute_dynamics(~,y,m,L,g)
    d=y(1);
    theta=y(2);
    d_dot=y(3);
    theta_dot=y(4);

    %mass matrix terms
    M11 = m;
    M22 = (1/3)*m*L^2 + m*(L/2)^2;
    M12 = -m*(L/2)*sin(theta);

    M = [M11, M12; M12, M22];

    % coriolis/centripetal
    C1 = -m*(L/2)*cos(theta)*theta_dot^2 - 2*m*(L/2)*cos(theta)*d_dot*theta_dot;
    C2 = m*(L/2)*sin(theta)*d_dot^2;

    % gravity
    G = [0; m*g*(L/2)*cos(theta)];

    rhs = -[C1; C2] - G;
    q_ddot = M \ rhs;
    d_ddot = q_ddot(1);
    theta_ddot = q_ddot(2);

    dydt = [d_dot; theta_dot; d_ddot; theta_ddot];
end
