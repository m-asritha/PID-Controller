
clc;
clear;
close all;

%% Plant transfer function: G(s) = 4 / (s^2 + 2s + 4)
G = tf(4, [1 2 4]);

%% Simulation setup
Tfinal = 20;
time = linspace(0, Tfinal, 2001);

%% Generate a normal PID controller automatically
controller = pidtune(G, 'PID');

%% Extract PID gains
Kp = controller.Kp;
Ki = controller.Ki;
Kd = controller.Kd;

%% Display PID gains
fprintf('Kp = %.4f\n', Kp);
fprintf('Ki = %.4f\n', Ki);
fprintf('Kd = %.4f\n', Kd);

%% Closed-loop system with unity feedback
closedLoop = feedback(controller * G, 1);

%% Simulate unit-step response
[y, t] = step(closedLoop, time);

%% Plot response
figure;
plot(t, y, 'LineWidth', 1.5);
grid on;
xlabel('Time (seconds)');
ylabel('Output');
title('Normal PID Controller Response');

%% Calculate performance metrics
info = stepinfo(y, t, 1);

fprintf('Rise Time = %.4f seconds\n', info.RiseTime);
fprintf('Settling Time = %.4f seconds\n', info.SettlingTime);
fprintf('Overshoot = %.4f %%\n', info.Overshoot);
