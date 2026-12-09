% clc;
% clear;
% close all;

%% Plant transfer function: G(s) = 4 / (s^2 + 2s + 4)
G = tf(4, [1 2 4]);

%% Simulation setup
Tfinal = 20;
time = linspace(0, Tfinal, 2001);

%% PID gain bounds: [Kp Ki Kd]
% Stability of the loop requires Ki < 2*(1 + 2*Kd)*(1 + Kp),
% so very large Ki wastes particles on unstable gains.
lowerBound = [0.1  0.1  0.0];
upperBound = [10   10   2.0];

%% Objective weights
% Relative priorities; each performance term is normalized below.
w1 = 0.25;  % IAE tracking error
w2 = 0.15;  % Rise time
w3 = 0.40;  % Overshoot
w4 = 0.20;  % Settling time

%% Particle Swarm Optimization settings (global-best PSO)
swarmSize = 30;
maximumIterations = 100;
c1 = 1.5;            % Cognitive coefficient (pull toward personal best)
c2 = 1.5;            % Social coefficient (pull toward global best)
wMax = 0.9;          % Initial inertia weight
wMin = 0.4;          % Final inertia weight (linear decrease)
vMaxFraction = 0.2;  % Velocity clamp as fraction of search range

numberOfParameters = 3;
rng(1);              % Repeatable run

vMax = vMaxFraction * (upperBound - lowerBound);

%% Initialize swarm
position = lowerBound + rand(swarmSize, numberOfParameters) .* ...
    (upperBound - lowerBound);
velocity = (2*rand(swarmSize, numberOfParameters) - 1) .* vMax;

cost = zeros(swarmSize, 1);
for i = 1:swarmSize
    cost(i) = pidObjective(position(i,:), G, time, w1, w2, w3, w4);
end

% Personal bests
pBestPosition = position;
pBestCost = cost;

% Global best
[gBestCost, gBestIndex] = min(pBestCost);
gBestPosition = pBestPosition(gBestIndex, :);

bestCostHistory = zeros(maximumIterations, 1);

%% PSO main loop
for iter = 1:maximumIterations

    % Linearly decreasing inertia weight
    w = wMax - (wMax - wMin) * (iter - 1) / (maximumIterations - 1);

    for i = 1:swarmSize

        r1 = rand(1, numberOfParameters);
        r2 = rand(1, numberOfParameters);

        % Velocity update
        velocity(i,:) = w * velocity(i,:) ...
            + c1 * r1 .* (pBestPosition(i,:) - position(i,:)) ...
            + c2 * r2 .* (gBestPosition - position(i,:));

        % Velocity clamping
        velocity(i,:) = min(max(velocity(i,:), -vMax), vMax);

        % Position update
        position(i,:) = position(i,:) + velocity(i,:);

        % Bound handling: clamp position, zero velocity on violated dims
        belowLB = position(i,:) < lowerBound;
        aboveUB = position(i,:) > upperBound;
        position(i,:) = min(max(position(i,:), lowerBound), upperBound);
        velocity(i, belowLB | aboveUB) = 0;

        % Evaluate
        cost(i) = pidObjective(position(i,:), G, time, w1, w2, w3, w4);

        % Update personal best
        if cost(i) < pBestCost(i)
            pBestCost(i) = cost(i);
            pBestPosition(i,:) = position(i,:);
        end
    end

    % Update global best
    [iterBestCost, iterBestIndex] = min(pBestCost);
    if iterBestCost < gBestCost
        gBestCost = iterBestCost;
        gBestPosition = pBestPosition(iterBestIndex, :);
    end

    bestCostHistory(iter) = gBestCost;

    fprintf(['Iteration %3d | Cost = %.6g | ', ...
        'Kp = %.5f | Ki = %.5f | Kd = %.5f\n'], ...
        iter, gBestCost, gBestPosition(1), gBestPosition(2), gBestPosition(3));
end

%% Tuned PID controller (ideal): C(s) = Kp + Ki/s + Kd*s
Kp = gBestPosition(1);
Ki = gBestPosition(2);
Kd = gBestPosition(3);

controller = pid(Kp, Ki, Kd);
closedLoop = feedback(controller * G, 1);

[y, t] = step(closedLoop, time);
y = y(:);
t = t(:);

responseInfo = stepinfo(y, t, 1);
IAE = trapz(t, abs(1 - y));

fprintf('\nTuned PID gains (PSO)\n');
fprintf('Kp = %.6f\n', Kp);
fprintf('Ki = %.6f\n', Ki);
fprintf('Kd = %.6f\n', Kd);
fprintf('Objective value = %.6g\n', gBestCost);

fprintf('\nStep response metrics\n');
fprintf('Rise time = %.6f s\n', responseInfo.RiseTime);
fprintf('Settling time = %.6f s\n', responseInfo.SettlingTime);
fprintf('Overshoot = %.6f %%\n', responseInfo.Overshoot);
fprintf('IAE = %.6f\n', IAE);

%% Plot the step response
figure;
plot(t, y, 'b', 'LineWidth', 1.8);
hold on;
plot(t, ones(size(t)), 'r--', 'LineWidth', 1.2);
grid on;
xlabel('Time (s)');
ylabel('Output');
title('Unit-Step Response with PSO-Tuned PID');
legend('Output', 'Reference', 'Location', 'best');

%% Plot PSO convergence
figure;
plot(1:maximumIterations, bestCostHistory, 'LineWidth', 1.8);
grid on;
xlabel('Iteration');
ylabel('Best objective value');
title('PSO Convergence');

%% Objective function (identical to the DE version)
function cost = pidObjective(gains, G, time, w1, w2, w3, w4)

    persistent warned
    if isempty(warned)
        warned = false;
    end

    badCost = 1e12;

    try
        controller = pid(gains(1), gains(2), gains(3));
        closedLoop = feedback(controller * G, 1);

        if ~isstable(closedLoop)
            cost = badCost;
            return;
        end

        t = time(:);
        y = step(closedLoop, t);
        y = y(:);

        if any(~isfinite(y))
            cost = badCost;
            return;
        end

        reference = ones(size(y));
        errorSignal = reference - y;

        info = stepinfo(y, t, 1);
        if ~isfinite(info.RiseTime) || ~isfinite(info.SettlingTime)
            cost = badCost;
            return;
        end

        iaeCost = trapz(t, abs(errorSignal));
        overshootCost = trapz(t, max(y - reference, 0));

        % Reference scales make the dimensionless terms comparable.
        iaeRef = 1.0;          % unit-step IAE scale (s)
        riseTimeRef = 1.0;     % seconds
        overshootRef = 0.10;   % overshoot area scale (s)
        settlingTimeRef = 2.0;% seconds
        cost = w1 * (iaeCost / iaeRef) + ...
               w2 * (info.RiseTime / riseTimeRef) + ...
               w3 * (overshootCost / overshootRef) + ...
               w4 * (info.SettlingTime / settlingTimeRef);

        if ~isfinite(cost)
            cost = badCost;
        end

    catch ME
        if ~warned
            warning('pidObjective failed: %s', ME.message);
            warned = true;
        end
        cost = badCost;
    end
end
