clc;
clear;
close all;

%% transfer function G(s) = 4 / (s^2 + 2s + 4)
G = tf(4, [1 2 4]);

time = linspace(0, 20, 2001);

%% PID gain bounds: [Kp Ki Kd]
% Stability of the loop requires Ki < 2*(1 + 2*Kd)*(1 + Kp)
lowerBound = [0.1  0.1  0.0];
upperBound = [10   10   2];

% Relative priorities; each performance term is normalized below.
w1 = 0.25;  % IAE tracking error
w2 = 0.15;  % Rise time
w3 = 0.40;  % Overshoot
w4 = 0.20;  % Settling time

%% Differential Evolution settings: DE/best/1/bin
populationSize = 30;
maximumGenerations = 100;
F = 0.5;      % Difference scaling factor
CR = 0.5;     % Binomial crossover probability

numberOfParameters = 3;
rng(1);       % Random-number seed.

%% Initialize population uniformly
population = lowerBound + rand(populationSize, numberOfParameters) .* ...
    (upperBound - lowerBound);

fitness = zeros(populationSize, 1);
for i = 1:populationSize
    fitness(i) = pidObjective(population(i,:), G, time, w1, w2, w3, w4);
end

[bestCost, bestIndex] = min(fitness);
bestGains = population(bestIndex, :);
bestCostHistory = zeros(maximumGenerations, 1);

%% Differential Evolution: DE/best/1/bin
for generation = 1:maximumGenerations

    oldPopulation = population;
    oldFitness = fitness;

    for i = 1:populationSize

        % Two distinct random individuals, both different from target i
        candidates = setdiff(1:populationSize, i);
        selected = candidates(randperm(numel(candidates), 2));

        x1 = oldPopulation(selected(1), :);
        x2 = oldPopulation(selected(2), :);

        % Mutation: DE/best/1
        mutant = bestGains + F * (x1 - x2);
        mutant = min(max(mutant, lowerBound), upperBound);

        % Binomial crossover (at least one mutant component is used)
        trial = oldPopulation(i, :);
        forcedIndex = randi(numberOfParameters);
        for j = 1:numberOfParameters
            if rand <= CR || j == forcedIndex
                trial(j) = mutant(j);
            end
        end

        % Greedy selection
        trialCost = pidObjective(trial, G, time, w1, w2, w3, w4);
        if trialCost < oldFitness(i)
            population(i, :) = trial;
            fitness(i) = trialCost;
        end
    end

    % Update best-so-far
    [generationBestCost, generationBestIndex] = min(fitness);
    if generationBestCost < bestCost
        bestCost = generationBestCost;
        bestGains = population(generationBestIndex, :);
    end

    bestCostHistory(generation) = bestCost;

    fprintf(['Generation %3d | Cost = %.6g | ', ...
        'Kp = %.5f | Ki = %.5f | Kd = %.5f\n'], ...
        generation, bestCost, bestGains(1), bestGains(2), bestGains(3));
end

%% Tuned PID controller (ideal): C(s) = Kp + Ki/s + Kd*s
Kp = bestGains(1);
Ki = bestGains(2);
Kd = bestGains(3);

controller = pid(Kp, Ki, Kd);
closedLoop = feedback(controller * G, 1);

[y, t] = step(closedLoop, time);
y = y(:);
t = t(:);

responseInfo = stepinfo(y, t, 1);
IAE = trapz(t, abs(1 - y));

fprintf('\nTuned PID gains\n');
fprintf('Kp = %.6f\n', Kp);
fprintf('Ki = %.6f\n', Ki);
fprintf('Kd = %.6f\n', Kd);
fprintf('Objective value = %.6g\n', bestCost);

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
title('Unit-Step Response with DE-Tuned PID');
legend('Output', 'Reference', 'Location', 'best');

%% Plot DE convergence
figure;
plot(1:maximumGenerations, bestCostHistory, 'LineWidth', 1.8);
grid on;
xlabel('Generation');
ylabel('Best objective value');
title('DE Convergence');

%% Objective function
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
