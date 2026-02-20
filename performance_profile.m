% This code generates the CPU-time (or Iterations/CostEvals/GradEvals) 
% performance profile 


folder = fullfile(pwd, 'results');

algos = {'RGMM', 'RBB', 'RCG', 'RTR', 'RLBFGS'};
tol = 1e-6;
failure_penalty = 1e20;  

files = dir(fullfile(folder, 'results_*.mat'));
numP = numel(files);    
numA = numel(algos);

numRuns = 10;                  
numTotalP = numP * numRuns;    % #instances

times = zeros(numTotalP, numA);


%% Loop on problems
row = 1;   % indice globale problema-run

for p = 1:numP
    
    data = load(fullfile(folder, files(p).name));
    T = data.results;
    
    fprintf("Problema %d: %s\n", p, files(p).name);
    
    for r = 1:numRuns   % loop on runs (InitID)
        
        for a = 1:numA
            algo_name = algos{a};
            
            % Extract a run
            Ta = T(strcmp(T.Algorithm, algo_name) & T.InitID == r, :);
            
            if isempty(Ta)
                times(row, a) = failure_penalty;
                continue;
            end
            
            % Check failure
            if Ta.FinalGradNorm > tol
                times(row, a) = failure_penalty;
            else
                times(row, a) = Ta.Time;
                % instead of time, consider Iterations, CostEvals or GradEvals:
                % times(row, a) = Ta.Iterations;
                % times(row, a) = Ta.CostEvals;
                % times(row, a) = Ta.GradEvals;
            end
            
        end
        
        row = row + 1;
    end
end


%% Figure with performance profile
best = min(times, [], 2);         % best algorithm for each run
rho = times ./ best;              % ratio r_{p,a}

% log-scale from 1 to 100
tau = logspace(0, 2, 500);       

fontsize = 20;
markers = {'o','^','s','d','v'};

figure; hold on;
for a = 1:numA
    y = arrayfun(@(t) mean(rho(:,a) <= t), tau);

    x_mark = [1 2 5 10 20 50 100];
    idx = arrayfun(@(x) find(abs(tau-x)==min(abs(tau-x)),1), x_mark);

    plot(tau, y, ...
        'LineWidth', 2, ...
        'Marker', markers{a}, ...
        'MarkerIndices', idx, ...
        'MarkerSize', 5, ...
        'MarkerFaceColor','auto');
end

set(gca,'XScale','log')
xlim([1 100])
ylim([0 1.005])

xlabel('$\tau$', 'Interpreter','latex', 'FontSize', fontsize);
ylabel('$\pi_S(\tau)$', 'Interpreter','latex', 'FontSize', fontsize);
title('Performance Profile (CPU Time)', ...
      'Interpreter','latex', 'FontSize', fontsize);

legend(algos, 'Location','SouthEast', ...
       'Interpreter','latex', 'FontSize', fontsize);

grid on;

ax = gca;
ax.TickLabelInterpreter = 'latex';   
ax.FontSize = fontsize;            
