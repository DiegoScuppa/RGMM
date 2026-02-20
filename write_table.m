%This file writes the Latex table with mean and std of iterations, cpu-time, 
%cost evaluations and gradient evaluations, and #failures for each problems

clearvars; close all;

folder = fullfile(pwd, 'results');
tol = 1e-6;
algos = {'RGMM', 'RBB', 'RCG', 'RTR', 'RLBFGS'};
numAlgos = numel(algos);

outfile = fullfile(pwd, 'table_results_median_std.tex');

files = dir(fullfile(folder, 'results_*.mat'));
[~, idxsort] = sort({files.name});
files = files(idxsort);
numFiles = numel(files);

% Open Latex file
fid = fopen(outfile,'w');
fprintf(fid, '\\documentclass[a4paper,11pt]{article}\n');
fprintf(fid, '\\usepackage[utf8]{inputenc}\n');
fprintf(fid, '\\usepackage{booktabs}\n');
fprintf(fid, '\\usepackage{caption}\n');
fprintf(fid, '\\usepackage{float}\n');
fprintf(fid, '\\begin{document}\n\n');

% Cycle over the 75 problems
for f = 1:numFiles
    S = load(fullfile(folder, files(f).name));
    T = S.results;
    
    [~, fname] = fileparts(files(f).name);
    prefix = 'results_';
    if startsWith(fname, prefix)
        pname = fname(numel(prefix)+1:end);
    else
        pname = fname;
    end
    
    fprintf(fid, '%% Problem: %s\n', pname);
    fprintf(fid, '\\begin{table}[H]\n\\centering\n');
    fprintf(fid, '\\begin{tabular}{lccccc}\n');
    fprintf(fid, '\\toprule\n');
    fprintf(fid, 'Algorithm & Iterations & Time & CostEvals & GradEvals & Failures\\\\\n');
    fprintf(fid, '\\midrule\n');
    
    for a = 1:numAlgos
        algoName = algos{a};
        Ta = T(strcmp(T.Algorithm, algoName), :);
        
        if isempty(Ta)
            fprintf(fid, '%s & - & - & - & - & -\\\\\n', algoName);
            continue;
        end
        
        fail = Ta.FinalGradNorm >= tol;
        failures = sum(fail);
        
        % also include failed runs
        iter_all = Ta.Iterations;
        time_all = Ta.Time;
        cost_all = Ta.CostEvals;
        grad_all = Ta.GradEvals;
        
        % Mean and std
        iter_mean = mean(iter_all); iter_std = std(iter_all);
        time_mean = mean(time_all); time_std = std(time_all);
        cost_mean = mean(cost_all); cost_std = std(cost_all);
        grad_mean = mean(grad_all); grad_std = std(grad_all);
        
        fprintf(fid, '%s & $%.1f \\pm %.1f$ & $%.4f \\pm %.4f$ & $%.1f \\pm %.1f$ & $%.1f \\pm %.1f$ & %d\\\\\n', ...
            algoName, iter_mean, iter_std, time_mean, time_std, ...
            cost_mean, cost_std, grad_mean, grad_std, failures);
    end
    
    fprintf(fid, '\\bottomrule\n');
    fprintf(fid, '\\end{tabular}\n');
    fprintf(fid, '\\caption{Results for problem %s}\n', pname);
    fprintf(fid, '\\end{table}\n\n');
end

fprintf(fid, '\\end{document}\n');
fclose(fid);

