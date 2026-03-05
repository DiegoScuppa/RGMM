function [x, cost, info, options] = rgmm(problem, x, options)
% Riemannian Gradient Method with Momentum.
%
% function [x, cost, info, options] = rgmm(problem)
% function [x, cost, info, options] = rgmm(problem, x0)
% function [x, cost, info, options] = rgmm(problem, x0, options)
% function [x, cost, info, options] = rgmm(problem, [], options)
%
% Apply the RGMM minimization algorithm to the problem defined
% in the problem structure, starting at x0 if it is provided (otherwise, at
% a random point on the manifold). To specify options whilst not specifying
% an initial guess, give x0 as [] (the empty matrix).
%
% The algorithm uses its own special monotone line-search strategy.
% Therefore, no line-search algorithm should be specified in the problem
% structure or in the options structure.
%
% In most of the examples bundled with the toolbox (see link below), the
% solver can be replaced by the present one if need be.
%
% The outputs x and cost are the last reached point on the manifold and its
% cost. The struct-array info contains information about the iterations:
%   iter : the iteration number (0 for the initial guess)
%   cost : cost value
%   time : elapsed time in seconds
%   gradnorm : Riemannian norm of the gradient
%   stepsize : norm of the last tangent vector retracted
%   linesearch : information logged by the line-search algorithm
%   And possibly additional information logged by options.statsfun.
% For example, type [info.gradnorm] to obtain a vector of the successive
% gradient norms reached.
%
% The options structure is used to overwrite the default values. All
% options have a default value and are hence optional. To force an option
% value, pass an options structure with a field options.optionname, where
% optionname is one of the following and the default value is indicated
% between parentheses:
%
%   tolgradnorm (1e-6)
%       The algorithm terminates if the norm of the gradient drops below this.
%   maxiter (1000)
%       The algorithm terminates if maxiter iterations have been executed.
%   maxtime (Inf)
%       The algorithm terminates if maxtime seconds elapsed.
%   minstepsize (1e-10)
%       The algorithm terminates if the linesearch returns a displacement
%       vector (to be retracted) smaller in norm than this value.
%   linesearch (@linesearch_hint)
%       This option should not be changed, as the present solver has its
%       own dedicated line-search strategy.
%   strategy ('direct')
%       The strategy used for the Barzilai-Borwein stepsize
%       'direct', compute the direct step <s_k,s_k>/<s_k,y_k>
%       'inverse', compute the inverse step <s_k,y_k>/<y_k,y_k>
%       'alternate', alternates between direct and inverse step
%   lambdamax (1e3)
%       The maximum stepsize allowed by the Barzilai-Borwein method
%   lambdamin (1e-3)
%       The minimum stepsize allowed by the Barzilai-Borwein method
%   lambda0 (1)
%       The initial stepsize
%   c1 (1e-9)
%       The constant that appears in the first gradient-related condition
%   c2 (1e9)
%       The constant that appears in the second gradient-related condition
%   K (2)
%       The constant (>=1) to control the initial Armijo stepsize
%   M (5)
%       The number of previous stepsizes to control the initial Armijo stepsize
%
%   statsfun (none)
%       Function handle to a function that will be called after each
%       iteration to provide the opportunity to log additional statistics.
%       They will be returned in the info struct. See the generic Manopt
%       documentation about solvers for further information.
%   stopfun (none)
%       Function handle to a function that will be called at each iteration
%       to provide the opportunity to specify additional stopping criteria.
%       See the generic Manopt documentation about solvers for further
%       information.
%   verbosity (3)
%       Integer number used to tune the amount of output the algorithm
%       generates during execution (mostly as text in the command window).
%       The higher, the more output. 0 means silent.
%   storedepth (2)
%       Maximum number of different points x of the manifold for which a
%       store structure will be kept in memory in the storedb. If the
%       caching features of Manopt are not used, this is irrelevant. For
%       this algorithm, a store depth of 2 should always be sufficient.
%   
%
% The implementation of the RGMM is based on the paper:
% F. Leggio and D. Scuppa, "Riemannian Gradient Method with Momentum",
% submitted, 2026, available at https://arxiv.org/abs/2603.04078
%
% The code is written modyfing the Manopt's "barzilaiborwein.m", based on the paper:
%
% B. Iannazzo, M. Porcelli, "The Riemannian Barzilai-Borwein method with 
% nonmonotone line-search and the matrix geometric mean computation",
% IMA Journal of Numerical Analysis, 2018, https://doi.org/10.1093/imanum/drx015.
%
% See also: steepestdescent conjugategradient trustregions barzilaiborwein

% Original author: Diego Scuppa, February 20, 2026
    
    % Verify that the problem description is sufficient for the solver.
    if ~canGetCost(problem)
        warning('manopt:getCost', ...
                'No cost provided. The algorithm will likely abort.');  
    end
    if ~canGetGradient(problem) && ~canGetApproxGradient(problem)
        % Note: we do not give a warning if an approximate gradient is
        % explicitly given in the problem description, as in that case the
        % user seems to be aware of the issue.
        warning('manopt:getGradient:approx', ...
               ['No gradient provided. Using an FD approximation instead (slow).\n' ...
                'It may be necessary to increase options.tolgradnorm.\n' ...
                'To disable this warning: warning(''off'', ''manopt:getGradient:approx'')']);
       problem.approxgrad = approxgradientFD(problem);
    end

    % Ensure options exists as a structure
    if ~exist('options', 'var') || isempty(options)
        options = struct();
    end
    
    % Set local defaults here
    localdefaults.minstepsize = 1e-10;
    localdefaults.maxiter = 1000;
    localdefaults.tolgradnorm = 1e-6;

    % Upper and lower bound for the Barzilai-Borwein stepsize
    localdefaults.lambdamax = 1e3;
    localdefaults.lambdamin = 1e-3;
    % Initial stepsize
    localdefaults.lambda0 = 1;
    % Default values for constants in gradient-related conditions
    localdefaults.c1 = 1e-9;
    localdefaults.c2 = 1e9;

    % Default values for constants for the control of the initial Armijo stepsize
    localdefaults.K = 2;
    localdefaults.M = 5;

    % Barzilai-Borwein strategy (direct, inverse or alternate)
    localdefaults.strategy = 'direct';

    % Line-search parameters
    % 1) Make sure the user didn't try to define a line search
    if canGetLinesearch(problem) || isfield(options, 'linesearch')
        error('manopt:RGMM:ls', ...
              ['The problem structure may not specify a line-search ' ...
               'hint for the RGMM solver,\nand the options structure ' ...
               'may not specify a line-search algorithm for RGMM.']);
    end
    % 2) Define the line-search parameters
    problem.linesearch = @(x, d, storedb, key) 1;
    options.linesearch = @linesearch_hint;
    % The Armijo sufficient decrease parameter
    localdefaults.ls_suff_decr = 1e-4;

    
    % Merge global and local defaults, then merge w/ user options, if any.
    localdefaults = mergeOptions(getGlobalDefaults(), localdefaults);
    options = mergeOptions(localdefaults, options); 

    
    % Shorthands for some parameters
    strategy = options.strategy;
    lambdamax = options.lambdamax;
    lambdamin = options.lambdamin;
    lambda0 = options.lambda0;
    c1 = options.c1;
    c2 = options.c2;
    K = options.K;
    M = options.M;

    % allocate memory for the previous M stepsizes
    steps = zeros(M,1);
    
    timetic = tic();
    
    
    % If no initial point x is given by the user, generate one at random.
    if ~exist('x', 'var') || isempty(x)
        x = problem.M.rand();
    end

    % Create a store database and get a key for the current x
    storedb = StoreDB(options.storedepth);
    key = storedb.getNewKey();
    
    % Compute objective-related quantities for x
    [cost, grad] = getCostGrad(problem, x, storedb, key);
    gradnorm = problem.M.norm(x, grad);

    % Some variables below need to store information about iterations. We
    % preallocate for a reasonable amount of intended iterations to avoid
    % memory re-allocations.
    mem_init_size = min(10000, options.maxiter+1);
   
    % Iteration counter (at any point, iter is the number of fully executed
    % iterations so far)
    iter = 0;
    
    % Set the initial stepsize
    lambda = lambda0;

    % Save stats in a struct array info, and preallocate.
    stats = savestats();
    info(1) = stats;
    info(mem_init_size).iter = [];
    
    if options.verbosity >= 2
        fprintf(' iter\t                cost val\t     grad. norm\n');
    end


    % Start iterating until stopping criterion triggers
    while true

        % Display iteration information
        if options.verbosity >= 2
            fprintf('%5d\t%+.16e\t%.8e\n', iter, cost, gradnorm);
        end
        
        % Start timing this iteration
        timetic = tic();
        
        % Run standard stopping criterion checks
        [stop, reason] = stoppingcriterion(problem, x, options, ...
                                                             info, iter+1);
        
        % If none triggered, run specific stopping criterion check
        if ~stop && stats.stepsize < options.minstepsize
            stop = true;
            reason = sprintf(['Last stepsize smaller than minimum '  ...
                              'allowed; options.minstepsize = %g.'], ...
                              options.minstepsize);
        end
    
        if stop
            if options.verbosity >= 1
                fprintf([reason '\n']);
            end
            break;
        end
        
        if iter == 0 || ~ys_positive
            % Pick the descent direction as the (scaled) negative gradient
            desc_dir = problem.M.lincomb(x, -lambda, grad);
            df0 = -lambda * gradnorm^2;
            dnorm = lambda * gradnorm;
        else
            df0 = -alpha * gradnorm^2 + beta * g_s; % <d,g>
            dnorm = sqrt(alpha^2 * gradnorm^2 - 2*alpha*beta * g_s + beta^2 * s_2); % ||d||
   
            % Verify gradient-related conditions
            if df0 <= - c1 * gradnorm^2 && dnorm <= c2 * gradnorm
                desc_dir = problem.M.lincomb(x, -alpha, grad, beta, Stransp);
            else
                if options.verbosity >= 3
                    fprintf(['info: got a not gradient-related direction '...
                     '(<d,g>/||g||^2 = %2e, ||d||/||g|| = %2e), reset to the '...
                     'BB direction.\n'], df0/gradnorm^2, dnorm/gradnorm);
                end
                % Pick the descent direction as the scaled negative gradient
                desc_dir = problem.M.lincomb(x, -lambda, grad);
                dnorm = lambda * gradnorm;
                df0 = -lambda * gradnorm^2;
            end     
        end
    
        % check if the initial stepsize is too large
        step = max(steps);
        if (iter > 0) && (dnorm > K * step) && (K * step > 1e-9 * dnorm)
            desc_dir = problem.M.lincomb(x, K*step/dnorm, desc_dir);
        end

        % Execute the monotone line search
        [stepsize, newx, newkey, lsstats] = ...
            options.linesearch(problem, x, desc_dir, cost, ...
                            df0, options, storedb, key);
        
        steps(mod(iter,M)+1) = stepsize;

        % Compute the new cost-related quantities for newx
        [newcost, newgrad] = getCostGrad(problem, newx, storedb, newkey);
        newgradnorm = problem.M.norm(newx, newgrad);
 
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % COMPUTING DIRECTION + BARZILAI-BORWEIN STRATEGY
       
        % Transport the old gradient to newx
        grad_transp = problem.M.transp(x, newx, grad);

        % Compute the difference between grandients 
        Y = problem.M.lincomb(newx, 1, newgrad, -1, grad_transp);

        % Compute the transported step
        desc_dir_transp = problem.M.transp(x, newx, desc_dir);
        Stransp = problem.M.lincomb(x, lsstats.alpha, desc_dir_transp); 

        y_s = problem.M.inner(newx, Stransp, Y); % <y,s>

        % check if <y,s> is positive

        if y_s <= 0
            if options.verbosity >= 3
                fprintf(['<y,s> <= 0'...
                 '(<y,s> = %2e), reset to the '...
                 'BB direction with lambda_max.\n'], y_s);
            end
            lambda = lambdamax;
            ys_positive = false;
            alpha = NaN;
            beta = NaN;

        else
            ys_positive = true;
            s_2 = problem.M.norm(newx, Stransp)^2;  % ||s||^2

            % Compute the new Barzilai-Borwein step following the strategy

            % direct strategy
            if strcmp(strategy, 'direct')
                lambda = min( lambdamax, max(lambdamin, s_2/y_s) );
            
            % inverse strategy
            elseif strcmp(strategy, 'inverse')
                y_2 = problem.M.norm(newx, Y)^2; % ||y||^2
                lambda = min( lambdamax, max(lambdamin, y_s/y_2) );
    
            % alternate strategy
            else
                if mod(iter,2)==0
                    lambda = min( lambdamax, max(lambdamin, s_2/y_s) );
                else
                    y_2 = problem.M.norm(newx, Y)^2; 
                    lambda = min( lambdamax, max(lambdamin, y_s/y_2) );
                end  
            end

            g_s = problem.M.inner(newx, Stransp, newgrad); % <g,s>
            g_y = problem.M.inner(newx, Y, newgrad); % <g,y>
            alpha = lambda * (y_s * newgradnorm^2 - g_y * g_s) / y_s / (newgradnorm^2 - g_s^2/s_2);
            beta = (alpha * g_y - g_s) / y_s;
        end

        
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
        % Update iterate info
        storedb.removefirstifdifferent(key, newkey);
        x = newx;
        key = newkey;
        cost = newcost;
        grad = newgrad;
        gradnorm = newgradnorm;

        % iter is the number of iterations we have accomplished.
        iter = iter + 1;

        % Make sure we don't use too much memory for the store database.
        storedb.purge();
        
        % Log statistics for freshly executed iteration
        stats = savestats();
        info(iter+1) = stats;
        
    end
    
    info = info(1:iter+1);

    if options.verbosity >= 1
        fprintf('Total time is %f [s] (excludes statsfun)\n', ...
                info(end).time);
    end
    
    
    
    % Routine in charge of collecting the current iteration stats
    function stats = savestats()
        stats.iter = iter;
        stats.cost = cost;
        stats.gradnorm = gradnorm;
        stats.lambda = lambda;
        if iter == 0
            stats.stepsize = NaN;
            stats.time = toc(timetic);
            stats.linesearch = [];
            stats.alpha = NaN;
            stats.beta = NaN;
        else
            stats.stepsize = stepsize;
            stats.time = info(iter).time + toc(timetic);
            stats.linesearch = lsstats;
            stats.alpha = alpha;
            stats.beta = beta;
        end
        stats = applyStatsfun(problem, x, storedb, key, options, stats);
    end
    
end