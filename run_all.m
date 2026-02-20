% This code runs all the 15 problems from Manopt, each with 15 
% combinations of parameters and 10 different initial points, comparing 
% RGMM with other solvers from Manopt (RBB, RCG, RTR, RLBFGS), 
% saving the results in .mat file (one for each problem)


% list of 15 problems and 5 combinations of parameters

problems = ["DIS","KM","SPCA","SP","LRMC","MC","TSVD","GP","RIC","ESVD",...
    "DSD", "ESDP", "PDIM", "GEC", "NE"];
parameters = {[128,500,1000,2000,5000], [50,100,200,500,1000],...
   [100,500,1000,2000,5000; 10,15,30,60,150; 2,5,10,20,50], [8,12,24,50,100],...
   [100,500,1000,2000,5000; 10,15,30,60,150; 20,50,100,200,500], [20,100,300,1000,5000],...
   [60,100,200,500,1000; 42,60,70,80,100; 5,7,8,10,15], [10,50,50,100,500; 50,100,500,1000,5000],...
   [10,20,50,100,200; 2,3,5,10,20], [10,100,1000,10000,100000],...
   [50,100,200,500,1000], [100,200,500,1000,2000], [2,5,10,20,50; 20,50,100,200,500],...
   [32,64,128,256,512], [50,100,200,500,1000; 5,10,20,50,100]};

for prob = 1:15 
    problem_name = problems(prob);
    param = parameters{prob};
    for dim = 1:5
        [results,results_mean,graphics, info_rgmm] = confronto(problem_name,param,dim);
    end
end



function [results,results_mean,graphics, info_rgmm] = confronto(problem_name,param,dim)

par = param(:,dim);

% fix a seed
rng(1)

% For each problem define manifold structure and cost/gradient, 
% as done in Manopt: see relative files for a comparison

switch problem_name

    case "DIS"
        p = 3;
        n = par(1);
        A = randn(n);
        A = (A+A')/2;
        Gr = grassmannfactory(n, p);
        problem.M = Gr;
        problem.cost = @cost_DIS;
        problem.grad = @grad_DIS;
    
    case "KM"
        m = 50;
        n = par(1);
        A = zeros(n, n, m);
        ref = diag(max(.1, 1+.1*randn(n, 1)));
        for i = 1 : m
            noise = 0.01*randn(n);
            noise = (noise + noise')/2;
            [V, D] = eig(ref + noise);
            A(:, :, i) = V*diag(max(.01, diag(D)))*V';
        end
        M = sympositivedefinitefactory(n);
        problem.M = M;
        problem.cost = @cost_KM;
        problem.grad = @grad_KM;

    case "SPCA"
        n = par(1);
        p = par(2);
        m = par(3);
        A = randn(p, n);
        gamma = 1;
        St = stiefelfactory(p, m);
        problem.M = St;
        problem.cost = @cost_SPCA;
        problem.egrad = @egrad_SPCA;

    case "SP"
        n = par(1);
        d = 3;
        epsilon = 0.0015;
        manifold = obliquefactory(n, d, 'rows');
        problem.M = manifold;
        problem.cost = @cost_SP;
        problem.egrad = @egrad_SP;

    case "LRMC"
        n = par(1);
        p = par(2);
        m = par(3);
        Rmn = euclideanlargefactory(m, n);
        desired_osf = 10;
        [~, ~, M, ~] = random_mask(m, n, p, desired_osf);      
        rtrue = m;
        Astar.U = stiefelfactory(m, rtrue).rand();
        Astar.V = stiefelfactory(n, rtrue).rand();
        Astar.S = diag(.5 + .5*rand(rtrue, 1)); 
        atrue = Rmn.sparseentries(M, Astar);
        manifold = fixedrankembeddedfactory(m, n, p);
        problem.M = manifold;
        problem.cost = @cost_LRMC;
        problem.egrad = @grad_LRMC;

    case "MC"
        n = par(1);
        A = abs(sprandsym(n, .1)); 
        D = diag(sum(A, 2));
        L = D-A;
        r = 2;
        manifold = obliquefactory(n, r, 'rows');
        problem.M = manifold;
        problem.cost = @cost_MC;
        problem.egrad = @egrad_MC;

    case "TSVD"
        n = par(1);
        m = par(2);
        p = par(3);
        A = randn(m, n);
        tuple.U = grassmannfactory(m, p);
        tuple.V = grassmannfactory(n, p);
        M = productmanifold(tuple);
        problem.M = M;
        problem.cost  = @cost_TSVD;
        problem.egrad = @egrad_TSVD;

    case "GP"
        n = 3;
        m = par(1);
        N = par(2);
        Atrue = randn(n, m);
        sigma = .3;
        A_measure = multiprod(randrot(n, N), Atrue) + sigma*randn(n, m, N);
        tuple.R = rotationsfactory(n, N);
        tuple.A = euclideanfactory(n, m);
        M = productmanifold(tuple);
        problem.M = M;
        problem.cost = @cost_GP;
        problem.grad = @grad_GP;

    case "RIC"
        N = par(1);
        K = par(2);
        B = N*(N-1)/2;
        C = eye(K);
        J = 0.2*rand(K*N,K) + 1i*rand(K*N,K);
        V = zeros(K*B,K);
        ck = 1;
        for ci = 1 : N -1
            for cj = ci + 1 : N
                V(K*(ck-1)+1:K*ck,:) = J(K*(ci-1)+1:K*ci,:)*C*J(K*(cj-1)+1:K*cj,:)';
                ck = ck + 1;
            end
        end
        SNR = 10000;% inf;
        nn = randn(K*B,K)+1i*randn(K*B,K);
        noise_var = norm(V)^2/(norm(nn)^2*SNR);
        nn = nn*sqrt(noise_var);
        V = V + nn;
        problem.M = symfixedrankYYcomplexfactory(K*N, K);
        problem.cost = @cost_RIC;
        problem.egrad = @egrad_RIC;

    case "ESVD"
        N = par(1);
        A = multiprod(multiprod(randrot(3, N), essential_hat3([0; 0; 1])), randrot(3, N));      
        M = essentialfactory(N);
        problem.M = M;
        costE  = @(E) 0.5*sum(multisqnorm(E-A));
        egradE = @(E) E - A;
        ehessE = @(E, U) U;
        problem.cost = @cost_ESVD;
        problem.egrad = @egrad_ESVD;

    case "DSD"
        n = par(1);
        sigma = 1/n^2;
        B = doubly_stochastic(abs(randn(n, n))); 
        A = max(B + sigma*randn(n, n), 0.01);
        A = (A+A')/2;
        manifold = multinomialsymmetricfactory(n);
        problem.M = manifold;
        problem.cost = @cost_DSD;
        problem.egrad = @egrad_DSD;

    case "ESDP"
        n = par(1);
        A = abs(sprandsym(n, .1));
        A = (A+A.')/2;
        p = ceil(sqrt(8*n+1)/2);
        manifold = obliquefactory(n, p, 'rows');
        problem.M = manifold;
        problem.cost = @cost_ESDP;
        problem.egrad = @egrad_ESDP;

    case "PDIM"
        n = par(1);
        m = par(2);
        A = zeros(n, n, m);
        ref = diag(max(.1, 1+.1*randn(n, 1)));
        for i = 1 : m
            noise = 0.01*randn(n);
            noise = (noise + noise')/2;
            [V, D] = eig(ref + noise);
            A(:, :, i) = V*diag(max(.01, diag(D)))*V';
        end
        M = sympositivedefinitefactory(n);
        problem.M = M;
        problem.cost = @cost_PDIM;
        problem.grad = @grad_PDIM;

    case "GEC"
        n = par(1);
        A = randn(n);
        A = (A+A')/2;
        e = ones(n, 1);
        B = spdiags([-e 2*e -e], -1:1, n, n);
        p = 3;
        gGr = grassmanngeneralizedfactory(n, p, B);  
        problem.M = gGr;
        problem.cost  = @cost_GEC;
        problem.egrad = @egrad_GEC;
   
    case "NE"
        n = par(1);
        k = par(2);
        alpha = 1;
        L = gallery('tridiag', n, -1, 2, -1);
        Gr = grassmannfactory(n, k);
        problem.M = Gr;
        problem.cost  = @cost_NE;
        problem.egrad = @egrad_NE;
        
end

% Specify handle function for each problem's cost and gradient (cf. Manopt)

function f = cost_DIS(X)
    evals.cost = evals.cost + 1;
    f = -.5*trace(X'*A*X);
end

function g = grad_DIS(X)
    evals.grad = evals.grad + 1;
    g = -Gr.egrad2rgrad(X, A*X);
end

function f = cost_KM(X)
    evals.cost = evals.cost + 1;
    f = 0;
    for k = 1 : m
        f = f + M.dist(X, A(:, :, k))^2;
    end
    f = f/(2*m);
end

function g = grad_KM(X)
    evals.grad = evals.grad + 1;
    g = M.zerovec(X);
    for k = 1 : m
        g = M.lincomb(X, 1, g, -1/m, M.log(X, A(:, :, k)));
    end
end

function store = prepare_SPCA(X, store)
    if ~isfield(store, 'ready') || ~store.ready
        store.AtX = A'*X;
        store.absAtX = abs(store.AtX);
        store.pos = max(0, store.absAtX - gamma);
        store.ready = true;
    end
end

function [f, store] = cost_SPCA(X, store)
    evals.cost = evals.cost + 1;
    store = prepare_SPCA(X, store);
    pos = store.pos;
    f = -.5*norm(pos, 'fro')^2;
end

function [G, store] = egrad_SPCA(X, store)
    evals.grad = evals.grad + 1;
    if ~isfield(store, 'G')
        store = prepare_SPCA(X, store);
        pos = store.pos;
        AtX = store.AtX;
        sgAtX = sign(AtX);
        factor = pos.*sgAtX;
        store.G = -A*factor;
    end
    G = store.G;
end

function store = prepare_SP(X, store)
    if ~isfield(store, 'ready')
        XXt = X*X';
        % Shift the exponentials by the maximum value to reduce
        % numerical trouble due to possible overflows.
        s = max(max(triu(XXt, 1)));
        expXXt = exp((XXt-s)/epsilon);
        % Zero out the diagonal
        expXXt(1:(n+1):end) = 0;
        u = sum(sum(triu(expXXt, 1)));
        store.s = s;
        store.expXXt = expXXt;
        store.u = u;
        store.ready = true;
    end
end

function [f, store] = cost_SP(X, store)
    evals.cost = evals.cost + 1;
    store = prepare_SP(X, store);
    u = store.u;
    s = store.s;
    f = s + epsilon*log(u);
end

function [G, store] = egrad_SP(X, store)
    evals.grad = evals.grad + 1;
    store = prepare_SP(X, store);
    G = store.expXXt*X / store.u;
end

function store = prepare_LRMC(X, store)
    if ~isfield(store, 'residue')
        store.residue = Rmn.sparseentries(M, X) - atrue;
    end
end

function [f, store] = cost_LRMC(X, store)
    evals.cost = evals.cost + 1;
    store = prepare_LRMC(X, store);
    f = .5*norm(store.residue)^2;
end

function [g, store] = grad_LRMC(X, store)
    evals.grad = evals.grad + 1;
    store = prepare_LRMC(X, store);
    g = replacesparseentries(M, store.residue);
end

function store = prepare_MC(Y, store)
    if ~isfield(store, 'LY')
        store.LY = L*Y;
    end
end

function [f, store] = cost_MC(Y, store)
    evals.cost = evals.cost + 1;
    store = prepare_MC(Y, store);
    LY = store.LY;
    f = -(Y(:)'*LY(:))/4;
end

function [g, store] = egrad_MC(Y, store)
    evals.grad = evals.grad + 1;
    store = prepare_MC(Y, store);
    LY = store.LY;
    g = -LY/2;
end

function f = cost_TSVD(X)
    evals.cost = evals.cost + 1;
    U = X.U;
    V = X.V;
    f = -.5*norm(U'*A*V, 'fro')^2;
end

function g = egrad_TSVD(X)
    evals.grad = evals.grad + 1;
    U = X.U;
    V = X.V;
    AV = A*V;
    AtU = A'*U;
    g.U = -AV*(AV'*U);
    g.V = -AtU*(AtU'*V);
end

function [f, store] = cost_GP(X, store)
    evals.cost = evals.cost + 1;
    if ~isfield(store, 'E')
        R = X.R;
        A = X.A;
        store.E = multiprod(R, A) - A_measure;
    end
    E = store.E;
    f = (E(:)'*E(:))/(2*N);
end

function [g, store] = grad_GP(X, store)
    evals.grad = evals.grad + 1;
    R = X.R;
    A = X.A;
    if ~isfield(store, 'E')
        [~, store] = cost_GP(X, store);
    end
    E = store.E;
    egrad.R = multiprod(E, A'/N);
    egrad.A = A - mean(multiprod(multitransp(R), A_measure), 3);
    g = M.egrad2rgrad(X, egrad);
    store.egrad = egrad;
end

function fval = cost_RIC(x)
    evals.cost = evals.cost + 1;
    fval = 0.0;
    ck = 1;
    for p = 1 : N - 1
        for q = p + 1 : N
            res = V(K*(ck-1)+1:K*ck,:) - x(K*(p-1)+1:K*p,:)*C*x(K*(q-1)+1:K*q,:)';
            fval = fval + real(res(:)'*res(:)); 
            ck = ck + 1;
        end
    end
end

function grad = egrad_RIC(x)
    evals.grad = evals.grad + 1;
    grad = zeros(K*N, K);
    ck = 1;
    for p = 1 : N - 1
        for q = p+1 : N
            res = 2*(V(K*(ck-1)+1:K*ck,:) - x(K*(p-1)+1:K*p,:)*C*x(K*(q-1)+1:K*q,:)');
            grad(K*(p-1)+1:K*p,:) = grad(K*(p-1)+1:K*p,:) - res*x(K*(q-1)+1:K*q,:)*C';
            grad(K*(q-1)+1:K*q,:) = grad(K*(q-1)+1:K*q,:) - res'*x(K*(p-1)+1:K*p,:)*C;
            ck = ck + 1;
        end
    end
end

function val = cost_ESVD(X)
    evals.cost = evals.cost + 1;
    val = essential_costE2cost(X, costE); % Cost
end

function g = egrad_ESVD(X)
    evals.grad = evals.grad + 1;
    g = essential_egradE2egrad(X, egradE); % Converts gradient in E to X.
end

function f = cost_DSD(X)
    evals.cost = evals.cost + 1;
    f = 0.5*norm(A-X, 'fro')^2;
end

function g = egrad_DSD(X)
    evals.grad = evals.grad + 1;
    g = X - A;
end

function store = prepare_ESDP(Y, store)
    if ~isfield(store, 'AY')
        store.AY = A*Y;
    end
end

function [f, store] = cost_ESDP(Y, store)
    evals.cost = evals.cost + 1;
    store = prepare_ESDP(Y, store);
    f = .5*sum(store.AY .* Y, 'all');
end

function [G, store] = egrad_ESDP(Y, store)
    evals.grad = evals.grad + 1;
    store = prepare_ESDP(Y, store);
    G = store.AY;
end

function [f, store] = cost_PDIM(X, store)
    evals.cost = evals.cost + 1;
    f = 0;
    for k = 1 : m
        f = f + M.dist(X, A(:, :, k))^2;
    end
    f = f/(2*m);
end

function [g, store] = grad_PDIM(X, store)
    evals.grad = evals.grad + 1;
    g = M.zerovec(X);
    for k = 1 : m
        g = M.lincomb(X, 1, g, -1/m, M.log(X, A(:, :, k)));
    end
end

function f = cost_GEC(X)
    evals.cost = evals.cost + 1;
    f = -trace(X'*A*X);
end

function g = egrad_GEC(X)
    evals.grad = evals.grad + 1;
    g = -2*(A*X);
end

function f = cost_NE(X)
    evals.cost = evals.cost + 1;
    rhoX = sum(X.^2, 2);
    f = 0.5*trace(X'*(L*X)) + (alpha/4)*(rhoX'*(L\rhoX));
end

function g = egrad_NE(X)
    evals.grad = evals.grad + 1;
    rhoX = sum(X.^2, 2);
    g = L*X + alpha*diag(L\rhoX)*X;
end


% Comparison among solvers

algs = {@rgmm, @barzilaiborwein, @conjugategradient, @trustregions, @rlbfgs};
alg_names = {'RGMM', 'RBB', 'RCG', 'RTR', 'RLBFGS'};

% 10 initial different random initial points
n_inits = 10; 

%prepare a table for saving the results
results = table();

tol = 10^-6; 
max_time = 600;
max_iter = 5*10^4;

for i = 1:n_inits

    % generate a random initial point (the same for the 5 solvers)
    rng(i)
    if problem_name == "LRMC"
        X0_USV.U = stiefelfactory(m, p).rand();
        X0_USV.V = stiefelfactory(n, p).rand();
        X0_USV.S = diag(rand(p, 1))/1000;
        x0 = X0_USV;
    else
        x0 = problem.M.rand(); 
    end

    evals = struct('cost', 0, 'grad', 0, 'hess', 0);

    [~, grad0] = getCostGrad(problem, x0);
    norm0 = problem.M.norm(x0, grad0);  %stop if norm<tol*norm0
    
    for a = 1:numel(algs)

        solver = algs{a};

        % before starting, run few iterations, as the first call is always
        % more time consuming
        if a==1 && i==1
            evals = struct('cost', 0, 'grad', 0, 'hess', 0);
            options = struct();
            options.tolgradnorm = tol * norm0;
            options.maxiter = 3;
            options.maxtime = max_time;
            options.verbosity = 1;
            [~, ~, ~, ~] = solver(problem, x0, options);         
        end

        disp(alg_names{a})
        evals = struct('cost', 0, 'grad', 0, 'hess', 0);
        options = struct();
        options.tolgradnorm = tol * norm0;
        options.maxiter = max_iter;
        options.maxtime = max_time;
        options.verbosity = 1;

        t_start = tic;
        [~, xcost, info, ~] = solver(problem, x0, options);
        elapsed = toc(t_start);
        
        % Save data in the new row of the table
        new_row = {
            alg_names{a}, ...
            i, ...
            numel(info), ...              % # iterations
            evals.cost, ...
            evals.grad, ...
            elapsed, ...
            xcost, ...
            info(end).gradnorm/norm0 ...
        };
        
        results = [results; new_row];

    end

end

results.Properties.VariableNames = ...
    {'Algorithm','InitID','Iterations','CostEvals','GradEvals','Time','FinalCost','FinalGradNorm'};

%display and save results
disp(results);
save(['results/results_',char(problem_name),'_',int2str(dim),'.mat'], 'results');

%compute and display average results
varsToAvg = ["Time","Iterations","CostEvals","GradEvals"];
results_mean = groupsummary(results(results.FinalGradNorm < tol, :), "Algorithm", "mean", varsToAvg);
results_mean.Properties.VariableNames = ...
    {'Algorithm','#success','Time','Iter','CostEvals','GradEvals'};
disp(results_mean);

end





%% Function used in the LRMC problem

% This function aims to select osf*r*(m+n-r) entries uniformly at random
% out of a matrix of size m-by-n, where osf is the oversampling factor.
% The output is a sparse matrix M of size m-by-n with 
function [I, J, M, osf] = random_mask(m, n, r, osf)
    % Expected number of collisions in a random sample of b numbers among a
    % numbers with replacement.
    expected_redundant = @(a, b) ceil(b + a*(((a-1)/a)^b - 1));
    % We'll select a few more to make up for collisions.
    desired_sample_size = round(osf*r*(m+n-r));
    initial_sample_size = desired_sample_size + ...
                            4*expected_redundant(m*n, desired_sample_size);
    sample = unique(randi(m*n, initial_sample_size, 1));
    % With high probability, we have too many in our sample.
    % Trim uniformly at random until we have just the right number.
    while numel(sample) > desired_sample_size
        to_delete = unique(randi(numel(sample), ...
                           numel(sample) - desired_sample_size, 1));
        sample(to_delete) = [];
    end
    % Update the actual sample size and oversampling factor.
    sample_size = length(sample);
    osf = sample_size/(r*(m+n-r));
    % Convert the sampled linear indices into (i, j) pairs and a mask M.
    [I, J] = ind2sub([m, n], sample);
    M = sparse(I, J, ones(sample_size, 1));
end
