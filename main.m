clear
clc
%% DATA
zero_avg = true;
% physical parameters
heterType = "verLayer";     % "horLayer", "verLayer", "periodic", etc. etc.
lambda0 = [1,100];
mu0 = [10,100];
b0 = [0 , 1;      % [bx1, bx2;
      1 , 0];      %  by1, by2]

% discretization
Lx = 10;
Ly = 10;
nx = 50;
ny = 50;

lambda_fun = @(x) computeLambda(lambda0, heterType, Lx, Ly, x);
mu_fun = @(x) computeMu(mu0, heterType, Lx, Ly, x);
b_fun = @(x) computeForce(b0, heterType, Lx, Ly, x);

% compute mesh
[coords, elements] = mesh(Lx, Ly, nx, ny);

% generate useful information for handling the periodic boundary conditions
[map, dofsLR, dofsBT] = boundaryManager(coords, nx, ny, Lx, Ly);

% assembly
[A ,L, M] = assemble(coords, elements, lambda_fun, mu_fun, b_fun);

% periodic boundary conditions
[Ared, Lred, map, loc, Mred] = periodicBC(A, L, map, M, zero_avg);

% solve the linear system
u = solveSystem(Ared, Lred, Mred, map, loc, zero_avg);

% postprocess
makePlot(coords, u, nx, ny)



%% Useful functions
function lambda = computeLambda(lambda0, heterType, Lx, Ly, coords)
    % DEBUGGED
    x = coords(:,1);
    y = coords(:,2);
    
    switch heterType
        case "horLayer"
            if (y <= Ly/2)
                lambda = lambda0(1);
            else
                lambda = lambda0(2);
            end
    
        case "verLayer"
            if (x <= Lx/2)
                lambda = lambda0(1);
            else
                lambda = lambda0(2);
            end

        case "periodic"
            lambda = lambda0(1) * (1 + 0.5 * sin(2*pi*x/Lx) .* cos(2*pi*y/Ly));
    
        otherwise
            error("Unknown heterogeneity type: %s", heterType);
    end
end

function mu = computeMu(mu0, heterType, Lx, Ly, coords)
    % DEBUGGED
    x = coords(:,1);
    y = coords(:,2);
    
    switch heterType
        case "horLayer"
            if (y <= Ly/2)
                mu = mu0(1);
            else
                mu = mu0(2);
            end
    
        case "verLayer"
            if (x <= Lx/2)
                mu = mu0(1);
            else
                mu = mu0(2);
            end

        case "periodic"
            mu = mu0(1) * (1 + 0.5 * sin(2*pi*x/Lx) .* cos(2*pi*y/Ly));
    
        otherwise
            error("Unknown heterogeneity type: %s", heterType);
    end
end

function b = computeForce(b0, heterType, Lx, Ly, coords)

    x = coords(:,1);
    y = coords(:,2);
    
    switch heterType
        case "horLayer"
            if (y <= Ly/2)
                b = b0(:,1);
            else
                b = b0(:,2);
            end
    
        case "verLayer"
            if (x <= Lx/2)
                b = b0(:,1);
            else
                b = b0(:,2);
            end
    
        case "periodic"
            b = b0(:,1) * (1 + 0.5 * sin(2*pi*x/Lx) .* cos(2*pi*y/Ly));
    
        otherwise
            error("Unknown heterogeneity type: %s", heterType);
    end

end