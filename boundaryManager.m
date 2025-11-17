function [map, dofsLR, dofsBT] = boundaryManager(coords, nx, ny, Lx, Ly)
    nn = (nx+1)*(ny+1);
    assert(nn == size(coords,1), "nn doesn't match!\n");
    ndofs = 2*nn;
    
    tol = 1e-12;

    % Identify boundary nodes
    leftNodes   = find(abs(coords(:,1)) < tol);
    rightNodes  = find(abs(coords(:,1) - Lx) < tol);
    bottomNodes = find(abs(coords(:,2)) < tol);
    topNodes    = find(abs(coords(:,2) - Ly) < tol);

    % Match pairs of corresponding nodes (for periodicity)
    pairsLR = [];
    for i = 1:length(leftNodes)
        yi = coords(leftNodes(i),2);
        [~, j] = min(abs(coords(rightNodes,2) - yi));
        pairsLR = [pairsLR; leftNodes(i), rightNodes(j)];
    end

    pairsTB = [];
    for i = 1:length(bottomNodes)
        xi = coords(bottomNodes(i),1);
        [~, j] = min(abs(coords(topNodes,1) - xi));
        pairsTB = [pairsTB; bottomNodes(i), topNodes(j)];
    end

    map = 1:ndofs;

    % helper to return [ux, uy] dofs for node n
    getDofs = @(n) 2*(n-1) + [1;2];

    % Fill the mapping 
    dofsL = [];
    dofsR = [];
    dofsT = [];
    dofsB = [];

    allPairs = [pairsLR; pairsTB];
    
    for p = pairsLR'
        dofs_n1 = getDofs(p(1));        % take the dofs of the first node of pair p 
        dofs_n2 = getDofs(p(2));
        for dir = 1:2                   % x and y
            master = dofs_n1(dir);
            dofsL = [dofsL, master];
            slave  = dofs_n2(dir);
            dofsR = [dofsR, slave];
            map(slave) = master;
        end
    end

    for p = pairsTB'
        dofs_n1 = getDofs(p(1));        % take the dofs of the first node of pair p 
        dofs_n2 = getDofs(p(2));
        for dir = 1:2                   % x and y
            master = dofs_n1(dir);
            dofsB = [dofsB, master];
            slave  = dofs_n2(dir);
            dofsT = [dofsT, slave];
            map(slave) = master;
        end
    end

    dofsLR = [dofsL; dofsR]';
    dofsBT = [dofsB; dofsT]';


end