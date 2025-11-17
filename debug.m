function debug(u,A,Amod,nx, ny, dofsLR, dofsBT)

    % Size matching for the reduced matrix
    nn = size(A,1)/2;
    ndofs = nn*2;
    nnBoundary = (nx+ny)*2;
    assert(nnBoundary == (size(A,1)-size(Amod,1)), "Number of boundary nodes doesn't match!\n");


    % Periodic BCs
    tol = 1e-10;
    errLR = norm(u(dofsLR(:,1)) - u(dofsLR(:,2)));
    errBT = norm(u(dofsBT(:,1)) - u(dofsBT(:,2)));
    assert(errLR < tol && errBT < tol, "Periodic boundary condition are not being imposed!\n");
%     fprintf("Imposition of periodicity on LR sides: %.4f\n", errLR);
%     fprintf("Imposition of periodicity on BT sides: %.4f\n", errBT);

end
