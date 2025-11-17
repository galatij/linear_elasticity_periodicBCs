function [A, L, M] = assemble(coords, elements, lambda_fun, mu_fun, b_fun)

    nn = size(coords, 1);
    ne = size(elements, 1);

    [gp, weights] = gauss(1);

    k = 1;
    Alist = zeros(36*ne,3);

    L = zeros(2*nn,1); % rhs
    M = zeros(2*nn,2); % zero-avg matrix

    % Loop over the elements
    for i = 1:ne
        nod = elements(i,:);    % 1x3
        coo = coords(nod,:);    % 3x2
        dofs = cpt_dof(nod);    
        
        [phi, dphi, detJ] = basisFunctions(coo, gp(1), gp(2));
        % phi: 1x3
        % dphi: 2x3
        wJ = weights*detJ;
        
        coo_gp = phi*coo; %%%
        lambda = lambda_fun(coo_gp);
        mu = mu_fun(coo_gp);
        b = b_fun(coo_gp);

        % Assemble local matrix
        D = [lambda+2*mu, lambda     , 0 ;
             lambda     , lambda+2*mu, 0 ;
             0          ,           0, mu];

        symGradPhi = zeros(3,6);
        symGradPhi(1,1:2:5) = dphi(1,:);
        symGradPhi(2,2:2:6) = dphi(2,:);
        symGradPhi(3,1:2:5) = dphi(2,:);
        symGradPhi(3,2:2:6) = dphi(1,:);

        Aloc = symGradPhi'*D*symGradPhi*wJ;

        % Assemble local forcing term
        Phi = zeros(2,6);
        Phi(1,1:2:5) = phi;
        Phi(2,2:2:6) = phi;

        Lloc = Phi'*b*wJ;

        % Matrix to impose zero-average
        val = wJ / 3;           % each bf integrates to 1/3 of the area
        Mloc = zeros(6,2);
        Mloc(1:2:5,1) = val;
        Mloc(2:2:6,2) = val;

        % Global assembly
        [II,JJ] = meshgrid(dofs);
        Aloc = Aloc';
        Alist(k:k+35,:) = [II(:),JJ(:),Aloc(:)];
        k = k + 36;
        L(dofs) = L(dofs) + Lloc;
        M(dofs,:) = M(dofs,:) + Mloc(:,:);

    end

    A = sparse(Alist(:,1),Alist(:,2),Alist(:,3),2*nn,2*nn,size(Alist,1));
    

end


%% USEFUL FUNCTIONS
% Return Gauss points and weights for reference triangle
function [nodes, weights] = gauss(ngauss)
    switch ngauss
        case 1
            nodes = [1/3, 1/3];    % centroid
            weights = 1/2;         % area of reference triangle
        otherwise
            error("Only 1-point rule implemented for triangles.");
    end
end

function dofs = cpt_dof(nod)
    dofs = 2*(nod-1)+[1;2];  % dofs [nod1x, nod1y, nod2x, ..., nod3y]
    dofs = dofs(:);
end

% following A. Fumagalli notation
function mat = vec(mat)
    mat = mat'; mat = mat(:);
end

% to build the symmetrized matrix sym(dphi)
function a = sym(a)
    S = [1  0   0  0;
         0 0.5 0.5 0;
         0 0.5 0.5 0;
         0  0   0  1];
    a = S*[a, zeros(2,3); zeros(2,3), a];
end

%% OLD IMPLEMENTATION
% % % %         Dloc = lambda(coo)*(vec(dphi))*(vec(dphi))'*wJ;   % 6x6 divergence matrix
% % % %         Gloc = 2*mu(coo)*(sym(dphi))'*(sym(dphi))*wJ;   % 6x6 stiffness matrix
% % % %         Lloc = b(coo) * phi' * wJ;
% % % % 
% % % %         [II,JJ] = meshgrid(dofs);
% % % % 
% % % %         Gloc = Gloc'; Dloc = Dloc';
% % % %         Alist(k:k+35,:) = [II(:),JJ(:),Gloc(:) + Dloc(:)];
% % % %         Aloc = Aloc';
% % % %         Alist(k:k+35,:) = [II(:),JJ(:),Aloc(:)];
% % % %         k = k + 36;
% % % %         L(dofs) = L(dofs) + Lloc;

