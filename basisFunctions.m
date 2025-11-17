function [phi, dphi, detJ] = basisFunctions(coord, xi, eta)
%%INPUT:
%   - coord: 3x2 vector of coords of local nodes
%   - xi, eta: reference coords of the current gauss point

    % Local shape functions and derivatives in reference coordinates
    phi = [1 - xi - eta, xi, eta];
    dphi_ref = [-1  1  0;   % dphi/dxi
              -1  0  1];    % dphi/deta
    
    % Jacobian matrix (2x2)
    J = dphi_ref * coord;
    
    detJ = det(J);
    if detJ <= 0
        warning('Negative or zero Jacobian determinant detected!');
    end
    % Derivatives w.r.t. physical coordinates
    dphi = J' \ dphi_ref;   % 2x3 matrix: [dphi/dx; dphi/dy]

end

