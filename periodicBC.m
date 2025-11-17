function [Ared, Lred, map, loc, Mred] = periodicBC(A, L, map, M, zero_avg)
% Impose periodic boundary conditions + zero-average constraint
%%OUTPUT: reduced matrices and rhs, maps to reconstruct the full displacement

    % to handle the corners: collapse to a single dof
    for i = 1:length(map)
        while map(i) ~= map(map(i))
            map(i) = map(map(i));
        end
    end

    % loc(map(i)) gives the reduced index of the full dof i:
    indepDofs = unique(map);     % list of independent dofs
    nRed = length(indepDofs);
    loc = zeros(size(map));
    loc(indepDofs) = 1:nRed;

    [II, JJ, VV] = find(A);
    IIr = loc(map(II));
    JJr = loc(map(JJ));
    Ared = sparse(IIr, JJr, VV, nRed, nRed);
    Lred = accumarray(loc(map(:))', L, [nRed 1]);

    if nargin > 3 && ~isempty(M)
        Mred = zeros(nRed, 2);
        Mred(:,1) = accumarray(loc(map(:))', M(:,1), [nRed 1]);   % x
        Mred(:,2) = accumarray(loc(map(:))', M(:,2), [nRed 1]);
    else
        Mred = [];
    end
    if ~zero_avg
        % kill rigid body motions
        cornerNode = 1;
        fix = loc(map(2*cornerNode-1));
        Ared(fix,:) = 0; Ared(:,fix) = 0; Ared(fix,fix) = 1; Lred(fix) = 0;
        fix = loc(map(2*cornerNode));
        Ared(fix,:) = 0; Ared(:,fix) = 0; Ared(fix,fix) = 1; Lred(fix) = 0;
    end
end

