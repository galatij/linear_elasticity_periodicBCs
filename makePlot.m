function makePlot(coords, u, nx, ny)
% Number of nodes
nn = size(coords,1);

% Preallocate displacement magnitude
umag = zeros(nn,1);

% Compute magnitude of displacement at each node
for i = 1:nn
    ux = u(2*i-1);  % x displacement
    uy = u(2*i);    % y displacement
    umag(i) = sqrt(ux^2 + uy^2);
%% 
end

% Reshape for surface plot
X = reshape(coords(:,1), ny+1, nx+1);
Y = reshape(coords(:,2), ny+1, nx+1);
U = reshape(umag, ny+1, nx+1);

% Plot surface
figure;
surf(X, Y, U);
xlabel('x'); ylabel('y'); zlabel('|u|');
title('Displacement magnitude');
shading interp;
colorbar;
view(3);
