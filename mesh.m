% DEBUGGED
function [coords, elements] = mesh(Lx, Ly, nx, ny)
%%OUTPUT
% coords: Nnodes x 2 matrix of coords [x,y]
% elements: Nelem x Nnodes/elem connectivity matrix
    
    x = linspace(0,Lx, nx+1);
    y = linspace(0,Ly, ny+1);
    [X,Y] = meshgrid(x,y);
    coords = [X(:), Y(:)];
    
    elements = zeros(2*nx*ny,3);
    e = 1;
    for i = 1:nx
        for j = 1:ny
            n1 = (i - 1)*(ny+1) + j;
            n2 = n1 + 1;
            n3 = n2 + ny;
            n4 = n3 + 1;

            elements(e,:) = [n1 n3 n2];
            elements(e+1,:) = [n2 n3 n4];
            e = e + 2;
        end
    end
return
