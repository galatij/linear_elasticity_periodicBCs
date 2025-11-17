function u = solveSystem(Ared, Lred, Mred, map, loc, zero_avg)
    if zero_avg
        Aaug = [Ared,  Mred;
                Mred', zeros(2)];
        Laug = [Lred; 0; 0];
        u_aug = Aaug \ Laug;
        u_red = u_aug(1:end-2);
    else
        u_red = Ared \ Lred;
    end
    u = u_red(loc(map));
end