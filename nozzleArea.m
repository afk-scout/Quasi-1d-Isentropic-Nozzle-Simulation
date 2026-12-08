function A = nozzleArea(dx,i, L)
    % Quasi-1D nozzle area profile
    % Parabolic converging-diverging nozzle
    % Input:
    %   x - position along nozzle (scalar or vector)
    %   L - total nozzle length
    % Output:
    %   A - area at position(s) x
    
    profile_factor = 2.2;
    choke_radius = 0.1;
    x = dx * (i-1);

    % Use element-wise operations (.^ and .*) to handle both scalar and vector input
    A = 1 + profile_factor .* (x - L/2) .^ 2;


    %A = Abar / (choke_radius ^ 2 * pi);

end