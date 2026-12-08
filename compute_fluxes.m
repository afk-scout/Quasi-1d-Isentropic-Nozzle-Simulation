function dUcdt = compute_fluxes(Uc, ni, dx, L, cv, R)
% COMPUTE_FLUXES2  Quasi-1D nozzle RHS in CONSERVATIVE variables.
%
%   main2.m marches the CONSERVED (area-weighted) vector directly:
%       Uc(1,:) = rho*A          (mass)
%       Uc(2,:) = rho*V*A        (momentum)
%       Uc(3,:) = rho*Et*A       (total energy)  with Et = cv*T + 0.5*V^2
%
%   Governing form (Anderson, quasi-1D):
%       d(Uc)/dt + d(Fc)/dx = Jc
%   where
%       Fc = [ rho*V*A ;  (rho*V^2 + p)*A ;  (rho*Et + p)*V*A ]
%       Jc = [ 0 ;  p*dA/dx ;  0 ]      (pressure-area source, momentum only)
%       p  = rho*R*T
%
%   Returns dUcdt (3 x ni) so main2.m can MacCormack-march Uc directly.
%   No conversion back to primitive rates -- this is the strict
%   conservative march, which keeps a captured normal shock pinned.

    gamma = (cv + R) / cv;   %#ok<NASGU>  % kept for clarity / future use

    dUcdt = zeros(3, ni);

    % Area at every node (and its derivative for the source term)
    A = zeros(1,ni);
    for i = 1:ni
        A(i) = nozzleArea(dx, i, L);
    end

    % ----- Recover primitive fields from the conserved vector -------------
    %   rho = Uc1 / A
    %   V   = Uc2 / Uc1
    %   Et  = Uc3 / Uc1
    %   T   = (Et - 0.5*V^2) / cv
    rho = Uc(1,:) ./ A;
    V   = Uc(2,:) ./ Uc(1,:);
    Et  = Uc(3,:) ./ Uc(1,:);
    T   = (Et - 0.5 .* V.^2) ./ cv;

    % Thermodynamics
    p  = rho .* R .* T;               % ideal gas

    % Physical fluxes  Fc = [rho*V*A; (rho*V^2 + p)*A; (rho*Et + p)*V*A]
    F1 = rho .* V .* A;
    F2 = (rho .* V.^2 + p) .* A;
    F3 = (rho .* Et + p) .* V .* A;

    % Interior nodes: conservative central difference of the flux divergence
    % plus the pressure-area source term in the momentum equation.
    for i = 2:1:(ni-1)

        % d(Fc)/dx via 2nd-order central difference
        dF1dx = (F1(i+1) - F1(i-1)) / (2*dx);
        dF2dx = (F2(i+1) - F2(i-1)) / (2*dx);
        dF3dx = (F3(i+1) - F3(i-1)) / (2*dx);

        % dA/dx (central) for the source term
        dAdx = (A(i+1) - A(i-1)) / (2*dx);

        % Source vector: pressure-area term acts on momentum only
        J1 = 0;
        J2 = p(i) * dAdx;
        J3 = 0;

        % Conserved-variable time derivatives:  dUc/dt = -dFc/dx + Jc
        dUcdt(1,i) = -dF1dx + J1;
        dUcdt(2,i) = -dF2dx + J2;
        dUcdt(3,i) = -dF3dx + J3;
    end
end
