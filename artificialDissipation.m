function S = artificialDissipation(epsilon, Uc, ni, dx, L, cv, R)
% ARTIFICIALDISSIPATION2  Jameson-style pressure-switched dissipation
% acting on the CONSERVED vector Uc = [rho*A; rho*V*A; rho*Et*A].
%
% Same pressure sensor as the primitive version, but the smoothing is
% applied to the conserved variables (so it stays conservative), and the
% pressure is recovered from Uc rather than read directly.

    S = zeros(size(Uc));

    % --- recover pressure from the conserved vector ---
    A = zeros(1,ni);
    for i = 1:ni
        A(i) = nozzleArea(dx, i, L);
    end
    rho = Uc(1,:) ./ A;
    V   = Uc(2,:) ./ Uc(1,:);
    Et  = Uc(3,:) ./ Uc(1,:);
    T   = (Et - 0.5 .* V.^2) ./ cv;
    p   = rho .* R .* T;

    for i = 2:ni-1
        nu = epsilon .* abs(p(i+1) - 2*p(i) + p(i-1)) ...
                     ./ (p(i+1) + 2*p(i) + p(i-1));
        S(1,i) = nu .* (Uc(1,i+1) - 2*Uc(1,i) + Uc(1,i-1));
        S(2,i) = nu .* (Uc(2,i+1) - 2*Uc(2,i) + Uc(2,i-1));
        S(3,i) = nu .* (Uc(3,i+1) - 2*Uc(3,i) + Uc(3,i-1));
    end

    % Zero dissipation at the boundary COLUMNS (nodes 1 and ni)
    S(:,1)  = 0; % inlet node
    S(:,ni) = 0; % exit node
end
