function Uc = applyBC(Uc, rho0, T0, ni, dx, L, cv, pb_ratio)
% APPLYBC2  Boundary conditions in CONSERVED variables.
%   Uc = [rho*A; rho*V*A; rho*Et*A],  Et = cv*T + 0.5*V^2
%
% Same physics as applyBC.m (subsonic inlet with fixed rho0,T0 and floated
% velocity; subsonic outlet with static pressure = pb and extrapolated
% V,T), but expressed on the conserved vector so main2.m stays conservative.

    R  = 287.05;
    p0 = rho0 * R * T0;

    % Back pressure that seats a normal shock in the diverging section.
    pb = pb_ratio * p0;

    % Node areas at the two boundaries
    A1  = nozzleArea(dx, 1,  L);
    Ani = nozzleArea(dx, ni, L);

    % ---- Recover interior primitives we need for extrapolation ----
    A2   = nozzleArea(dx, 2, L);
    A3   = nozzleArea(dx, 3, L);
    Anm1 = nozzleArea(dx, ni-1, L);

    rho2 = Uc(1,2) / A2;   
    V2 = Uc(2,2) / Uc(1,2);
    rho3 = Uc(1,3) / A3;   
    V3 = Uc(2,3) / Uc(1,3);
    Vnm1 = Uc(2,ni-1) / Uc(1,ni-1);
    Etnm1 = Uc(3,ni-1) / Uc(1,ni-1);
    Tnm1  = (Etnm1 - 0.5*Vnm1^2) / cv;

    %% INLET (subsonic) -----------------------------------------------
    % Fix stagnation rho & T; extrapolate velocity from interior.
    rho_in = rho0;
    V_in   = 2*V2 - V3;           % linear extrapolation of V
    T_in   = T0;
    Et_in  = cv*T_in + 0.5*V_in^2;

    Uc(1,1) = rho_in * A1;
    Uc(2,1) = rho_in * V_in * A1;
    Uc(3,1) = rho_in * Et_in * A1;

    %% EXIT (subsonic back-pressure) ----------------------------------
    % Specify static pressure = pb; copy V and T from interior (0th order).
    V_ex = Vnm1;                  % copy velocity
    T_ex = Tnm1;                  % copy temperature
    rho_ex = pb / (R * T_ex);     % static pressure = pb enforced
    Et_ex  = cv*T_ex + 0.5*V_ex^2;

    Uc(1,ni) = rho_ex * Ani;
    Uc(2,ni) = rho_ex * V_ex * Ani;
    Uc(3,ni) = rho_ex * Et_ex * Ani;
end
