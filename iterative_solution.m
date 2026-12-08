function [shock_results] = iterative_solution(M_inlet, P_inlet, T_inlet, P_back, A_throat, A_inlet, A_exit)
    % FIND_SHOCK_LOCATION Determines shock location and properties in quasi-1D nozzle
    %
    % INPUT VALIDATION
    gamma = 1.4;

    % Calculate stagnation conditions
    T0 = T_inlet * (1 + (gamma-1)/2 * M_inlet^2);
    P0 = P_inlet * (1 + (gamma-1)/2 * M_inlet^2)^(gamma/(gamma-1));

    % Check if shock is physically possible
    P_crit_ratio = (2/(gamma+1))^(gamma/(gamma-1));

    if P_back/P0 < P_crit_ratio
        warning('Back pressure too low (%.4f < %.4f). No shock formation possible.', ...
                P_back/P0, P_crit_ratio);
        shock_results = [];
        return;
    end

    % ===== STEP 1: Verify area ratios are valid =====
    A_ratio_inlet = A_inlet / A_throat;
    A_ratio_exit = A_exit / A_throat;

    if A_ratio_inlet < 1.0
        error('Inlet area must be >= throat area. Check your geometry.');
    end

    fprintf('Searching for shock location...\n');
    fprintf('  P₀ = %.2f Pa, P_back = %.2f Pa, ratio = %.4f\n', P0, P_back, P_back/P0);

    % ===== STEP 2: Find shock location iteratively =====
    % Search between throat and inlet
    A_min = A_throat * 1.001;
    A_max = A_inlet * 0.999;

    % Test objective function at boundaries
    try
        f_min = compute_exit_pressure(A_min, A_inlet, A_exit, A_throat, P0, gamma) - P_back;
        f_max = compute_exit_pressure(A_max, A_inlet, A_exit, A_throat, P0, gamma) - P_back;

        fprintf('  Objective at A_min (%.6f m²): %.2f Pa\n', A_min, f_min);
        fprintf('  Objective at A_max (%.6f m²): %.2f Pa\n', A_max, f_max);

        % Check if signs bracket a zero
        if f_min * f_max > 0
            warning('Objective function does not bracket zero. Shock may not exist in this range.');
            fprintf('  Try adjusting back pressure.\n');
            shock_results = [];
            return;
        end

        % Solve for shock location
        A_shock = fzero(@(A_s) compute_exit_pressure(A_s, A_inlet, A_exit, A_throat, P0, gamma) - P_back, ...
                        [A_min, A_max], optimset('TolX', 1e-8, 'MaxIter', 1000, 'Display', 'iter'));

    catch ME
        fprintf('Error')
        shock_results = [];
        return;
    end

    fprintf('✓ Shock location found at A = %.6f m² (A/A* = %.4f)\n', A_shock, A_shock/A_throat);

    % ===== STEP 3: Calculate shock properties =====
    A_ratio_shock = A_shock / A_throat;

    % Mach upstream of shock (supersonic)
    try
        M_upstream = fzero(@(M) isentropic_area_ratio(M, gamma) - A_ratio_shock, ...
                           [1.01, 10], optimset('TolX', 1e-10, 'Display', 'off'));
    catch
        fprintf('Error finding upstream Mach. A_ratio = %.4f may be invalid.\n', A_ratio_shock);
        shock_results = [];
        return;
    end

    % Pressure and temperature upstream of shock
    P_upstream = P0 / (1 + (gamma-1)/2 * M_upstream^2)^(gamma/(gamma-1));
    T_upstream = T0 / (1 + (gamma-1)/2 * M_upstream^2);

    % Normal shock relations
    M_downstream = sqrt(((gamma-1)*M_upstream^2 + 2) / (2*gamma*M_upstream^2 - (gamma-1)));
    pressure_ratio = (2*gamma*M_upstream^2 - (gamma-1)) / (gamma+1);
    P_downstream = P_upstream * pressure_ratio;

    % Temperature downstream (from shock relations)
    T_downstream = T_upstream * (2 + (gamma-1)*M_upstream^2) / ((gamma+1)*M_upstream^2) * ...
                   (1 + (gamma-1)/2 * M_downstream^2);

    % Stagnation pressure after shock (entropy rise)
    P0_upstream = P0;
    P0_downstream = P_downstream * (1 + (gamma-1)/2 * M_downstream^2)^(gamma/(gamma-1));

    % ===== STEP 4: Calculate exit properties =====
    A_ratio_exit = A_exit / A_throat;

    % Mach at exit (subsonic after shock)
    try
        M_exit = fzero(@(M) isentropic_area_ratio(M, gamma) - A_ratio_exit, ...
                       [0.01, 0.999], optimset('TolX', 1e-10, 'Display', 'off'));
    catch
        % If exit is at throat area, M_exit could be sonic
        if A_ratio_exit < 1.05
            M_exit = 1.0;
        else
            fprintf('Warning: Could not find exit Mach\n');
            M_exit = NaN;
        end
    end

    % Exit pressure and temperature
    exit_pressure = P0_downstream / (1 + (gamma-1)/2 * M_exit^2)^(gamma/(gamma-1));
    exit_temp = T0 / (1 + (gamma-1)/2 * M_exit^2);

    % ===== STEP 5: Verification =====
    % Check that exit pressure matches back pressure
    pressure_error = abs(exit_pressure - P_back) / P_back * 100;
    fprintf('Exit pressure: %.2f Pa (target: %.2f Pa, error: %.3f%%)\n', exit_pressure, P_back, pressure_error);

    if pressure_error > 0.1
        warning('Exit pressure does not match back pressure (error > 0.1%%)');
    end

    % ===== STEP 6: Package results =====
    shock_results.x_shock = A_ratio_shock;
    shock_results.A_shock = A_shock;
    shock_results.M_upstream = M_upstream;
    shock_results.M_downstream = M_downstream;
    shock_results.P_upstream = P_upstream;
    shock_results.P_downstream = P_downstream;
    shock_results.T_upstream = T_upstream;
    shock_results.T_downstream = T_downstream;
    shock_results.P0_upstream = P0_upstream;
    shock_results.P0_downstream = P0_downstream;
    shock_results.T0 = T0;
    shock_results.exit_mach = M_exit;
    shock_results.exit_pressure = exit_pressure;
    shock_results.exit_temp = exit_temp;
    shock_results.pressure_ratio = pressure_ratio;

end

% ===== HELPER FUNCTIONS =====
function ratio = isentropic_area_ratio(M, gamma)
    % A/A* as function of Mach
    if M <= 0 || M > 20
        ratio = inf;
        return;
    end
    ratio = (1/M) * ((2/(gamma+1)) * (1 + (gamma-1)/2*M^2))^((gamma+1)/(2*(gamma-1)));
end

function P_exit = compute_exit_pressure(A_shock, A_exit, A_throat, P0, gamma)
    % Given a shock location A_shock, compute resulting exit pressure

    A_ratio_shock = A_shock / A_throat;

    if A_ratio_shock < 1.0 || A_ratio_shock > 100
        P_exit = NaN;
        return;
    end

    try
        % Mach upstream of shock (supersonic)
        M1 = fzero(@(M) isentropic_area_ratio(M, gamma) - A_ratio_shock, ...
                   [1.01, 10], optimset('TolX', 1e-10, 'Display', 'off'));

        % Pressure upstream
        P1 = P0 / (1 + (gamma-1)/2 * M1^2)^(gamma/(gamma-1));

        % Normal shock downstream
        M2 = sqrt(((gamma-1)*M1^2 + 2) / (2*gamma*M1^2 - (gamma-1)));
        P2 = P1 * (2*gamma*M1^2 - (gamma-1)) / (gamma+1);

        % Stagnation pressure after shock
        P0_after = P2 * (1 + (gamma-1)/2 * M2^2)^(gamma/(gamma-1));

        % Exit Mach
        A_ratio_exit = A_exit / A_throat;
        M_exit = fzero(@(M) isentropic_area_ratio(M, gamma) - A_ratio_exit, ...
                       [0.01, 0.999], optimset('TolX', 1e-10, 'Display', 'off'));

        % Exit pressure
        P_exit = P0_after / (1 + (gamma-1)/2 * M_exit^2)^(gamma/(gamma-1));

    catch
        P_exit = NaN;
    end
end