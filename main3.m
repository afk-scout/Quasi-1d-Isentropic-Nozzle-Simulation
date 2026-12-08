%% Quasi-1D isentropic nozzle simulation with Air
% U stores the CONSERVATIVE vector at every node:
%   U(1,i) = rho*A
%   U(2,i) = rho*A*V
%   U(3,i) = rho*A*(cv*T + V^2/2)
% Primitives (rho, V, T, p) are only ever recovered via decodePrimitives().

clear all;
close all;
clc;

%% FLOW PARAMETERS %% -----------------------------------------------------
T0 = 500;               % stagnation temperature - K
p0 = 120000;            % stagnation pressure - Pa
pb_ratio = 0.8;        % ratio of back pressure to p0
R = 287.05;             % gas constant - J/(kg*K)
rho0 = p0 / (R * T0);   % stagnation density - kg/m^3
cv = 718.0;             % specific heat - J/(kg*K)
gamma = 1.4;            % specific heat ratio - dimensionless
a0 = sqrt(gamma*R*T0);  % stagnation speed of sound - m/s
epsilon = 0.15;         % artificial diffusion coefficient

%% CELLS %% ---------------------------------------------------------------
ni = 500;              % # of nodes
L = 1;                  % Length of nozzle - m
dx = L / (ni - 1);      % distance between nodes - m

COURANT = 0.2;          % Courant number
steps_total = 1500000;   % # of time steps
RES_TOL = 1e-9;         % acceptable residual to end simulation
dt_max = 0.001;         % MAX time step - seconds
x = linspace(0, L, ni); 

nodeArea = zeros(1, ni);
for i = 1:ni
    nodeArea(i) = nozzleArea(dx,i,L);
end

U = zeros(3,ni);

%% INITIALIZE FLOW (conservative variables) %% ----------------------------
% Three-zone seed so the solver relaxes onto the "supersonic in the
% diverging section, then a normal shock, then subsonic recovery to the
% back pressure" branch. Discontinuity sits at x_shock.

x_shock = 0.85;   % fraction of L where the seed shock sits (>0.5 = diverging)

for i = 1:ni
    x_norm = (i-1)*dx / L;
    A = nodeArea(i);

    if (x_norm < 0.5)
        % Converging, subsonic
        rho_local = rho0 * (1 - 0.30 * x_norm);
        V_local   = 0.3 * a0 * (1 + x_norm);
        T_local   = T0 * (1 - 0.15 * x_norm);

    elseif (x_norm < x_shock)
        % Diverging, supersonic (throat -> just before shock)
        f = (x_norm - 0.5) / (x_shock - 0.5);
        rho_local = rho0 * (0.60 - 0.35 * f);
        V_local   = a0 * (1.0 + 1.0 * f);
        T_local   = T0 * (0.85 - 0.35 * f);

    else
        % Post-shock subsonic recovery toward the back pressure
        g = (x_norm - x_shock) / (1 - x_shock);
        rho_local = rho0 * (0.85 + 0.05 * g);
        V_local   = 0.35 * a0 * (1 - 0.3 * g);
        T_local   = T0 * (0.90 + 0.05 * g);
    end

    U(1,i) = rho_local * A;
    U(2,i) = rho_local * A * V_local;
    U(3,i) = rho_local * A * (cv*T_local + V_local^2/2);
end

% ---- Inlet BC: fixed stagnation conditions with small inlet Mach ----
M_in = 0.1;
T_static   = T0 / (1 + (gamma-1)/2 * M_in^2);
rho_static = rho0 * (T_static/T0)^(1/(gamma-1));   % isentropic from stagnation
V_static   = M_in * sqrt(gamma * R * T_static);

A1 = nodeArea(1);
U(1,1) = rho_static * A1;
U(2,1) = rho_static * A1 * V_static;
U(3,1) = rho_static * A1 * (cv*T_static + V_static^2/2);

% ---- Exit BC: extrapolate primitives, impose back pressure, re-encode ----
pb_init = 0.72 * p0;
[rho_int, V_int, T_int, ~] = decodePrimitives(U(:,ni-3:ni-1), nodeArea(ni-3:ni-1), R, cv);

T_ext   = (5/2)*T_int(end) - 2*T_int(end-1) + (1/2)*T_int(end-2);
V_ext   = (5/2)*V_int(end) - 2*V_int(end-1) + (1/2)*V_int(end-2);
rho_ext = pb_init / (R * T_ext);

An = nodeArea(ni);
U(1,ni) = rho_ext * An;
U(2,ni) = rho_ext * An * V_ext;
U(3,ni) = rho_ext * An * (cv*T_ext + V_ext^2/2);

n = 0;

%% INITIALIZE LIVE PLOTTING %% --------------------------------------------

live_fig = figure(1);
live_fig.Name = 'LIVE PLOTTING';
set(live_fig, 'WindowStyle', 'normal');
set(live_fig, 'HandleVisibility', 'on');
set(live_fig, 'MenuBar', 'none', 'ToolBar', 'none');

ax1 = subplot(2,1,1);
title('Node Values at Current Iteration');
grid on;
xlabel('CELL');
rho_line = animatedline(ax1, 'Color', 'r', 'LineWidth', 1.5);
V_line   = animatedline(ax1, 'Color', 'b', 'LineWidth', 1.5);
T_line   = animatedline(ax1, 'Color', 'g', 'LineWidth', 1.5);
legend(ax1, [rho_line, V_line, T_line], {'\rho/\rho_0', 'V/a_0', 'T/T_0'});

ax2 = subplot(2,1,2);
title('Residuals');
grid on;
set(ax2, 'YScale', 'log');
xlabel('Iteration');
ylabel('Residual (RMS)');
res1_hist = animatedline(ax2,'Color', 'g','LineWidth',1.5);
res2_hist = animatedline(ax2,'Color', 'r','LineWidth',1.5);
res3_hist = animatedline(ax2,'Color', 'b','LineWidth',1.5);
res_hist  = animatedline(ax2,'Color', 'y','LineWidth',1.5);
legend(ax2, [res1_hist, res2_hist, res3_hist, res_hist], {'\rho', 'V', 'T','Total'});

%% TIME STEPPING %% -------------------------------------------------------
for k = 0:1:steps_total

    n = n + 1;
    stamp1 = milliseconds(timeofday(datetime('now')));

    U_old = U;

    %% CFL CONDITION (decode primitives first — U rows are NOT T, V directly)
    [~, V_all, T_all, ~] = decodePrimitives(U, nodeArea, R, cv);
    a_max = max(sqrt(gamma * R * T_all));
    V_max = max(V_all);
    dt = min(COURANT * dx / (a_max + V_max), dt_max);

    U_pred = U;

    %% Predictor Step %% --------------------------------------------------
    dUcdt_pred = compute_fluxes(U,ni,dx,L,cv,R);
    S_pred = artificialDissipation(epsilon, U, ni, dx, L, cv, R);

    for i = 2:ni-1
        U_pred(1,i) = U(1,i) + dUcdt_pred(1,i) * dt + S_pred(1,i);
        U_pred(2,i) = U(2,i) + dUcdt_pred(2,i) * dt + S_pred(2,i);
        U_pred(3,i) = U(3,i) + dUcdt_pred(3,i) * dt + S_pred(3,i);
    end

    %% Corrector Step %% --------------------------------------------------
    dUcdt_corr = compute_fluxes(U_pred,ni,dx,L,cv,R);
    S_corr = artificialDissipation(epsilon, U_pred, ni, dx, L, cv, R);

    for i = 2:ni-1
        U(1,i) = U(1,i) + (dUcdt_pred(1,i) + dUcdt_corr(1,i)) * 0.5 * dt + S_corr(1,i);
        U(2,i) = U(2,i) + (dUcdt_pred(2,i) + dUcdt_corr(2,i)) * 0.5 * dt + S_corr(2,i);
        U(3,i) = U(3,i) + (dUcdt_pred(3,i) + dUcdt_corr(3,i)) * 0.5 * dt + S_corr(3,i);
    end

    %% RE-ENFORCE BOUNDARY CONDITIONS %% ----------------------------------
    U = applyBC(U, rho0, T0, ni, dx, L, cv, pb_ratio);
    % Floor on decoded rho/T (not raw conservative rows) then re-encode,
    % so we never silently clamp momentum/energy into an inconsistent state.
    [rho_chk, V_chk, T_chk, ~] = decodePrimitives(U, nodeArea, R, cv);
    rho_chk = max(rho_chk, 1e-6);
    T_chk   = max(T_chk, 1e-6);
    U(1,:) = rho_chk .* nodeArea;
    U(2,:) = rho_chk .* nodeArea .* V_chk;
    U(3,:) = rho_chk .* nodeArea .* (cv.*T_chk + V_chk.^2/2);

    %% TIME STEP REPORTING %% ---------------------------------------------
    stamp2 = milliseconds(timeofday(datetime('now')));

    if (mod(n,1000) == 0)
        disp("Time Step: " + n + " / " + steps_total +  " -------- time to complete: " + string(stamp2-stamp1));
        disp("dt = " + dt);
    end

    %% RESIDUALS %% ---------------------------------------------------------
    res_rho = sqrt(sum((U(1,:) - U_old(1,:)).^2) / ni);
    res_V   = sqrt(sum((U(2,:) - U_old(2,:)).^2) / ni);
    res_T   = sqrt(sum((U(3,:) - U_old(3,:)).^2) / ni);
    res = sqrt(sum(sum((U - U_old).^2)) / numel(U));

    %% LIVE PLOTTING (decode before plotting) %% ---------------------------
    if mod(n,10) == 0
        [rho_plot, V_plot, T_plot, ~] = decodePrimitives(U, nodeArea, R, cv);
        
        clearpoints(rho_line);
        clearpoints(V_line);
        clearpoints(T_line);
        addpoints(rho_line, 1:ni, rho_plot / rho0);
        addpoints(V_line,   1:ni, V_plot / a0);
        addpoints(T_line,   1:ni, T_plot / T0);

        addpoints(res1_hist, n, res_rho);
        addpoints(res2_hist, n, res_V);
        addpoints(res3_hist, n, res_T);
        addpoints(res_hist, n, res);

        drawnow limitrate;
    end

    if res < RES_TOL
        break;
    end

end

drawnow;

%% POST PROCESSING %% ------------------------------------------------------
[rho_final, V_final, T_final, p_final] = decodePrimitives(U, nodeArea, R, cv);

Mach_final = V_final ./ sqrt(gamma .* R .* T_final);


POST = figure(2);
POST.Name = 'POST';
yyaxis right;
fill([x / L, fliplr(x / L)], [nodeArea, zeros(1,ni)], [0.8 0.8 0.8], 'FaceAlpha', 0.3, 'EdgeColor', 'none');
hold on;

yyaxis left;
grid on;
plot(x / L, rho_final/rho0, 'r', 'LineWidth', 1.5);
plot(x / L, Mach_final, 'y', 'LineWidth', 1.5);
plot(x / L, V_final/a0,   'b', 'LineWidth', 1.5);
plot(x / L, T_final/T0,   'g', 'LineWidth', 1.5);

legend('\rho/\rho_0','Mach #', 'V/a_0', 'T/T_0', 'Location', 'best');
xlabel('x / L ');
hold on;

finalVelocity    = V_final;
finalMach = Mach_final;
finalTemperature = T_final;
finalDensity     = rho_final;
finalPressure    = p_final;



primitivesTable = table(finalVelocity', finalMach', finalTemperature', finalDensity', finalPressure', ...
    'VariableNames', {'Velocity', 'Mach', 'Temp', 'Density', 'Pressure'});

writetable(primitivesTable, 'OUTPUT.csv');

%% LOCAL FUNCTIONS %% -------------------------------------------------------

function [rho, V, T, p] = decodePrimitives(U, A, R, cv)
% Recovers primitive variables from the conservative vector U.
%   U(1,:) = rho*A
%   U(2,:) = rho*A*V
%   U(3,:) = rho*A*(cv*T + V^2/2)
    rho = U(1,:) ./ A;
    V   = U(2,:) ./ U(1,:);
    et  = U(3,:) ./ U(1,:);          % = cv*T + V^2/2
    T   = (et - V.^2 ./ 2) ./ cv;
    p   = rho .* R .* T;
end