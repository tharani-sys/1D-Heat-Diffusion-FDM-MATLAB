% =========================================================
%  1D Heat Diffusion Solver — Finite Difference Method
%  Solves: dT/dt = alpha * d2T/dx2
%  Explicit (FTCS) scheme with stability check
% =========================================================

clear; clc; close all;

%% ── 1. PARAMETERS ──────────────────────────────────────
L     = 1.0;      % Rod length (meters)
alpha = 8e-7;     % values of materials (m²/s)
T_hot = 100;      % Left boundary temperature (°C)
T_cold = 0;       % Right boundary temperature (°C)
T_init = 20;      % Initial temperature of rod (°C)
t_end  = 500;     % Simulation end time (seconds)

%% ── 2. GRID GENERATION ──────────────────────────────────
nx  = 50;                      % Number of spatial points
dx  = L / (nx - 1);            % Grid spacing
x   = linspace(0, L, nx);      % x-axis vector

%% ── 3. STABILITY CHECK (VERY IMPORTANT!) ────────────────
% Explicit FDM is stable ONLY when: r = alpha*dt/dx² <= 0.5
% If r > 0.5 → solution EXPLODES (goes to ±Inf)
r_max = 0.4;                   % Keep below 0.5 for safety margin
dt    = r_max * dx^2 / alpha;  % Compute safe time step
r     = alpha * dt / dx^2;     % Actual r value

fprintf('=== Stability Check ===\n');
fprintf('  dx = %.4f m\n', dx);
fprintf('  dt = %.4f s\n', dt);
fprintf('  r  = %.4f  (must be ≤ 0.5)\n', r);
if r <= 0.5
    fprintf('  STATUS: STABLE ✓\n\n');
else
    error('UNSTABLE! Reduce dt or increase dx.');
end

nt = round(t_end / dt);        % Number of time steps

%% ── 4. INITIAL & BOUNDARY CONDITIONS ────────────────────
T = ones(1, nx) * T_init;      % Uniform initial temperature
T(1)  = T_hot;                 % Left BC: fixed hot end
T(end) = T_cold;               % Right BC: fixed cold end

%% ── 5. TIME INTEGRATION — Explicit FTCS ─────────────────
% Discretized equation:
%   T(i,n+1) = T(i,n) + r*(T(i+1,n) - 2*T(i,n) + T(i-1,n))
%
% This is the "Forward-Time Central-Space" (FTCS) scheme

figure('Name','1D Heat Diffusion','Color','white','Position',[100 100 900 500]);
plot_every = max(1, floor(nt / 100)); % Plot ~100 frames

cmap = parula(100);             % Color map for time progression
colormap(parula);
cb = colorbar;
ylabel(cb, 'Time (s)');
clim([0 t_end]);
hold on;

T_new = T;                      % Pre-allocate

for n = 1:nt
    t_now = n * dt;
    
    % ── Core FDM update (vectorised, interior points only) ──
    T_new(2:end-1) = T(2:end-1) ...
        + r * (T(3:end) - 2*T(2:end-1) + T(1:end-2));
    
    % ── Enforce boundary conditions every step ──
    T_new(1)   = T_hot;
    T_new(end) = T_cold;
    
    T = T_new;  % Advance time
    
    % ── Plotting ────────────────────────────────────────────
    if mod(n, plot_every) == 0
        color_idx = max(1, min(100, round(t_now/t_end * 100)));
        plot(x, T, 'Color', cmap(color_idx,:), 'LineWidth', 1.2);
        drawnow;
    end
end

%% ── 6. FINAL PLOT FORMATTING ─────────────────────────────
xlabel('Position along rod (m)', 'FontSize', 12);
ylabel('Temperature (°C)',       'FontSize', 12);
title('1D Heat Diffusion — Temperature vs Position over Time', ...
      'FontSize', 14, 'FontWeight', 'bold');
grid on;
xlim([0 L]);
ylim([T_cold-5, T_hot+5]);

% Add start and end lines for clarity
plot(x, ones(1,nx)*T_init, 'k--', 'LineWidth', 1.5, 'DisplayName', 't=0 (initial)');
plot(x, T,                 'r-',  'LineWidth', 2.5, 'DisplayName', sprintf('t=%.0fs (final)', t_end));
legend('show', 'Location', 'northeast', 'FontSize', 10);

fprintf('Done! Simulated %.0f seconds in %d steps.\n', t_end, nt);