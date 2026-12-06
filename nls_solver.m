%% MATH 450 Final Project: NLS solver
% Moving-frame NLS from the project PDF:
%   i A_X + p A_TT + q |A|^2 A = 0,   p = gamma1/cg^3,  q = gamma2/cg
% A_TT: central difference on a periodic T grid.
% X:    RK4 on the resulting system  dA/dX = i*(p*A_TT + q*|A|^2*A).
%
% Part 1: test case from the PDF.
% Part 2: experimental data (run math450finalproject.m first, same dataset).

clear; close all;

dataset = 'VA1_001';                % or 'G1'

%% Coefficients
g      = 9.81;
omega0 = 2*pi;
k0     = omega0^2 / g;
cg     = omega0 / (2*k0);
gamma1 = -omega0 / (8*k0^2);
gamma2 = -omega0*k0^2 / 2;
p = gamma1 / cg^3;
q = gamma2 / cg;

%% ===================== PART 1: TEST CASE ==============================
% A(0,T) = a0*(1 + 0.1*cos(Omega*T)),  0 <= T < 4*pi/Omega
% Benjamin-Feir (modulational) instability: Omega = 1 is below the cutoff
% Omega_c (unstable, the modulation grows), Omega = 1.2 is above it (stable).
% PDF asks for 0 <= X <= 20 m; run to 100 m so the difference is clear.
a0     = 0.03;
Omegas = [1, 1.2];
Xend   = 100;
Omega_c = sqrt(2*q*a0^2/p);         % modulation grows only if Omega < Omega_c
fprintf('Benjamin-Feir instability cutoff Omega_c = %.3f 1/s\n', Omega_c);

for m = 1:2
    N  = 256;
    dT = (4*pi/Omegas(m)) / N;
    T  = (0:N-1)' * dT;             % periodic: T = Tfinal is the same as T = 0
    A0 = a0 * (1 + 0.1*cos(Omegas(m)*T));
    [Asave, E, Xsave, Xall] = solveNLS(A0, dT, Xend, 0.1, p, q);
    tc(m) = struct('T', T, 'A', abs(Asave), 'E', E, 'Xsave', Xsave, 'Xall', Xall);
    peak = max(abs(Asave), [], 1);  % largest |A| at each saved X
    [pmax, imax] = max(peak);
    fprintf(['Omega = %.1f: peak |A| = %.4f m at X = 0, %.4f m at X = 20, ' ...
             '%.4f m at X = 100 (max %.4f m at X = %.1f m); ' ...
             'max relative change in E = %.1e\n'], Omegas(m), peak(1), ...
            peak(round(20/0.1) + 1), peak(end), pmax, Xsave(imax), max(abs(E - E(1))) / E(1));
end

% Plots: Benjamin-Feir instability, Omega = 1 (unstable) vs 1.2 (stable)
cols  = [0.85 0.33 0.10; 0 0.45 0.74];
lbl   = @(m) sprintf('\\Omega = %.1f s^{-1}', Omegas(m));
Xshow = [0 20 50 100];
Xcols = [0 0 0; 0.49 0.18 0.56; 0 0.62 0.45; 0.93 0.69 0.13];

% Figure 1: peak amplitude and relative change in E vs X
figure('Name', 'Test case: peak amplitude and E', 'Position', [100 100 1100 420]);

subplot(1,2,1); hold on;
for m = 1:2
    plot(tc(m).Xsave, max(tc(m).A, [], 1), 'Color', cols(m,:), 'LineWidth', 1.8);
end
xline(20, 'k--', 'X = 20 m (PDF)', 'HandleVisibility', 'off');
hold off; grid on; box on;
xlabel('X (m)'); ylabel('max_T |A| (m)');
title(sprintf('Peak amplitude  (\\Omega_c = %.2f s^{-1})', Omega_c));
legend(lbl(1), lbl(2), 'Location', 'north');

subplot(1,2,2); hold on;
for m = 1:2
    plot(tc(m).Xall, (tc(m).E - tc(m).E(1)) / tc(m).E(1), 'Color', cols(m,:));
end
hold off; grid on; box on;
xlabel('X (m)'); ylabel('(E - E_0)/E_0'); title('Relative change in E');
legend(lbl(1), lbl(2), 'Location', 'best');

% Figure 2: |A| vs T at a few distances
figure('Name', 'Test case: |A| vs T', 'Position', [100 100 1100 450]);
for m = 1:2
    subplot(1,2,m); hold on;
    for k = numel(Xshow):-1:1       % X = 0 drawn last (dashed, on top)
        [~, c] = min(abs(tc(m).Xsave - Xshow(k)));
        style = '-'; if Xshow(k) == 0, style = '--'; end
        h(k) = plot(tc(m).T, tc(m).A(:,c), style, 'Color', Xcols(k,:), 'LineWidth', 2);
    end
    hold off; grid on; box on; xlim([0 tc(m).T(end)]);
    xlabel('T (s)'); ylabel('|A| (m)'); title(['|A| vs T,  ' lbl(m)]);
    legend(h, arrayfun(@(x) sprintf('X = %d m', x), Xshow, 'UniformOutput', false), ...
           'Location', 'southoutside', 'Orientation', 'horizontal');
end

%% ===================== PART 2: EXPERIMENTAL DATA ======================
envFile = ['envelopes_' dataset '.mat'];   % made by math450finalproject.m
if ~isfile(envFile)
    error('%s not found: run math450finalproject.m with fileName = ''%s.DAT'' first.', ...
          envFile, dataset);
end
S  = load(envFile);                 % time, X, probeNums, A_hil, A_avg
Am = S.A_hil;                       % measured |A| at every probe (Hilbert envelope)
name = strtok(dataset, '_');        % 'VA1' or 'G1', for titles

% Initial condition: envelope at probe 21 over a ~100 s window, dT = 0.1 s.
% The window end is chosen so f(T) nearly matches at both ends (periodic T).
tStart = 50;  dT = 0.1;
f      = Am(:,1);
tEnds  = tStart + 100 + (-5:dT:5);
[~, b] = min(abs(interp1(S.time, f, tEnds) - interp1(S.time, f, tStart)));
T      = (0 : dT : tEnds(b) - tStart - dT/2)';
A0     = interp1(S.time, f, tStart + T);

% Solve out to the last probe, saving at every 1.2 m (one probe spacing)
[Asave, E, Xsave, Xall] = solveNLS(A0, dT, max(S.X), 1.2, p, q);
fprintf('%s: window %.1f-%.1f s, max relative change in E = %.1e\n', ...
        name, tStart, tEnds(b), max(abs(E - E(1))) / E(1));

% Compare with the measured envelope at each probe. In the moving frame,
% the probe at distance X sees time T at t = tStart + T + X/cg.
nP = numel(S.X);
A_nls = zeros(numel(T), nP);  A_dat = A_nls;
for j = 1:nP
    A_nls(:,j) = abs(Asave(:, round(S.X(j)/1.2) + 1));
    A_dat(:,j) = interp1(S.time, Am(:,j), tStart + T + S.X(j)/cg);
end

% Plot: measured vs NLS at a few probes
show = [21 16 11 5 1];
figure('Name', [name ': NLS vs measured'], 'Position', [100 100 900 800]);
for k = 1:numel(show)
    j = find(S.probeNums == show(k));
    subplot(numel(show), 1, k);
    plot(T, A_dat(:,j), 'k-', T, A_nls(:,j), 'r--', 'LineWidth', 1.2); grid on;
    ylabel('|A| (m)');
    title(sprintf('%s: Probe %d  (X = %.1f m)', name, show(k), S.X(j)));
    if k == 1, legend('Measured', 'NLS', 'Location', 'northeast'); end
end
xlabel('T (s)');

% Plot: conservation of E
figure('Name', [name ': conservation of E']);
plot(Xall, (E - E(1)) / E(1), 'LineWidth', 1.2); grid on;
xlabel('X (m)'); ylabel('(E - E_0)/E_0'); title([name ': Relative change in E']);

%% ===================== FUNCTIONS ======================================
function [Asave, E, Xsave, Xall] = solveNLS(A0, dT, Xend, dXsave, p, q)
% RK4 in X. The step dX is half the RK4 stability limit 2*sqrt(2)*dT^2/(4|p|),
% rounded so that every dXsave is a whole number of steps.
    nPer  = ceil(dXsave / (0.5 * 2*sqrt(2)*dT^2/(4*abs(p))));
    dX    = dXsave / nPer;
    nSave = round(Xend / dXsave);
    A = complex(A0(:));
    Asave = zeros(numel(A), nSave+1);  Asave(:,1) = A;
    E = zeros(1, nSave*nPer + 1);      E(1) = sum(abs(A).^2) * dT;
    for s = 1:nSave
        for r = 1:nPer
            k1 = rhs(A,           dT, p, q);
            k2 = rhs(A + dX/2*k1, dT, p, q);
            k3 = rhs(A + dX/2*k2, dT, p, q);
            k4 = rhs(A + dX*k3,   dT, p, q);
            A  = A + dX/6 * (k1 + 2*k2 + 2*k3 + k4);
            E((s-1)*nPer + r + 1) = sum(abs(A).^2) * dT;
        end
        Asave(:, s+1) = A;
    end
    Xsave = (0:nSave) * dXsave;
    Xall  = (0:nSave*nPer) * dX;
end

function dAdX = rhs(A, dT, p, q)
% dA/dX = i*(p*A_TT + q*|A|^2*A), A_TT by periodic central difference
    A_TT = (circshift(A, -1) - 2*A + circshift(A, 1)) / dT^2;
    dAdX = 1i * (p*A_TT + q*abs(A).^2 .* A);
end
