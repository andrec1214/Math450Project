%% MATH 450 Final Project: NLS solver
% Solves the NLS equation in the moving frame (project PDF):
%
%   i A_X + (gamma1/cg^3) A_TT + (gamma2/cg) |A|^2 A = 0
%
% Method of lines: A_TT by central differences on a periodic T grid, then
% RK4 in X for  dA/dX = i*( p*A_TT + q*|A|^2*A ).
%
% Part 1: test case (Omega = 1 and 1.2 1/s).
% Part 2: experimental data. Run math450finalproject.m first.

clear; close all;

%% Physical parameters
g      = 9.81;
omega0 = 2*pi;
k0     = omega0^2 / g;       % omega0 = sqrt(g*k0)
cg     = omega0 / (2*k0);    % group velocity, ~0.781 m/s
gamma1 = -omega0 / (8*k0^2);
gamma2 = -omega0*k0^2 / 2;

p = gamma1 / cg^3;           % ~ -0.102
q = gamma2 / cg;             % ~ -65.2

fprintf('k0 = %.4f 1/m, cg = %.4f m/s, p = %.4f, q = %.4f\n', k0, cg, p, q);

%% =====================================================================
%  PART 1: TEST CASE
%  A(0,T) = a0*(1 + 0.1*cos(Omega*T)),  0 <= T < 4*pi/Omega,  0 <= X <= 20 m
%  =====================================================================
a0     = 0.03;
Omegas = [1, 1.2];
N      = 256;           % T grid points
Xpdf   = 20;            % range asked for in the PDF
Xend   = 100;           % run farther so the difference is easy to see
dXsave = 0.1;           % save the solution every 0.1 m

% Modulational instability: a small modulation grows only if Omega < Omega_c
Omega_c = sqrt(2*q*a0^2/p);
fprintf('Instability cutoff Omega_c = %.3f 1/s\n', Omega_c);

res = struct();
for m = 1:numel(Omegas)
    Omega  = Omegas(m);
    Tfinal = 4*pi/Omega;
    dT     = Tfinal / N;
    T      = (0:N-1)' * dT;         % periodic: T = Tfinal is the same point as T = 0
    A0     = a0 * (1 + 0.1*cos(Omega*T));

    % RK4 stability limit dX <= 2*sqrt(2)*dT^2/(4|p|); use half of it
    dXmax = 2*sqrt(2) * dT^2 / (4*abs(p));
    nPer  = ceil(dXsave / (0.5*dXmax));
    dX    = dXsave / nPer;
    nSave = round(Xend / dXsave);

    [Asave, E] = solveNLS(A0, dT, dX, nPer, nSave, p, q);
    Xsave = (0:nSave) * dXsave;
    Xall  = (0:nSave*nPer) * dX;

    fprintf('Omega = %.1f: dX = %.5f m, %d steps, max relative E change = %.2e\n', ...
            Omega, dX, nSave*nPer, max(abs(E - E(1))) / E(1));

    res(m).T = T;  res(m).Xsave = Xsave;  res(m).Xall = Xall;
    res(m).A = abs(Asave);  res(m).E = E;
end

%% Plot: test case
cols = [0.85 0.33 0.10; 0 0.45 0.74];          % Omega = 1 (orange), 1.2 (blue)
lbl  = @(m) sprintf('\\Omega = %.1f s^{-1}', Omegas(m));
figure('Name', 'Test case', 'Position', [100 100 1100 750]);

% (a) Peak amplitude vs X: grows for Omega = 1, oscillates for Omega = 1.2
subplot(2, 2, 1); hold on;
for m = 1:2
    plot(res(m).Xsave, max(res(m).A, [], 1), 'Color', cols(m,:), 'LineWidth', 1.8);
end
xline(Xpdf, 'k--', 'X = 20 m (PDF)', 'LabelVerticalAlignment', 'top', ...
      'LabelHorizontalAlignment', 'right', 'HandleVisibility', 'off');
hold off; grid on; box on;
xlabel('X (m)'); ylabel('max_T |A| (m)');
title(sprintf('Peak amplitude  (\\Omega_c = %.2f s^{-1})', Omega_c));
legend(lbl(1), lbl(2), 'Location', 'north');

% (b), (c) |A| vs T at a few distances
% X = 0 is black dashed and drawn last so it stays visible where curves overlap
Xshow  = [20 50 100 0];
Xcols  = [0.49 0.18 0.56; 0 0.62 0.45; 0.93 0.69 0.13; 0 0 0];  % purple, green, gold, black
Xstyle = {'-', '-', '-', '--'};
for m = 1:2
    subplot(2, 2, 1 + m); hold on;
    h = gobjects(1, numel(Xshow));
    for k = 1:numel(Xshow)
        [~, c] = min(abs(res(m).Xsave - Xshow(k)));
        h(k) = plot(res(m).T, res(m).A(:, c), Xstyle{k}, 'Color', Xcols(k,:), 'LineWidth', 2);
    end
    hold off; grid on; box on;
    xlim([0 res(m).T(end)]);
    xlabel('T (s)'); ylabel('|A| (m)');
    title(['|A| vs T,  ' lbl(m)]);
    order = [4 1 2 3];                 % legend in order X = 0, 20, 50, 100
    legend(h(order), arrayfun(@(x) sprintf('X = %d m', x), Xshow(order), 'UniformOutput', false), ...
           'Location', 'southoutside', 'Orientation', 'horizontal');
end

% (d) Conservation of E
subplot(2, 2, 4); hold on;
for m = 1:2
    plot(res(m).Xall, (res(m).E - res(m).E(1)) / res(m).E(1), 'Color', cols(m,:));
end
hold off; grid on; box on;
xlabel('X (m)'); ylabel('(E - E_0)/E_0');
title('Relative change in E');
legend(lbl(1), lbl(2), 'Location', 'best');

%% =====================================================================
%  PART 2: EXPERIMENTAL DATA
%  =====================================================================
envFile = 'envelopes_VA1_001.mat';  % or 'envelopes_G1.mat'
S = load(envFile);

tStart   = 50;      % start of the time window (s)
Twindow  = 100;     % approximate window length (s)
dsFactor = 5;       % every 5th sample: dT = 0.1 s
uniformSpacing = false;
% false: professor's spacing, probe 9 is 2.4 m past probe 11 (probe 10 missing)
% true : X = 0, 1.2, ..., 22.8. The data suggests this (the envelope takes the
%        same time from probe 11 to 9 as between any other neighbours).

if uniformSpacing
    Xprobe = (0:numel(S.probeNums)-1) * 1.2;
else
    Xprobe = S.X;
end

time  = S.time;
Ameas = S.A_hil;               % measured |A| at every probe
f     = Ameas(:, 1);           % initial condition: |A| at probe 21

% Choose the window end (within +-5 s) so f(T) nearly matches at both ends,
% since the solver assumes A is periodic in T
dT    = (time(2) - time(1)) * dsFactor;
tEnds = (tStart + Twindow - 5) : dT : (tStart + Twindow + 5);
[~, best] = min(abs(interp1(time, f, tEnds) - interp1(time, f, tStart)));
tEnd  = tEnds(best);

T  = (0 : dT : (tEnd - tStart - dT/2))';
A0 = interp1(time, f, tStart + T);
fprintf('Window: %.1f to %.1f s (%d points, dT = %.2f s)\n', tStart, tEnd, numel(T), dT);

if tEnd + max(Xprobe)/cg > time(end)
    error('Window ends too late: lower tStart or Twindow.');
end

% Half the RK4 limit, rounded so 1.2 m is a whole number of steps
dXmax = 2*sqrt(2) * dT^2 / (4*abs(p));
nPer  = ceil(1.2 / (0.5*dXmax));
dX    = 1.2 / nPer;
nSave = round(max(Xprobe) / 1.2);

[Asave, E] = solveNLS(A0, dT, dX, nPer, nSave, p, q);
Xsave = (0:nSave) * 1.2;
fprintf('Experiment: dX = %.4f m, %d steps, max relative E change = %.2e\n', ...
        dX, nSave*nPer, max(abs(E - E(1))) / E(1));

% NLS at each probe, and measured envelope in the moving frame
% (data at time t corresponds to T = t - tStart - X/cg)
nProbe = numel(Xprobe);
A_nls  = zeros(numel(T), nProbe);
A_dat  = zeros(numel(T), nProbe);
for j = 1:nProbe
    [~, col]   = min(abs(Xsave - Xprobe(j)));
    A_nls(:,j) = abs(Asave(:, col));
    A_dat(:,j) = interp1(time, Ameas(:,j), tStart + T + Xprobe(j)/cg);
end

%% Accuracy at each probe
%   relErr   : ||A_nls - A_dat|| / ||A_dat||
%   lag      : shift (s) that best lines up NLS with data (+ = NLS later)
%   relErrSh : relErr after removing that shift
%   corrSh   : shape correlation after removing the shift (1 = same)
%   peakRat  : NLS / measured pulse height (95th percentile of |A|)
%   EmeasRat : measured E at this probe / at probe 21 (NLS keeps it at 1)
relErr   = zeros(1, nProbe);  lag    = zeros(1, nProbe);
relErrSh = zeros(1, nProbe);  corrSh = zeros(1, nProbe);
peakRat  = zeros(1, nProbe);  EmeasRat = zeros(1, nProbe);
maxShift = round(5 / dT);
for j = 1:nProbe
    a = A_nls(:,j);  d = A_dat(:,j);
    relErr(j) = norm(a - d) / norm(d);

    best = -Inf;  bestS = 0;
    for s = -maxShift:maxShift
        aS = circshift(a, -s);
        c  = sum((aS - mean(aS)) .* (d - mean(d))) / ...
             sqrt(sum((aS - mean(aS)).^2) * sum((d - mean(d)).^2));
        if c > best
            best = c;  bestS = s;
        end
    end
    lag(j)      = bestS * dT;
    corrSh(j)   = best;
    relErrSh(j) = norm(circshift(a, -bestS) - d) / norm(d);

    as = sort(a);  ds = sort(d);  k95 = round(0.95 * numel(a));
    peakRat(j)  = as(k95) / ds(k95);
    EmeasRat(j) = sum(d.^2) / sum(A_dat(:,1).^2);
end

fprintf('\n probe    X(m)  relRMS  lag(s)  relRMS(shifted)  corr  peak ratio  meas E ratio\n');
for j = 1:nProbe
    fprintf(' %5d  %6.1f  %6.2f  %6.2f  %14.2f  %5.2f  %10.2f  %12.2f\n', ...
        S.probeNums(j), Xprobe(j), relErr(j), lag(j), relErrSh(j), ...
        corrSh(j), peakRat(j), EmeasRat(j));
end
fprintf(' Mean over probes 2-20: relRMS %.2f, |lag| %.2f s, shifted relRMS %.2f, corr %.2f, peak ratio %.2f\n', ...
    mean(relErr(2:end)), mean(abs(lag(2:end))), mean(relErrSh(2:end)), ...
    mean(corrSh(2:end)), mean(peakRat(2:end)));

%% Plot: measured vs NLS |A| at a few probes
showProbes = [21 16 11 5 1];
figure('Name', 'NLS vs experiment');
for k = 1:numel(showProbes)
    j = find(S.probeNums == showProbes(k));
    subplot(numel(showProbes), 1, k);
    plot(T, A_dat(:,j), 'k-', 'LineWidth', 1.2); hold on;
    plot(T, A_nls(:,j), 'r--', 'LineWidth', 1.2); hold off; grid on;
    ylabel('|A| (m)');
    title(sprintf('Probe %d  (X = %.1f m)', S.probeNums(j), Xprobe(j)));
    if k == 1, legend('Measured', 'NLS', 'Location', 'northeast'); end
end
xlabel('T (s)');

%% Plot: conservation of E (experiment)
figure('Name', 'Conservation of E');
plot((0:nSave*nPer)*dX, (E - E(1))/E(1), 'LineWidth', 1.2); grid on;
xlabel('X (m)'); ylabel('(E - E_0)/E_0'); title('Conservation of E (experiment)');

%% =====================================================================
%  LOCAL FUNCTIONS
%  =====================================================================

function [Asave, E] = solveNLS(A0, dT, dX, nPer, nSave, p, q)
% RK4 in X for dA/dX = i*(p*A_TT + q*|A|^2*A).
% Asave: A every nPer steps (one column each). E: sum(|A|^2)*dT after every step.
    A = complex(A0(:));
    Asave = zeros(numel(A), nSave + 1);
    Asave(:, 1) = A;
    E = zeros(1, nSave*nPer + 1);
    E(1) = sum(abs(A).^2) * dT;
    step = 1;
    for s = 1:nSave
        for r = 1:nPer
            k1 = nlsRHS(A,           dT, p, q);
            k2 = nlsRHS(A + dX/2*k1, dT, p, q);
            k3 = nlsRHS(A + dX/2*k2, dT, p, q);
            k4 = nlsRHS(A + dX*k3,   dT, p, q);
            A  = A + dX/6 * (k1 + 2*k2 + 2*k3 + k4);
            step = step + 1;
            E(step) = sum(abs(A).^2) * dT;
        end
        Asave(:, s + 1) = A;
    end
end

function dAdX = nlsRHS(A, dT, p, q)
% Periodic central difference for A_TT (circshift wraps the ends around)
    A_TT = (circshift(A, -1) - 2*A + circshift(A, 1)) / dT^2;
    dAdX = 1i * (p*A_TT + q*abs(A).^2 .* A);
end
