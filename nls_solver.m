%% MATH 450 Final Project: NLS solver
% Moving-frame NLS from the project PDF:
%   i A_X + p A_TT + q |A|^2 A = 0,   p = gamma1/cg^3,  q = gamma2/cg
% A_TT: central difference on a periodic T grid.
% X:    RK4 on the resulting system  dA/dX = i*(p*A_TT + q*|A|^2*A).
%
% Compares the NLS with the VA1 data (run envelope.m first).

clear; close all;

%% Coefficients
g      = 9.81;
omega0 = 2*pi;
k0     = omega0^2 / g;
cg     = omega0 / (2*k0);
gamma1 = -omega0 / (8*k0^2);
gamma2 = -omega0*k0^2 / 2;
p = gamma1 / cg^3;
q = gamma2 / cg;

%% ===================== VA1 DATA =====================================
if ~isfile('envelope_VA1.mat')      % made by envelope.m
    run('envelope.m');
end
S = load('envelope_VA1.mat');       % time, X, probeNums, A

% Initial condition: envelope at probe 21 over a ~100 s window, dT = 0.1 s.
% The window end is chosen so f(T) nearly matches at both ends (periodic T).
tStart = 50;  dT = 0.1;
f      = S.A(:,1);
tEnds  = tStart + 100 + (-5:dT:5);
[~, b] = min(abs(interp1(S.time, f, tEnds) - interp1(S.time, f, tStart)));
T      = (0 : dT : tEnds(b) - tStart - dT/2)';
A0     = interp1(S.time, f, tStart + T);

% Solve out to the last probe, saving at every 1.2 m (one probe spacing)
[Asave, E, Xsave, Xall] = solveNLS(A0, dT, max(S.X), 1.2, p, q);
fprintf('VA1: window %.1f-%.1f s, max relative change in E = %.1e\n', ...
        tStart, tEnds(b), max(abs(E - E(1))) / E(1));

% Compare with the measured envelope at each probe. In the moving frame,
% the probe at distance X sees time T at t = tStart + T + X/cg.
nP = numel(S.X);
A_nls = zeros(numel(T), nP);  A_dat = A_nls;
for j = 1:nP
    A_nls(:,j) = abs(Asave(:, round(S.X(j)/1.2) + 1));
    A_dat(:,j) = interp1(S.time, S.A(:,j), tStart + T + S.X(j)/cg);
end

% Plot: measured vs NLS at a few probes
show = [21 16 11 5 1];
figure('Name', 'VA1: NLS vs measured', 'Position', [100 100 900 800]);
for k = 1:numel(show)
    j = find(S.probeNums == show(k));
    subplot(numel(show), 1, k);
    plot(T, A_dat(:,j), 'k-', T, A_nls(:,j), 'r--', 'LineWidth', 1.2); grid on;
    ylabel('|A| (m)');
    title(sprintf('Probe %d  (X = %.1f m)', show(k), S.X(j)));
    if k == 1, legend('Measured', 'NLS', 'Location', 'northeast'); end
end
xlabel('T (s)');

% Plot: conservation of E
figure('Name', 'VA1: conservation of E');
plot(Xall, (E - E(1)) / E(1), 'LineWidth', 1.2); grid on;
xlabel('X (m)'); ylabel('(E - E_0)/E_0'); title('VA1: Relative change in E');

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
