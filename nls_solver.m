%% MATH 450 Final Project - NLS solver
% NLS in the moving frame:
%   i A_X + p A_TT + q |A|^2 A = 0,   p = gamma1/cg^3,  q = gamma2/cg
% A_TT uses a central difference on a periodic T grid, then we step in X
% with RK4 on  dA/dX = i*(p*A_TT + q*|A|^2*A)
%
% Part 1 is the test case from the PDF.
% Part 2 is the tank data (run envelope.m first with the same dataset)

clear; close all;

dataset = 'VA1_001';
uniformSpacing = false;   % true = 1.2 m between every probe, no gap at probe 10

%% Coefficients
[cg, p, q] = waveCoefficients();

%% Part 1: test case
% A(0,T) = a0*(1 + 0.1*cos(Omega*T)) for 0 <= T < 4*pi/Omega.
% Benjamin-Feir instability - the modulation only grows if Omega < Omega_c,
% so Omega = 1 should grow and Omega = 1.2 shouldn't
% Calculated to 100m to see behavior more clearly
a0     = 0.03;
Omegas = [1, 1.2];
Xend   = 100;
Omega_c = sqrt(2*q*a0^2/p);
fprintf('Benjamin-Feir instability cutoff Omega_c = %.3f 1/s\n', Omega_c);

for m = 1:2
    N  = 256;
    dT = (4*pi/Omegas(m)) / N;
    T  = (0:N-1)' * dT;             % periodic, so T = Tfinal is left out
    A0 = a0 * (1 + 0.1*cos(Omegas(m)*T));
    [Asave, E, Xsave, Xall] = solveNLS(A0, dT, Xend, 0.1, p, q);
    tc(m) = struct('T', T, 'A', abs(Asave), 'E', E, 'Xsave', Xsave, 'Xall', Xall);
    % Transform the complex field before taking magnitudes.
    nonlinearSpectrum{m} = abs(fft(Asave,[],1))/N;
    spectralE = N*dT*sum(nonlinearSpectrum{m}.^2,1);
    assert(max(abs(spectralE/E(1)-1)) < 1e-10,'Spectral energy drift');
    peak = max(abs(Asave), [], 1);  % biggest |A| at each saved X
    [pmax, imax] = max(peak);
    fprintf(['Omega = %.1f: peak |A| = %.4f m at X = 0, %.4f m at X = 20, ' ...
             '%.4f m at X = 100 (max %.4f m at X = %.1f m); ' ...
             'max relative change in E = %.1e\n'], Omegas(m), peak(1), ...
            peak(round(20/0.1) + 1), peak(end), pmax, Xsave(imax), max(abs(E - E(1))) / E(1));
end

% plot settings
cols  = [0.85 0.33 0.10; 0 0.45 0.74];
lbl   = @(m) sprintf('\\Omega = %.1f s^{-1}', Omegas(m));
Xshow = [0 20 50 100];
Xcols = [0 0 0; 0.49 0.18 0.56; 0 0.62 0.45; 0.93 0.69 0.13];

% peak amplitude and change in E vs X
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

% |A| vs T at a few distances
figure('Name', 'Test case: |A| vs T', 'Position', [100 100 1100 450]);
for m = 1:2
    subplot(1,2,m); hold on;
    for k = numel(Xshow):-1:1       % draw X = 0 last so it sits on top
        [~, c] = min(abs(tc(m).Xsave - Xshow(k)));
        style = '-'; if Xshow(k) == 0, style = '--'; end
        h(k) = plot(tc(m).T, tc(m).A(:,c), style, 'Color', Xcols(k,:), 'LineWidth', 2);
    end
    hold off; grid on; box on; xlim([0 tc(m).T(end)]);
    xlabel('T (s)'); ylabel('|A| (m)'); title(['|A| vs T,  ' lbl(m)]);
    legend(h, arrayfun(@(x) sprintf('X = %d m', x), Xshow, 'UniformOutput', false), ...
           'Location', 'southoutside', 'Orientation', 'horizontal');
end

%% Linear check: q = 0 has an exact solution
% With q = 0 each Fourier mode e^(i*w*T) just picks up a phase
% e^(-i*p*w^2*X), so for the test case
%   A(X,T) = a0*(1 + 0.1*cos(Omega*T)*exp(-1i*p*Omega^2*X))
% Error is relative to a0. Halving dT should cut it by about 4 (2nd order).
Ns = [64 128 256];
figure('Name', 'Linear check', 'Position', [100 100 1100 420]);
for m = 1:2
    for n = 1:numel(Ns)
        dT = (4*pi/Omegas(m)) / Ns(n);
        T  = (0:Ns(n)-1)' * dT;
        A0 = a0 * (1 + 0.1*cos(Omegas(m)*T));
        [Asave, ~, Xsave] = solveNLS(A0, dT, Xend, 0.1, p, 0);
        Aex = a0 * (1 + 0.1*cos(Omegas(m)*T) .* exp(-1i*p*Omegas(m)^2*Xsave));
        err = max(abs(Asave - Aex), [], 1) / a0;
        fprintf('Linear, Omega = %.1f, N = %3d: max error at X = 20 is %.1e, at X = 100 is %.1e\n', ...
                Omegas(m), Ns(n), err(round(20/0.1) + 1), err(end));
    end

    assert(isequal(Xsave,tc(m).Xsave) && size(Aex,1)==size(nonlinearSpectrum{m},1))
    linearSpectrum{m} = abs(fft(Aex,[],1))/size(Aex,1);

    % exact vs numerical |A| at X = 20 (finest grid)
    subplot(1,2,1); hold on;
    c = round(20/0.1) + 1;
    plot(T, abs(Aex(:,c)), '-', 'Color', cols(m,:), 'LineWidth', 1.8);
    plot(T(1:8:end), abs(Asave(1:8:end,c)), 'o', 'Color', cols(m,:));
    hold off; grid on; box on;
    xlabel('T (s)'); ylabel('|A| (m)'); title('Linear (q = 0), X = 20 m');

    % error vs X (finest grid)
    subplot(1,2,2);
    semilogy(Xsave, err, 'Color', cols(m,:), 'LineWidth', 1.5); hold on;
    grid on; box on;
    xlabel('X (m)'); ylabel('max_T |A - A_{exact}| / a_0'); title('Error vs exact solution');
end
subplot(1,2,1); xlim([0 4*pi]);
legend([lbl(1) ' exact'], [lbl(1) ' numerical'], [lbl(2) ' exact'], [lbl(2) ' numerical'], ...
       'Location', 'southoutside', 'NumColumns', 2);
subplot(1,2,2); hold off; legend(lbl(1), lbl(2), 'Location', 'southeast');

%% Fourier modes for both prescribed modulations
% The period 4*pi/Omega gives bin spacing Omega/2, so the sidebands
% at +/-Omega and +/-2*Omega correspond to FFT indices +/-2 and +/-4.
if ~isfolder('figures'), mkdir('figures'); end
for m = 1:numel(Omegas)
    modeX = tc(m).Xsave;
    linearModes = linearSpectrum{m};
    nonlinearModes = nonlinearSpectrum{m};
    pos = [1 3 5];
    neg = [1 size(linearModes,1)-1 size(linearModes,1)-3];
    expected = [a0; 0.05*a0; 0];
    assert(max(abs(linearModes(pos,:)-expected),[],'all') < 1e-12)
    figModes = figure('Name','Fourier modes','Color','w','Position',[100 100 1120 490]);
    tiles = tiledlayout(1,2,'TileSpacing','compact');
    spectra = {linearModes, nonlinearModes};
    headings = {'Linear Schrödinger   |   Exact solution','Nonlinear Schrödinger   |   RK4'};
    for k = 1:2
        modes = spectra{k};
        % The even cosine input gives equal magnitudes on both sides.
        assert(max(abs(modes(pos,:)-modes(neg,:)),[],'all') < 1e-10)
        nexttile
        plot(modeX,1000*modes(pos,:)','LineWidth',2.2)
        xline(20,'k:','20 m','HandleVisibility','off','LabelVerticalAlignment','middle')
        grid on; box on; xlim([0 Xend]); ylim([-0.7 32])
        title(headings{k})
    end
    xlabel(tiles,'Propagation distance X (m)')
    ylabel(tiles,'Fourier coefficient magnitude (mm)')
    lg = legend('Carrier (0)','First sidebands (\pm\Omega)','Second sidebands (\pm2\Omega)', ...
        'Orientation','horizontal');
    lg.Layout.Tile = 'south';
    sgtitle(sprintf('Fourier modes of the complex envelope   |   \\Omega = %g rad/s',Omegas(m)))
    file = 'test_case_fourier_modes.png';
    if Omegas(m) ~= 1
        file = sprintf('test_case_fourier_modes_%g.png',Omegas(m));
    end
    exportgraphics(figModes,fullfile('figures',file),'Resolution',180);
end

%% Part 2: tank data
envFile = ['envelopes_' dataset '.mat'];   % from envelope.m
if ~isfile(envFile)
    error('%s not found: run envelope.m with fileName = ''%s.DAT'' first.', ...
          envFile, dataset);
end
S  = load(envFile);                 % time, X, probeNums, A_hil, A_avg
if uniformSpacing, S.X = (0:numel(S.X)-1) * 1.2; end
Am = S.A_hil;
name = strtok(dataset, '_');
tStart = 50;
R = compareWaves(S, tStart, 100, false);
T = R.T; A_dat = R.data; A_nls = R.nls; A_lin = R.linear;
A_sh = R.aligned; lag = R.lag(1,:); E = R.E; Xall = R.Xall;
fprintf('%s: window %.1f-%.1f s, max relative change in E = %.2g\n', ...
    name, tStart, R.stop, max(abs(E/E(1)-1)));
fprintf('Mean relative RMS across all 19 downstream probes\n');
disp(R.summary);
fprintf('Probe 1 lag %.2f s. Probes 9-1 NLS error %.3f, upstream timing correction %.3f\n', ...
    lag(end), R.testRaw, R.testCorrected);

show  = [21 16 11 5 1];
Tlbl  = 'T = t - t_{start} - X/c_g  (s)';

plotEnvelopes(name,R,S.probeNums,S.X,'on');

% what the moving frame does: measured envelopes in lab time vs in T
figure('Name', [name ': lab frame vs moving frame'], 'Position', [100 100 1100 600]);
off = 0.05;                         % vertical offset between probes
for k = 1:numel(show)
    j = find(S.probeNums == show(k));
    subplot(1,2,1); hold on;
    plot(S.time, Am(:,j) + off*(k-1), 'LineWidth', 1.1);
    subplot(1,2,2); hold on;
    plot(T, A_dat(:,j) + off*(k-1), 'LineWidth', 1.1);
end
leg = arrayfun(@(n) sprintf('Probe %d', n), show, 'UniformOutput', false);
subplot(1,2,1); hold off; grid on; box on; xlim(tStart + [0 T(end)]);
xlabel('Lab time t (s)'); ylabel('|A| + offset (m)');
title('Measured envelope vs lab time t');
subplot(1,2,2); hold off; grid on; box on; xlim([0 T(end)]);
xlabel(Tlbl); ylabel('|A| + offset (m)');
title('Same data in the moving frame');
legend(leg, 'Location', 'eastoutside');

% conservation of E
figure('Name', [name ': conservation of E']);
plot(Xall, (E - E(1)) / E(1), 'LineWidth', 1.2); grid on;
xlabel('X (m)'); ylabel('(E - E_0)/E_0'); title([name ': Relative change in E']);
