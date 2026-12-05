%% MATH 450 Final Project: wave probe data and amplitude envelope
% Data (instructor's announcement): column 1 = time, columns 2-22 = surface
% elevation (m) at probes 1-21. Probe 10 (column 11) is broken and removed.
% Sampling 0.02 s, probe spacing 1.2 m, primary wave 1 Hz (omega_0 = 2*pi).
%
% Computes the envelope |A| at every probe two ways (Hilbert transform and
% peak/trough average) and saves it for nls_solver.m.

%% Load data
fileName = 'VA1_001.DAT';     % or 'G1.DAT'
M = load(fileName);
M(:, 11) = [];                % remove probe 10

time   = M(:,1);
probes = fliplr(M(:, 2:21));  % columns ordered 21, 20, ..., 11, 9, ..., 1

probeNums = [21:-1:11, 9:-1:1];
X = (21 - probeNums) * 1.2;   % distance from probe 21 (m)

% Skip wavemaker start-up, and remove each probe's mean
idx    = time >= 40;
time   = time(idx);
probes = probes(idx, :);
probes = probes - mean(probes, 1);

%% Envelope from the data points (probe 21)
% Crests and troughs of the measured signal, with curves through them.
y  = probes(:,1);
up = islocalmax(y, 'MinSeparation', 0.6, 'SamplePoints', time);
lo = islocalmin(y, 'MinSeparation', 0.6, 'SamplePoints', time);
upperEnv = interp1(time(up), y(up), time, 'pchip', NaN);
lowerEnv = interp1(time(lo), y(lo), time, 'pchip', NaN);

figure();
plot(time, y, 'Color', [0.75 0.75 0.75]); hold on;
plot(time, upperEnv, 'r-', 'LineWidth', 1.5);
plot(time, lowerEnv, 'b-', 'LineWidth', 1.5);
plot(time(up), y(up), 'r.', 'MarkerSize', 10);
plot(time(lo), y(lo), 'b.', 'MarkerSize', 10);
hold off; grid on;
xlabel('Time (s)'); ylabel('Elevation (m)');
title('Probe 21: Envelope Through Crests and Troughs');
legend('\eta (true data)', 'Upper envelope', 'Lower envelope', 'Crests', 'Troughs', ...
       'Location', 'best');

%% Waterfall (stacked) plot of all probes
figure();
s = stackedplot(time, probes);
xlabel('Time (s)');
title('Stacked Plot of Probe Data');
s.GridVisible = 'on';

%% Method 1: Hilbert transform, A = |eta + i*H[eta]|
% Smoothed over 50 samples (1 s = one wave period). Unreliable in the first
% and last few seconds of the record.
A_hil = abs(analyticSignal(probes));
A_hil = movmean(A_hil, 50, 1);

%% Method 2: peak/trough average, A = (A+ - A-)/2
% Crests are ~1 s apart, so MinSeparation = 0.6 s.
A_avg = NaN(size(probes));
for j = 1:numel(probeNums)
    y = probes(:, j);
    up = islocalmax(y, 'MinSeparation', 0.6, 'SamplePoints', time);
    lo = islocalmin(y, 'MinSeparation', 0.6, 'SamplePoints', time);
    Aplus  = interp1(time(up), y(up), time, 'pchip', NaN);
    Aminus = interp1(time(lo), y(lo), time, 'pchip', NaN);
    A_avg(:, j) = (Aplus - Aminus) / 2;
end

%% Envelope at probe 21 (initial condition for the NLS)
figure();
plot(time, probes(:,1), 'Color', [0.7 0.7 0.7]); hold on;
plot(time, A_hil(:,1), 'b-',  'LineWidth', 1.5);
plot(time, A_avg(:,1), 'r--', 'LineWidth', 1.5);
hold off; grid on;
xlabel('Time (s)'); ylabel('Elevation (m)');
title('Probe 21 Envelope');
legend('\eta (true data)', 'Hilbert', 'Average');

%% Save for nls_solver.m
[~, baseName] = fileparts(fileName);
save(['envelopes_' baseName '.mat'], 'time', 'X', 'probeNums', 'A_hil', 'A_avg');

%% Analytic signal eta + i*H[eta] via FFT (same as hilbert(), no toolbox)
function z = analyticSignal(x)
    n = size(x, 1);
    h = zeros(n, 1);
    if mod(n, 2) == 0
        h([1, n/2 + 1]) = 1;
        h(2:n/2) = 2;
    else
        h(1) = 1;
        h(2:(n+1)/2) = 2;
    end
    z = ifft(fft(x, [], 1) .* h, [], 1);
end

