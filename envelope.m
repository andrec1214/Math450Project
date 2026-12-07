%% MATH 450 Final Project - envelope of the wave probe data
% Gets |A| at every probe two ways (Hilbert transform and crest/trough
% average) and saves it for nls_solver.m
%
% Data: column 1 is time, columns 2-22 are probes 1-21 (elevation in m)
% Sampled every 0.02 s, probes 1.2 m apart, 1 Hz carrier
% Probe 10 (column 11) dropped

%% Load data
fileName = 'VA1_001.DAT';
M = load(fileName);
M(:, 11) = [];                % drop probe 10

time   = M(:,1);
probes = fliplr(M(:, 2:21));  % descending from 21

probeNums = [21:-1:11, 9:-1:1];
X = (21 - probeNums) * 1.2;   % distance from probe 21 (m)

% skip the wavemaker start-up and remove the mean at each probe
idx    = time >= 40;
time   = time(idx);
probes = probes(idx, :);
probes = probes - mean(probes, 1);

%% Envelope through the crests and troughs (probe 21)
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
legend('True data', 'Upper envelope', 'Lower envelope', 'Crests', 'Troughs', ...
       'Location', 'best');

%% Waterfall plot of all probes
figure();
s = stackedplot(time, probes);
xlabel('Time (s)');
title('Stacked Plot of Probe Data');
s.GridVisible = 'on';

%% Method 1: Hilbert transform, A = |eta + i*H[eta]|
% smoothed over 50 samples (one wave period)
A_hil = abs(analyticSignal(probes));
A_hil = movmean(A_hil, 50, 1);

%% Method 2: average of crests and troughs, A = (A+ - A-)/2
% crests are about 1 s apart, so MinSeparation = 0.6 s is safe
A_avg = NaN(size(probes));
for j = 1:numel(probeNums)
    y = probes(:, j);
    up = islocalmax(y, 'MinSeparation', 0.6, 'SamplePoints', time);
    lo = islocalmin(y, 'MinSeparation', 0.6, 'SamplePoints', time);
    Aplus  = interp1(time(up), y(up), time, 'pchip', NaN);
    Aminus = interp1(time(lo), y(lo), time, 'pchip', NaN);
    A_avg(:, j) = (Aplus - Aminus) / 2;
end

%% Probe 21 envelope (initial condition)
figure();
plot(time, probes(:,1), 'Color', [0.7 0.7 0.7]); hold on;
plot(time, A_hil(:,1), 'b-',  'LineWidth', 1.5);
plot(time, A_avg(:,1), 'r--', 'LineWidth', 1.5);
hold off; grid on;
xlabel('Time (s)'); ylabel('Elevation (m)');
title('Probe 21 Envelope');
legend('True data', 'Hilbert', 'Average');

%% Save for nls_solver.m
[~, baseName] = fileparts(fileName);
save(['envelopes_' baseName '.mat'], 'time', 'X', 'probeNums', 'A_hil', 'A_avg');

%% eta + i*H[eta] using the FFT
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
