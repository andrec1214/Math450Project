%% MATH 450 Final Project - envelope of the wave probe data
% Gets |A| at every probe two ways (Hilbert transform and crest/trough
% average) and saves it for nls_solver.m
%
% Data: column 1 is time, columns 2-22 are probes 1-21 (elevation in m)
% Sampled every 0.02 s, probes 1.2 m apart, 1 Hz carrier
% Probe 10 (column 11) dropped

%% Load data
fileName = 'VA1_001.DAT';
[time, probes, probeNums, X, A_hil] = loadWaves(fileName);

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
