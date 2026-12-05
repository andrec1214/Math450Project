%% MATH 450 Final Project: envelope from the VA1 data
% Column 1 = time, columns 2-22 = elevation (m) at probes 1-21.
% Probe 10 (column 11) is broken. Probes are 1.2 m apart, sampled at 50 Hz.

%% Load data
M = load('VA1_001.DAT');
M(:, 11) = [];                      % remove probe 10

time   = M(:,1);
probes = fliplr(M(:, 2:21));        % probe 21 (wavemaker side) first
probeNums = [21:-1:11, 9:-1:1];
X = (21 - probeNums) * 1.2;         % distance from probe 21 (m)

keep   = time >= 40;                % skip wavemaker start-up
time   = time(keep);
probes = probes(keep, :);
probes = probes - mean(probes, 1);  % still water at zero

%% Waterfall plot
figure();
s = stackedplot(time, probes);
xlabel('Time (s)');
title('VA1: Stacked Plot of Probe Data');
s.GridVisible = 'on';

%% Envelope from crests and troughs: A = (A+ - A-)/2
% Crests are ~1 s apart (1 Hz waves), so MinSeparation = 0.6 s.
A = NaN(size(probes));
for j = 1:numel(probeNums)
    y  = probes(:, j);
    up = islocalmax(y, 'MinSeparation', 0.6, 'SamplePoints', time);
    lo = islocalmin(y, 'MinSeparation', 0.6, 'SamplePoints', time);
    Aplus  = interp1(time(up), y(up), time, 'pchip', NaN);
    Aminus = interp1(time(lo), y(lo), time, 'pchip', NaN);
    A(:, j) = (Aplus - Aminus) / 2;
end

%% Plot: probe 21 data with its crests, troughs and envelope
y  = probes(:, 1);
up = islocalmax(y, 'MinSeparation', 0.6, 'SamplePoints', time);
lo = islocalmin(y, 'MinSeparation', 0.6, 'SamplePoints', time);

figure();
plot(time, y, 'Color', [0.75 0.75 0.75]); hold on;
plot(time(up), y(up), 'r.', 'MarkerSize', 10);
plot(time(lo), y(lo), 'b.', 'MarkerSize', 10);
plot(time, A(:,1), 'k-', 'LineWidth', 1.5);
hold off; grid on;
xlabel('Time (s)'); ylabel('Elevation (m)');
title('VA1 Probe 21: Envelope A = (A^+ - A^-)/2');
legend('\eta (data)', 'Crests', 'Troughs', 'Envelope |A|', 'Location', 'best');

%% Save for nls_solver.m
save('envelope_VA1.mat', 'time', 'X', 'probeNums', 'A');
