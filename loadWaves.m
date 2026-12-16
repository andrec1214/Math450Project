function [time, probes, probeNums, X, A_hil, baseband] = loadWaves(fileName)
% Use the physical probe numbers even across the missing station.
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

%% Method 1: Hilbert transform, A = |eta + i*H[eta]|
% smoothed over 50 samples (one wave period)
z = analyticSignal(probes);
if nargout >= 6
    % Positive-time convention: exp(+i*2*pi*t) carrier, so this corresponds
    % to conj(A) up to a constant spatial phase at each probe.
    baseband = z .* exp(-2i*pi*time);
end
A_hil = abs(z);
A_hil = movmean(A_hil, 50, 1);

end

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
