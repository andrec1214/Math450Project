function R = compareWaves(S, start, duration, matchSlope)
% Moving-frame comparison. Only probe 21 determines the periodic input.
[cg,p,q] = waveCoefficients();
dt = 0.1;
x = S.X;
f = S.A_hil(:,1);
ends = start + duration + (-5:dt:5);
values = interp1(S.time,f,[start ends]);
cost = (values(2:end)-values(1)).^2;
if matchSlope
    % Central slope over two grid intervals. Normalize to balance units.
    t = start:dt:ends(end);
    y = interp1(S.time,f,t);
    slope = (interp1(S.time,f,[start ends]+dt) - ...
             interp1(S.time,f,[start ends]-dt))/(2*dt);
    cost = cost/max(var(y),eps) + (slope(2:end)-slope(1)).^2 / ...
        max(var(gradient(y,dt)),eps);
end
[~,b] = min(cost);
R.stop = ends(b);
N = round((R.stop-start)/dt);
R.T = (0:N-1)'*dt;
a = interp1(S.time,f,start+R.T);
[A,R.E,~,R.Xall] = solveNLS(a,dt,max(x),1.2,p,q);
R.field = A(:,round(x/1.2)+1);
R.nls = abs(R.field);
w = 2*pi/(N*dt)*[0:ceil(N/2)-1,-floor(N/2):-1]';
R.linear = abs(ifft(fft(a).*exp(-1i*p*w.^2*x),[],1));
models = {R.nls,R.linear,repmat(a,1,numel(x))};
times = start + R.T + x/cg;
R.data = zeros(size(times));
R.aligned = R.data;
R.lag = zeros(3,numel(x));
R.raw = R.lag;
R.shape = R.lag;
% Interpolate once at 50 Hz. Each candidate selects every fifth sample.
taus = (-300:300)*0.02;
indices = (1:5:5*N)' + (0:600);
for j = 1:numel(x)
    grid = times(1,j) + (-300:5*(N-1)+300)'*0.02;
    v = interp1(S.time,S.A_hil(:,j),grid);
    assert(all(isfinite(v)),'Comparison window extends outside data.');
    candidates = v(indices);
    measured = candidates(:,301);
    R.data(:,j) = measured;
    for k = 1:3
        pred = models{k}(:,j);
        R.raw(k,j) = norm(pred-measured)/norm(measured);
        [~,i] = min(sum((pred-candidates).^2,1));
        R.lag(k,j) = taus(i);
        shifted = candidates(:,i);
        R.shape(k,j) = norm(pred-shifted)/norm(shifted);
        if k == 1, R.aligned(:,j) = shifted; end
    end
end
downstream = S.probeNums ~= 21;
R.summary = table(["NLS";"Linear";"Transport"],mean(R.raw(:,downstream),2), ...
    mean(R.shape(:,downstream),2),sum(abs(R.lag(:,downstream))==6,2), ...
    'VariableNames',{'Model','Raw','Aligned','LagLimitHits'});
% Estimate one timing slope through the origin on probes 20-11 only.
% Apply it to observation times for validation, leaving cg, p and q fixed.
train = S.probeNums >= 11 & downstream;
test = S.probeNums <= 9;
R.beta = dot(x(train),R.lag(1,train))/sum(x(train).^2);
corrected = zeros(size(times));
for j = 1:numel(x)
    corrected(:,j) = interp1(S.time,S.A_hil(:,j),times(:,j)+R.beta*x(j));
end
assert(all(isfinite(corrected),'all'),'Corrected times outside data.');
R.correctedData = corrected;
R.corrected = vecnorm(R.nls-corrected)./vecnorm(corrected);
R.testRaw = mean(R.raw(1,test));
R.testCorrected = mean(R.corrected(test));
R.measuredE = dt*sum(R.data.^2,1);
R.modelE = dt*sum(R.nls.^2,1);
end
