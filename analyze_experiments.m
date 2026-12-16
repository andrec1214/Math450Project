function analyze_experiments()
% Reproduce both experiments directly from the DAT files, without .mat files.
out = 'results';
if ~isfolder(out), mkdir(out); end
for dataset = ["VA1_001","G1"]
    [S.time,probes,S.probeNums,S.X,S.A_hil] = loadWaves(dataset+".DAT");
    folder = fullfile(out,dataset);
    if ~isfolder(folder), mkdir(folder); end
    prefix = fullfile(folder,dataset);
    R = compareWaves(S,50,100,false);
    fprintf('%s, 50 to %.1f s\n',dataset,R.stop);
    disp(R.summary);
    writetable(R.summary,prefix+"_models.csv");
    x = S.X;
    probe = S.probeNums;
    % Independent nearest-station delays, using a common 50-150 s record.
    delay = nan(size(x));
    t = (50:0.02:149.98)';
    for j = 2:numel(x)
        first = interp1(S.time,S.A_hil(:,j-1),t);
        next = interp1(S.time,S.A_hil(:,j),t+(0:200)*0.02);
        [~,i] = min(sum((first-next).^2,1));
        delay(j) = (i-1)*0.02;
    end
    detail = array2table([probe; x; delay; R.raw; R.lag; R.shape; ...
        R.beta*x; R.corrected; R.measuredE; R.modelE]', ...
        'VariableNames',{'Probe','X_m','PreviousDelay_s','NLS','Linear','Transport', ...
        'NLSLag_s','LinearLag_s','TransportLag_s','NLSAligned','LinearAligned', ...
        'TransportAligned','FittedLag_s','NLSCorrected','MeasuredE','ModelE'});
    writetable(detail,prefix+"_probes.csv");
    % Nonoverlapping at each station. Reserve space for travel and lag search.
    starts = 50:80:(S.time(end)-80-max(x)/waveCoefficients()-6);
    windows = zeros(numel(starts)+1,12);
    windows(1,:) = metrics(R,50);
    for k = 1:numel(starts)
        B = compareWaves(S,starts(k),75,false);
        C = compareWaves(S,starts(k),75,true);
        windows(k+1,:) = metrics(B,starts(k));
        windows(k+1,11:12) = [C.stop,interior(C)];
    end
    W = array2table(windows,'VariableNames',{'Start_s','End_s','NLS','Linear', ...
        'Transport','Beta_s_per_m','TestRaw','TestCorrected','MaxRelativeDrift', ...
        'InteriorNLS','SlopeMatchedEnd_s','InteriorSlopeMatchedNLS'});
    writetable(W,prefix+"_windows.csv");
    disp(W)
    fig = figure('Visible','off','Position',[100 100 1100 740],'Color','w');
    tiledlayout(2,2,'TileSpacing','compact');
    nexttile;
    plot(x,100*R.raw','LineWidth',1.6); grid on
    legend('NLS','Linear','Transport','Location','northwest')
    xlabel('X (m)'); ylabel('Relative RMS error (%)'); title('Unadjusted predictions')
    nexttile;
    plot(x,R.lag(1,:),'o-',x,R.beta*x,'--','LineWidth',1.5);
    xline(13.2,':','HandleVisibility','off'); grid on
    legend('Local NLS lag','Fit from probes 20–11','Location','southwest')
    xlabel('X (m)'); ylabel('Time shift (s)'); title('Timing fit and downstream validation')
    nexttile;
    plot(x,R.measuredE/R.measuredE(1),'o-',x,R.modelE/R.modelE(1),'--','LineWidth',1.5)
    grid on; xlabel('X (m)'); ylabel('E / E_0'); title('Envelope integral in the moving frame')
    legend('Measured','NLS','Location','best')
    nexttile;
    y = interp1(S.time,probes(:,1),t);
    amplitude = 2*abs(fft(y))/numel(y);
    frequency = (0:numel(y)-1)'*50/numel(y);
    plot(frequency,amplitude,'LineWidth',1.4); xlim([0.5 1.5]); grid on
    xlabel('Frequency (Hz)'); ylabel('Amplitude (m)'); title('Probe 21 elevation spectrum, 50–150 s')
    sgtitle(sprintf('%s   |   Moving-frame comparison, 50–%.1f s',dataset,R.stop),'Interpreter','none')
    exportgraphics(fig,prefix+"_analysis.png",'Resolution',150);
    close(fig)
    plotValidation(dataset,prefix,R,W,probe,x)
end
end

function row = metrics(R,start)
row = [start,R.stop,R.summary.Raw',R.beta,R.testRaw,R.testCorrected, ...
    max(abs(R.E/R.E(1)-1)),interior(R),NaN,NaN];
end

function e = interior(R)
% All candidate windows span at least 70 s, so reserve 5 s at either end.
idx = R.T >= 5 & R.T < 65;
D = R.data(idx,2:end);
e = mean(vecnorm(R.nls(idx,2:end)-D)./vecnorm(D));
end


function plotValidation(dataset,prefix,R,W,probe,x)
fig = figure('Visible','off','Position',[100 100 1180 790],'Color','w');
tiledlayout(3,2,'TileSpacing','compact');
test = probe <= 9;
nexttile
bar(probe(test),100*[R.raw(1,test); R.corrected(test)]')
set(gca,'XDir','reverse'); ylim([0 100]); grid on
xlabel('Probe number'); ylabel('Relative RMS error (%)')
title('Downstream probes in the original window')
legend('Original','Timing correction','Orientation','horizontal','Location','northoutside')
nexttile
bar(100*[W.TestRaw(2:end),W.TestCorrected(2:end)])
xticks(1:height(W)-1); xticklabels(string(W.Start_s(2:end)))
ylim([0 110]); grid on
xlabel('Window start (s)'); ylabel('Mean relative RMS error (%)')
title('Probes 9–1 across separate windows')
legend('Original','Timing correction','Orientation','horizontal','Location','northoutside')
for n = [9 1]
    j = find(probe==n);
    nexttile([1 2])
    plot(R.T,R.data(:,j),'Color',[0.6 0.6 0.6]); hold on
    plot(R.T,R.correctedData(:,j),'Color',[0 0.38 0.66],'LineWidth',1.4)
    plot(R.T,R.nls(:,j),'--','Color',[0.8 0.24 0.04],'LineWidth',1.4)
    xlim([0 R.T(end)]); ylim([0 1.3*max([R.data(:,j);R.correctedData(:,j);R.nls(:,j)])])
    grid on; ylabel('|A| (m)'); xlabel('T = t - t_{start} - X/c_g  (s)')
    title(sprintf('Probe %d at %.1f m   |   fitted shift %+.2f s',n,x(j),R.beta*x(j)))
    legend('Measured','Measured with upstream timing fit','NLS','Orientation','horizontal','Location','north')
end
sgtitle(dataset+"   |   Timing fit from probes 20–11, tested on probes 9–1",'Interpreter','none')
exportgraphics(fig,prefix+"_validation.png",'Resolution',150);
close(fig)
end
