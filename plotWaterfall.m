function fig = plotWaterfall(name,time,probes,probeNums,visibility)
% One shared time axis. Preserve relative amplitudes across probes.
fig = figure('Visible',visibility,'Position',[100 100 1150 800],'Color','w');
spacing = 2.05*max(abs(probes),[],'all');
offset = (numel(probeNums)-1:-1:0)*spacing;
plot(time,probes+offset,'Color',[0 0.38 0.66],'LineWidth',0.55)
yticks(flip(offset)); yticklabels(string(flip(probeNums)))
xlim([time(1) time(end)]); ylim([-spacing/2 offset(1)+spacing/2])
xlabel('Laboratory time (s)'); ylabel('Probe number')
title(sprintf('%s   |   Surface elevation with %.3f m vertical offsets',name,spacing))
end
