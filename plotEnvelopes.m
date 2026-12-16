function fig = plotEnvelopes(name,R,probe,x,visibility)
% First and last validation probes. The same upstream fit shifts both records.
fig = figure('Visible',visibility,'Position',[100 100 1100 610],'Color','w');
tiles = tiledlayout(2,1,'TileSpacing','compact');
selected = ismember(probe,[9 1]);
top = 1.08*max([R.correctedData(:,selected) R.nls(:,selected)],[],'all');
for n = [9 1]
    j = find(probe==n);
    nexttile
    plot(R.T,R.correctedData(:,j),'Color',[0 0.38 0.66],'LineWidth',1.5)
    hold on
    plot(R.T,R.nls(:,j),'--','Color',[0.8 0.24 0.04],'LineWidth',1.5)
    xlim([0 R.T(end)]); ylim([0 top]); grid on; ylabel('|A| (m)')
    title(sprintf('Probe %d at %.1f m   |   fitted shift %+.2f s',n,x(j),R.beta*x(j)))
end
xlabel(tiles,'Moving-frame time T = t - t_{start} - X/c_g  (s)')
lg = legend('Measured with upstream timing correction','NLS','Orientation','horizontal');
lg.Layout.Tile = 'south';
sgtitle(sprintf('%s   |   Downstream wave envelopes',name))
end
