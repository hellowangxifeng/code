function files = rd_fig_service(R,o)
%RD_FIG_SERVICE Fig8: RX service-region availability across winds (99.9% spot-covered tiles).
%   World exit direction-cosine maps (s_x, s_y) at the main RX height z, showing:
%     - sea-state availability Pr_t[x_0 in Omega(t)] across wave motion
%     - 95% (dashed) and 99% (solid) applicability boundaries
%     - calm normal-ward edge RX (square) versus recommended cone-centre RX (star)
S = R.serviceRegion;
iz = rd_fig_index(R.distancesM,o.mainDistanceM);
nw = numel(R.winds);
sAxis = S.sAxis;
tileW = max(2.4,3.4/nw);
[fig,layout] = rd_fig_new(1,nw,o,tileW,max(2.35,tileW-0.05));
axLast = gobjects(1);
for iw = 1:nw
    reg = S.regions(iz,iw);
    ax = nexttile(layout);
    axLast = ax;
    imagesc(ax,sAxis,sAxis,double(reg.availability));
    set(ax,'YDir','normal');
    axis(ax,'equal'); axis(ax,'tight');
    clim(ax,[0 1]);
    colormap(ax,o.mapColormap);
    hold(ax,'on');
    if any(reg.omega95,'all')
        contour(ax,sAxis,sAxis,double(reg.omega95),[0.5 0.5],'w--','LineWidth',0.9);
    end
    if any(reg.omega99,'all')
        contour(ax,sAxis,sAxis,double(reg.omega99),[0.5 0.5],'w-','LineWidth',1.2);
    end
    th = linspace(0,2*pi,181);
    plot(ax,sin(deg2rad(60))*cos(th),sin(deg2rad(60))*sin(th),'w:','LineWidth',0.7);
    hEdge = plot(ax,reg.edgeS(1),reg.edgeS(2),'ws','MarkerSize',5.5, ...
        'MarkerFaceColor',[0.85 0.2 0.2],'LineWidth',0.8);
    hRec = plot(ax,reg.recommendedS(1),reg.recommendedS(2),'wp','MarkerSize',7.5, ...
        'MarkerFaceColor',[0.1 0.8 0.3],'LineWidth',0.8);
    set(ax,'FontName',o.fontName,'FontSize',o.fontSize,'Box','on', ...
        'XLim',[sAxis(1) sAxis(end)],'YLim',[sAxis(1) sAxis(end)]);
    xlabel(ax,'world exit s_x');
    if iw==1, ylabel(ax,'world exit s_y'); end
    title(ax,sprintf('U = %g m/s (\\theta_{95} = %.1f^\\circ)',reg.wind,reg.eqHalfAngle95Deg), ...
        'FontName',o.fontName,'FontSize',o.fontSize,'FontWeight','normal');
    if iw==1
        legend(ax,[hEdge,hRec],{'Edge RX','Recommended RX'},'Location','northwest', ...
            'TextColor','w','Color','none','EdgeColor','none','FontSize',o.fontSize-1.5);
    end
end
cb = colorbar(axLast);
cb.Layout.Tile = 'east';
cb.Label.String = 'Availability Pr_t[x_0 \in \Omega(t)]';
cb.FontName = o.fontName;
cb.FontSize = o.fontSize;
title(layout,sprintf('Service region (z = %g m, %.0f tiles, %.1f%% spot)', ...
    R.distancesM(iz),S.regions(iz,1).meanActiveTiles,100*R.config.array.spotCoverage), ...
    'FontName',o.fontName,'FontSize',o.fontSize);
files = rd_fig_save(fig,'fig8_service_region',o);
end
