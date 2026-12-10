function sf_fig()
dir='/private/tmp/claude-501/s/609253845773/scratchpad/sffig';
T=readtable(fullfile(dir,'subfield_cells.csv'));
rois ={'DGCA3','CA1','SUB','ERC','PRC','PHC'};
names={'DG/CA3','CA1','Subiculum','Entorhinal (ERC)','Perirhinal (BA35/36)','Parahippocampal'};
ink=[38 38 47]/255;
cmpF=[0.74 0.71 0.85]; cmpD=[142 124 195]/255;   % compared: lavender fill, purple dots
novF=[0.86 0.86 0.86]; novD=[0.55 0.55 0.57];     % novel: gray
f=figure('Color','w','Units','pixels','Position',[40 40 1340 780]);
mL=0.065; mR=0.015; mT=0.05; mB=0.03; cg=0.035; rg=0.10;
wB=(1-mL-mR-2*cg)/3; hB=(1-mT-mB-rg)/2;
for i=1:numel(rois)
    row=ceil(i/3); col=mod(i-1,3)+1;
    bx=mL+(col-1)*(wB+cg);
    by=mB+(2-row)*(hB+rg);
    d=T(strcmp(T.roi,rois{i}),:);
    ch=d.sim_cmp_hit; cm=d.sim_cmp_miss; nh=d.sim_nov_hit; nm=d.sim_nov_miss;
    % stats (n=3)
    [~,p_acc]=ttest((ch+nh)/2,(cm+nm)/2);
    [~,p_int]=ttest((ch-cm)-(nh-nm));
    [~,p_c]=ttest(ch,cm); [~,p_n]=ttest(nh,nm);
    allv=[ch;cm;nh;nm]; yl=[min([allv;0]) max([allv;0])];
    pad=0.18*range(yl); if pad==0, pad=0.1; end
    ylim_=[yl(1)-pad yl(2)+pad*1.6];
    % block title + stats header (figure-normalized annotations)
    annotation('textbox',[bx by+hB*0.90 wB hB*0.08],'String',names{i},...
        'HorizontalAlignment','center','EdgeColor','none','Color',ink,...
        'FontName','Helvetica','FontSize',14,'FitBoxToText','off','VerticalAlignment','middle');
    annotation('textbox',[bx by+hB*0.80 wB hB*0.07],'String',...
        sprintf('accuracy p = %s      condition \\times accuracy p = %s',pf(p_acc),pf(p_int)),...
        'HorizontalAlignment','center','EdgeColor','none','Color',ink,...
        'FontName','Helvetica','FontSize',10,'Interpreter','tex','FitBoxToText','off','VerticalAlignment','middle');
    hA=hB*0.66; aB=by+hB*0.03; gap=0.010; wA=(wB-gap)/2;
    % compared sub-panel
    ax1=axes('Parent',f,'Units','normalized','Position',[bx aB wA hA]); hold(ax1,'on');
    drawcell(ax1,1,ch,cmpF,cmpD); drawcell(ax1,2,cm,cmpF,cmpD);
    yline(ax1,0,':','Color',[.6 .6 .6]); bracket(ax1,1,2,ylim_,p_c);
    style(ax1,ylim_,ink,'compared',true);
    % novel sub-panel
    ax2=axes('Parent',f,'Units','normalized','Position',[bx+wA+gap aB wA hA]); hold(ax2,'on');
    drawcell(ax2,1,nh,novF,novD); drawcell(ax2,2,nm,novF,novD);
    yline(ax2,0,':','Color',[.6 .6 .6]); bracket(ax2,1,2,ylim_,p_n);
    style(ax2,ylim_,ink,'novel',false);
end
annotation('textbox',[0.004 0.955 0.3 0.04],'String','N = 3 (subfield-segmented subjects)',...
    'EdgeColor','none','Color',[.45 .45 .47],'FontName','Helvetica','FontSize',10,...
    'HorizontalAlignment','left','VerticalAlignment','middle');
set(findall(f,'-property','FontName'),'FontName','Helvetica');
exportgraphics(f,fullfile(dir,'subfield_2x2_n3.pdf'),'ContentType','vector');
exportgraphics(f,fullfile(dir,'_sfprev.png'),'Resolution',140);
fprintf('done\n');
end

function drawcell(ax,x,v,fillc,dotc)
v=v(~isnan(v)); bw=0.5;
if numel(v)>=2
    q=quantile(v,[.25 .5 .75]);
    rectangle(ax,'Position',[x-bw/2 q(1) bw max(q(3)-q(1),eps)],'FaceColor',fillc,'EdgeColor','k','LineWidth',1.0);
    plot(ax,x+[-bw/2 bw/2],[q(2) q(2)],'k-','LineWidth',1.6);
    plot(ax,[x x],[min(v) q(1)],'k-','LineWidth',0.8); plot(ax,[x x],[q(3) max(v)],'k-','LineWidth',0.8);
end
jit=(rand(numel(v),1)-0.5)*0.22;
scatter(ax,x+jit,v,34,dotc,'filled','MarkerFaceAlpha',0.9,'MarkerEdgeColor',[.25 .25 .25],'LineWidth',0.3);
end

function bracket(ax,x1,x2,yl,p)
y=yl(2)-0.10*range(yl); h=0.03*range(yl);
plot(ax,[x1 x1 x2 x2],[y-h y y y-h],'k-','LineWidth',0.8);
text(ax,(x1+x2)/2,y+0.005*range(yl),['p = ' pf(p)],'HorizontalAlignment','center',...
    'VerticalAlignment','bottom','FontName','Helvetica','FontSize',9.5,'Color',[38 38 47]/255);
end

function style(ax,yl,ink,ttl,showy)
set(ax,'XLim',[0.4 2.6],'YLim',yl,'XTick',[1 2],'XTickLabel',{'correct','incorrect'},...
    'FontName','Helvetica','FontSize',10,'XColor',ink,'YColor',ink,'TickDir','out','Box','off','LineWidth',0.8);
title(ax,ttl,'FontName','Helvetica','FontWeight','normal','FontSize',11,'Color',ink);
if showy, ylabel(ax,'parameter estimate (\beta)','FontName','Helvetica','FontSize',10,'Color',ink);
else, set(ax,'YTickLabel',[]); end
end

function s=pf(p)
if isnan(p), s='n/a'; return; end
if p<0.001, s='< .001'; else, s=regexprep(sprintf('%.3f',p),'^0',''); end
end
