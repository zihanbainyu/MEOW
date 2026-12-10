function sf_fig()
dir='/private/tmp/claude-501/s/609253845773/scratchpad/sffig';
T=readtable(fullfile(dir,'subfield_cells.csv'));
T=T(T.sub~=111,:);
rois ={'DGCA3','CA1','SUB','ERC','PRC','PHC'};
names={'DG/CA3','CA1','Subiculum','Entorhinal','Perirhinal','Parahippocampal'};
ink=[38 38 47]/255;
cmpF=[142 124 195]/255; cmpD=[95 78 150]/255;   % compared = purple
novF=[106 154 91]/255;  novD=[70 110 60]/255;    % novel = green
f=figure('Color','w','Units','pixels','Position',[40 40 1000 640]);
mL=0.075; mR=0.012; mT=0.055; mB=0.065; cg=0.028; rg=0.085;
wB=(1-mL-mR-2*cg)/3; hB=(1-mT-mB-rg)/2;
for i=1:numel(rois)
    row=ceil(i/3); col=mod(i-1,3)+1;
    bx=mL+(col-1)*(wB+cg); by=mB+(2-row)*(hB+rg);
    d=T(strcmp(T.roi,rois{i}),:);
    ch=d.sim_cmp_hit; cm=d.sim_cmp_miss; nh=d.sim_nov_hit; nm=d.sim_nov_miss;
    allv=[ch;cm;nh;nm]; allv=allv(~isnan(allv));
    yl=[min([allv;0]) max([allv;0])]; pad=0.14*range(yl); if pad==0,pad=0.1;end
    ylim_=[yl(1)-pad yl(2)+pad];
    ax=axes('Parent',f,'Units','normalized','Position',[bx by wB hB]); hold(ax,'on');
    drawbar(ax,0.80,ch,cmpF,cmpD); drawbar(ax,1.20,nh,novF,novD);
    drawbar(ax,1.80,cm,cmpF,cmpD); drawbar(ax,2.20,nm,novF,novD);
    plot(ax,[0.4 2.6],[0 0],'-','Color',[.7 .7 .72],'LineWidth',0.6);
    set(ax,'XLim',[0.45 2.55],'YLim',ylim_,'XTick',[1 2],'XTickLabel',{'correct','incorrect'},...
        'FontName','Helvetica','FontSize',12.5,'XColor',ink,'YColor',ink,'TickDir','out','Box','off','LineWidth',0.9);
    text(ax,0.47,ylim_(2),names{i},'FontName','Helvetica','FontSize',15,'Color',ink,...
        'HorizontalAlignment','left','VerticalAlignment','top');
    if col==1, ylabel(ax,'\beta','FontName','Helvetica','FontSize',13,'Color',ink,'Rotation',0,...
        'HorizontalAlignment','right','VerticalAlignment','middle'); end
end
annotation('textbox',[mL 0.962 0.3 0.035],'String','compared','Color',cmpF,'EdgeColor','none',...
    'FontName','Helvetica','FontSize',13,'FontWeight','bold','VerticalAlignment','middle');
annotation('textbox',[mL+0.085 0.962 0.3 0.035],'String','novel','Color',novF,'EdgeColor','none',...
    'FontName','Helvetica','FontSize',13,'FontWeight','bold','VerticalAlignment','middle');
set(findall(f,'-property','FontName'),'FontName','Helvetica');
exportgraphics(f,fullfile(dir,'subfield_2x2_n3.pdf'),'ContentType','vector');
exportgraphics(f,fullfile(dir,'_sfprev.png'),'Resolution',150);
fprintf('done\n');
end

function drawbar(ax,x,v,fillc,dotc)
v=v(~isnan(v)); if isempty(v), return; end
m=mean(v); bw=0.34;
rectangle(ax,'Position',[x-bw/2 min(m,0) bw max(abs(m),eps)],'FaceColor',fillc,'EdgeColor',fillc*0.7,'LineWidth',0.8);
jit=(rand(numel(v),1)-0.5)*0.14;
scatter(ax,x+jit,v,42,dotc,'filled','MarkerEdgeColor','w','LineWidth',0.5);
end
