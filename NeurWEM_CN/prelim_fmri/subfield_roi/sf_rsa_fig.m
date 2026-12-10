function sf_rsa_fig()
dir='/private/tmp/claude-501/s/609253845773/scratchpad/sffig';
T=readtable(fullfile(dir,'rsa_subfield_a1b1.csv'));
T=T(T.subj~=111,:);
subs=unique(T.subj);
rois ={'DGCA3','CA1','SUB','ERC','PRC','PHC'};
names={'DG/CA3','CA1','Subiculum','Entorhinal','Perirhinal','Parahippocampal'};
ink=[38 38 47]/255;
corF=[142 124 195]/255; corD=[95 78 150]/255;   % correct = purple (compared pairs)
incF=[0.80 0.80 0.82]; incD=[0.5 0.5 0.52];      % incorrect = grey
f=figure('Color','w','Units','pixels','Position',[40 40 1000 640]);
mL=0.085; mR=0.012; mT=0.03; mB=0.065; cg=0.028; rg=0.085;
wB=(1-mL-mR-2*cg)/3; hB=(1-mT-mB-rg)/2;
for i=1:numel(rois)
    row=ceil(i/3); col=mod(i-1,3)+1;
    bx=mL+(col-1)*(wB+cg); by=mB+(2-row)*(hB+rg);
    cvec=[]; ivec=[];
    for s=subs'
        cvec(end+1)=mean(T.sim(T.subj==s & strcmp(T.roi,rois{i}) & T.correct==1),'omitnan');
        ivec(end+1)=mean(T.sim(T.subj==s & strcmp(T.roi,rois{i}) & T.correct==0),'omitnan');
    end
    cvec=cvec(:); ivec=ivec(:);
    allv=[cvec;ivec]; allv=allv(isfinite(allv));
    yl=[min(allv) max(allv)]; pad=0.16*range(yl); if pad==0,pad=0.05;end
    ylim_=[yl(1)-pad yl(2)+pad];
    ax=axes('Parent',f,'Units','normalized','Position',[bx by wB hB]); hold(ax,'on');
    drawbar(ax,1,cvec,corF,corD); drawbar(ax,2,ivec,incF,incD);
    set(ax,'XLim',[0.45 2.55],'YLim',ylim_,'XTick',[1 2],'XTickLabel',{'correct','incorrect'},...
        'FontName','Helvetica','FontSize',12.5,'XColor',ink,'YColor',ink,'TickDir','out','Box','off','LineWidth',0.9);
    text(ax,0.47,ylim_(2),names{i},'FontName','Helvetica','FontSize',15,'Color',ink,...
        'HorizontalAlignment','left','VerticalAlignment','top');
    if col==1, ylabel(ax,'A1-B1 similarity (z)','FontName','Helvetica','FontSize',12.5,'Color',ink); end
end
set(findall(f,'-property','FontName'),'FontName','Helvetica');
exportgraphics(f,fullfile(dir,'subfield_a1b1_sep_n3.pdf'),'ContentType','vector');
exportgraphics(f,fullfile(dir,'_rsaprev.png'),'Resolution',150);
fprintf('done\n');
end

function drawbar(ax,x,v,fillc,dotc)
v=v(~isnan(v)); if isempty(v), return; end
m=mean(v); bw=0.42;
plot(ax,x+[-bw bw],[m m],'-','Color',dotc,'LineWidth',2.4);
jit=(rand(numel(v),1)-0.5)*0.16;
scatter(ax,x+jit,v,46,fillc,'filled','MarkerEdgeColor','w','LineWidth',0.5);
end
