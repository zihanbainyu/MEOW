function behav_11x()
cd('/Users/bai/Documents/GitHub/MEOW/NeurWEM_CN');
min_rt=0.150;
for subj=[111 112]
    f=fullfile('data',sprintf('sub%03d',subj),sprintf('sub%03d_concat.mat',subj));
    L=load(f,'final_data_output'); fdo=L.final_data_output;
    m=nback_metrics(fdo,min_rt); q=qc_metrics(fdo);
    fprintf('\n===== sub%03d =====\n',subj);
    fprintf('1-back acc   same=%.2f  similar=%.2f  new=%.2f\n',m.one_acc);
    fprintf('2-back acc   AB(lure)=%.2f  AA(target)=%.2f  AN(foil)=%.2f\n',m.goal_acc);
    fprintf('DI (p(sim|lure)-p(sim|new))   compared=%+.3f  novel=%+.3f   [cmp-nov=%+.3f]\n',m.ldi(1),m.ldi(2),m.ldi(1)-m.ldi(2));
    fprintf('d'' (same detection)           compared=%+.3f  novel=%+.3f\n',m.dpr(1),m.dpr(2));
    fprintf('RT lure(AB) correct  compared=%.3f  novel=%.3f s\n',m.rt_lure);
    if isfield(fdo,'results_mst') && istable(fdo.results_mst) && height(fdo.results_mst)>0
        mm=mst_metrics(fdo,min_rt);
        fprintf('post-MST   LDI=%+.3f  recognition=%+.3f  d''(old)=%+.3f   [hit=%.2f lure=%.2f CR=%.2f]\n',mm.ldi,mm.rec,mm.dpr,mm.rate);
    else
        fprintf('post-MST   (none)\n');
    end
    fprintf('QC   miss%%(req)=%.0f%%  NA%%(all)=%.0f%%  maxNArun=%d\n',100*q.miss_req,100*q.na_all,q.maxrun);
end
end

% ---- exact copies from S_group_mstback.m ----
function m = nback_metrics(fdo, min_rt)
    r1 = recode(fdo.results_1_back_all);
    r2 = recode(fdo.results_2_back_all);
    i_sam = r1.condition=="repeat"   & strcmp(r1.corr_resp,'1');
    i_sim = r1.condition=="compared" & r1.identity=="B";
    i_new = (r1.condition=="compared" & r1.identity=="A") | ...
            (r1.condition=="repeat"   & strcmp(r1.corr_resp,'none'));
    m.one_acc = [pmean(r1.correct,i_sam), pmean(r1.correct,i_sim), pmean(r1.correct,i_new)];
    v1 = r1.rt > min_rt;
    m.one_rt = [median(r1.rt(i_sam & r1.correct & v1),'omitnan'), ...
                median(r1.rt(i_sim & r1.correct & v1),'omitnan')];
    real2 = ~contains(r2.goal, "JUNK");
    pan = false(height(r2),1);
    for i = 1:height(r2)-2
        if strcmp(r2.goal(i),'A-N') && r2.block(i+2)==r2.block(i), pan(i+2)=true; end
    end
    aa = real2 & strcmp(r2.goal,'A-A') & strcmp(r2.corr_resp,'1');
    ab = real2 & strcmp(r2.goal,'A-B') & strcmp(r2.corr_resp,'2');
    an = real2 & pan & strcmp(r2.corr_resp,'none');
    m.goal_acc = [pmean(r2.correct,ab), pmean(r2.correct,aa), pmean(r2.correct,an)];
    v2 = r2.rt > min_rt; conds = {'compared','novel'};
    for c = 1:2
        cm = strcmp(r2.condition, conds{c});
        m.ldi(c) = pkey(r2,ab&cm,'2') - pkey(r2,an&cm,'2');
        nh = sum(aa&cm); nf = sum(an&cm);
        m.dpr(c) = zc(pkey(r2,aa&cm,'1'),nh) - zc(pkey(r2,an&cm,'1'),nf);
        m.rt_lure(c) = median(r2.rt(ab&cm & r2.correct & v2),'omitnan');
        m.rt_targ(c) = median(r2.rt(aa&cm & r2.correct & v2),'omitnan');
    end
end
function m = mst_metrics(fdo, min_rt)
    T = fdo.results_mst; T.resp_key = cellstr(T.resp_key);
    T.resp_key(strcmp(T.resp_key, 'NA')) = {'none'};
    T.correct  = strcmp(cellstr(T.corr_resp), T.resp_key);
    tt = string(T.trial_type); old = tt=="old"; lure = tt=="lure"; new = tt=="new";
    m.ldi = pkey(T,lure,'2') - pkey(T,new,'2');
    m.rec = pkey(T,old,'1')  - pkey(T,new,'1');
    nh = sum(old); nf = sum(new);
    m.dpr = zc(pkey(T,old,'1'),nh) - zc(pkey(T,new,'1'),nf);
    m.rate = [pkey(T,old,'1'), pkey(T,lure,'2'), pkey(T,new,'none')];
end
function T = recode(T)
    T.resp_key = cellstr(T.resp_key); T.resp_key(strcmp(T.resp_key,'NA')) = {'none'};
    T.correct  = strcmp(cellstr(T.corr_resp), T.resp_key);
end
function q = qc_metrics(fdo)
    tabs = {fdo.results_1_back_all, fdo.results_2_back_all};
    if isfield(fdo,'results_mst'), tabs{end+1} = fdo.results_mst; end
    nreq=0; nmiss=0; nall=0; nna=0; mrun=0;
    for k = 1:numel(tabs)
        T = tabs{k}; rk = string(T.resp_key); rk(rk=="NA") = "none"; cr = string(T.corr_resp);
        req = cr=="1" | cr=="2"; na = rk=="none";
        nreq=nreq+sum(req); nmiss=nmiss+sum(req & na);
        nall=nall+numel(na); nna=nna+sum(na); mrun=max(mrun,longest_run(na));
    end
    q.miss_req=nmiss/max(nreq,1); q.na_all=nna/max(nall,1); q.maxrun=mrun;
end
function r = longest_run(x), r=0; c=0; for i=1:numel(x), if x(i), c=c+1; r=max(r,c); else c=0; end, end, end
function p = pmean(correct, mask), if sum(mask)==0, p=NaN; else, p=mean(correct(mask)); end, end
function p = pkey(T, mask, key), if sum(mask)==0, p=NaN; else, p=mean(strcmp(T.resp_key(mask), key)); end, end
function z = zc(p, n), if isnan(p)||n==0, z=NaN; return; end, z=norminv(max(1/(2*n), min(1-1/(2*n), p))); end
