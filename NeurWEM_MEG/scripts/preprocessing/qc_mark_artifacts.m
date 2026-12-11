function [art, info] = qc_mark_artifacts(x, offset, P)

fs = P.fs;
n  = size(x, 2);
w  = round(P.win * fs);
nw = floor(n / w);
sm = max(1, round(P.smooth / P.win));

xh = qc_filter(x, fs, 'high', P.hp);

xn = xh;
for f0 = P.line_freq * (1:floor(P.muscle_band(2) / P.line_freq))
    xn = qc_filter(xn, fs, 'stop', [f0-1 f0+1], 2);
end
H = winscore(qc_filter(xn, fs, 'bandpass', P.muscle_band), w, nw);
clear xn
L = winscore(qc_filter(xh, fs, 'bandpass', P.lowfreq_band), w, nw);
w4  = 5 * w; nw4 = floor(n / w4);
rmap = qc_rz(log(squeeze(sqrt(mean(reshape(xh(:, 1:nw4*w4).^2, size(xh, 1), w4, nw4), 2)))), 2);

d = abs(diff(xh, 1, 2));
d = qc_rz(d, 2);
J = prctile(d, 95, 1);
clear d
J = [J 0];
J = max(reshape(J(1:nw*w), w, nw), [], 1)';

Hs = qc_rz(movmean(H, sm));
Ls = qc_rz(movmean(L, sm));
Jz = qc_rz(J);

hit = [Hs > P.muscle_z, Ls > P.lowfreq_z, Jz > P.jump_z];
m   = any(hit, 2);

ev = mask2ev(m);
if ~isempty(ev)
    gap  = round(P.merge_gap / P.win);
    keep = [true; ev(2:end, 1) - ev(1:end-1, 2) - 1 >= gap];
    grp  = cumsum(keep);
    ev   = [accumarray(grp, ev(:, 1), [], @min), accumarray(grp, ev(:, 2), [], @max)];
end

pad = round(P.pad * fs);
art = zeros(size(ev, 1), 2);
typ = cell(size(ev, 1), 1);
tn  = {'muscle', 'lowfreq', 'jump'};
for e = 1:size(ev, 1)
    art(e, 1) = max(1, (ev(e, 1) - 1) * w + 1 - pad);
    art(e, 2) = min(n, ev(e, 2) * w + pad);
    typ{e}    = strjoin(tn(any(hit(ev(e, 1):ev(e, 2), :), 1)), '+');
end
if ~isempty(art)
    keep = [true; art(2:end, 1) > art(1:end-1, 2)];
    grp  = cumsum(keep);
    typ  = accumarray(grp, (1:numel(typ))', [], @(i) {strjoin(unique(typ(i)), '+')});
    art  = [accumarray(grp, art(:, 1), [], @min), accumarray(grp, art(:, 2), [], @max)];
end

art = art + offset;

info.t        = ((1:nw)' - 0.5) * P.win;
info.muscle   = Hs;
info.lowfreq  = Ls;
info.jump     = Jz;
info.type     = typ;
info.rmsmap   = single(rmap);
info.rms_win  = w4 / fs;
info.frac     = sum(diff(art, 1, 2) + 1) / n;
info.params   = P;
info.offset   = offset;
info.nsample  = n;
end

function s = winscore(y, w, nw)
r  = squeeze(sqrt(mean(reshape(y(:, 1:nw*w).^2, size(y, 1), w, nw), 2)));
r  = log(r);
s  = mean(qc_rz(r, 2), 1)';
end

function ev = mask2ev(m)
m  = m(:);
d  = diff([0; m; 0]);
ev = [find(d == 1), find(d == -1) - 1];
end
