function [bad, R] = qc_bad_channels(data, neighbours, lay, P, figfile)

lab  = data.label(:);
nch  = numel(lab);
nrun = numel(data.trial);

nbidx = cell(nch, 1);
for c = 1:nch
    k = find(strcmp({neighbours.label}, lab{c}));
    if ~isempty(k), nbidx{c} = find(ismember(lab, neighbours(k).neighblabel)); end
end

names = {'logvar', 'loghf', 'nbcorr', 'segfrac', 'jump'};
M   = nan(nch, numel(names), nrun);
seg = round(P.seg_len * P.fs);

for r = 1:nrun
    x  = qc_filter(data.trial{r}, P.fs, 'high', P.hp);
    ns = floor(size(x, 2) / seg);
    v  = squeeze(log(var(reshape(x(:, 1:ns*seg), nch, seg, ns), 0, 2)));
    C  = corr(x(:, 1:P.corr_decim:end)');
    nc = zeros(nch, 1);
    for c = 1:nch, nc(c) = median(abs(C(c, nbidx{c}))); end
    d  = abs(diff(x, 1, 2));
    jm = log(max(d, [], 2) ./ median(d, 2));
    clear d C
    h  = qc_filter(x, P.fs, 'bandpass', P.hf_band);
    hv = squeeze(log(var(reshape(h(:, 1:ns*seg), nch, seg, ns), 0, 2)));
    clear h x
    sf = mean(abs(qc_rz(v, 1)) > P.seg_z, 2);
    M(:, :, r) = [median(v, 2) median(hv, 2) nc sf jm];
end

Z = nan(size(M));
for r = 1:nrun
    Z(:, 1, r) = qc_rz(M(:, 1, r));
    Z(:, 2, r) = qc_rz(M(:, 2, r));
    Z(:, 3, r) = -qc_rz(M(:, 3, r));
    Z(:, 4, r) = M(:, 4, r);
    Z(:, 5, r) = qc_rz(M(:, 5, r));
end

need = ceil(P.run_frac * nrun);
crit = { ...
    'flat',      squeeze(Z(:, 1, :)) < P.flat_z,   1; ...
    'highvar',   squeeze(Z(:, 1, :)) > P.var_z,    need; ...
    'hfnoise',   squeeze(Z(:, 2, :)) > P.hf_z,     need; ...
    'decorr',    squeeze(Z(:, 3, :)) > P.nbcorr_z, need; ...
    'unstable',  squeeze(Z(:, 4, :)) > P.seg_frac, need};

flag   = false(nch, 1);
reason = repmat({''}, nch, 1);
for k = 1:size(crit, 1)
    hit = crit{k, 2};
    sel = sum(hit, 2) >= crit{k, 3};
    for c = find(sel)'
        reason{c} = strtrim(sprintf('%s %s(runs %s)', reason{c}, crit{k, 1}, mat2str(find(hit(c, :)))));
    end
    flag = flag | sel;
end

bad = lab(flag)';
R.label   = lab;
R.metrics = names;
R.M       = M;
R.Z       = Z;
R.flag    = flag;
R.reason  = reason;

fprintf('[QC] bad channels (%d):\n', sum(flag));
for c = find(flag)', fprintf('   %s  %s\n', lab{c}, reason{c}); end

if nargin > 4 && ~isempty(figfile)
    plot_report(R, lay, P, figfile);
end
end

function plot_report(R, lay, P, figfile)
f = figure('Visible', 'off', 'Position', [0 0 1800 1000], 'Color', 'w');
ttl = {'log var (z)', 'log 110-140 Hz (z)', 'neighbour decorrelation (z)', 'fraction outlier segments'};
clim = {[-8 8], [-6 6], [-6 6], [0 0.5]};
nrun = size(R.Z, 3);
for k = 1:4
    ax = subplot(1, 5, k);
    imagesc(squeeze(R.Z(:, k, :)), clim{k});
    colormap(ax, parula); colorbar;
    title(ttl{k}); xlabel('run'); set(ax, 'XTick', 1:nrun, 'YTick', find(R.flag), 'YTickLabel', R.label(R.flag), 'FontSize', 7);
    box off
end
ax = subplot(1, 5, 5); hold on
[sel, li] = ismember(R.label, lay.label);
ft_plot_layout(lay, 'box', 'no', 'label', 'no', 'point', 'no');
plot(lay.pos(li(sel), 1), lay.pos(li(sel), 2), '.', 'Color', [.6 .6 .6], 'MarkerSize', 8);
b = find(R.flag & sel);
plot(lay.pos(li(b), 1), lay.pos(li(b), 2), 'o', 'Color', [.8 0 0], 'MarkerSize', 7, 'LineWidth', 1.5);
text(lay.pos(li(b), 1) + 0.02, lay.pos(li(b), 2), R.label(b), 'FontSize', 7, 'Color', [.8 0 0]);
axis(ax, 'equal', 'off'); title('flagged');
exportgraphics(f, figfile, 'Resolution', 90);
close(f);
end
