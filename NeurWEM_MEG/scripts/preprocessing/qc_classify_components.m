function [bad, T, Q] = qc_classify_components(unmixing, topolabel, data, lay, P, figprefix)

nc   = size(unmixing, 1);
nrun = numel(data.trial);
fs   = P.fs;
dec  = 4;
fsd  = fs / dec;
nfft = 4 * fs;

[~, ci] = ismember(topolabel, data.label);
psd = zeros(nfft/2 + 1, nc);
ntot = 0;
S = cell(1, nrun);
for r = 1:nrun
    x = qc_filter(data.trial{r}(ci, :), fs, 'high', P.hp);
    s = unmixing * x;
    clear x
    [p, fr] = pwelch(s', hann(nfft), nfft/2, nfft, fs);
    psd  = psd + p * size(s, 2);
    ntot = ntot + size(s, 2);
    s = qc_filter(s, fs, 'low', 40);
    S{r} = single(s(:, 1:dec:end));
    clear s
end
psd = psd / ntot;
S   = cat(2, S{:});

topo = pinv(unmixing);
[sel, li] = ismember(topolabel, lay.label);
y = nan(numel(topolabel), 1); y(sel) = lay.pos(li(sel), 2);
front = y > prctile(y, 75);

band = @(lo, hi) fr >= lo & fr <= hi;
nol  = ~(band(57, 63) | band(117, 123) | band(177, 183));
F = struct();
F.kurt    = kurtosis(double(S), 1, 2);
F.low     = sum(psd(band(1, 4), :))   ./ sum(psd(band(1, 45), :));
F.hf      = sum(psd(band(30, 140) & nol, :)) ./ sum(psd(band(1, 140) & nol, :));
k = band(20, 140) & nol;
F.slope   = zeros(nc, 1);
for c = 1:nc
    b = polyfit(log(fr(k)), log(psd(k, c)), 1); F.slope(c) = b(1);
end
F.line    = max(psd(band(59.75, 60.25), :) ./ median(psd(band(55, 65), :)), [], 1)';
F.focal   = (max(topo.^2) ./ sum(topo.^2))';
F.frontal = (sum(topo(front, :).^2) ./ sum(topo.^2))';
F.low     = F.low(:); F.hf = F.hf(:);

lagmin = round(0.4 * fsd); lagmax = round(1.5 * fsd);
F.acpk = zeros(nc, 1); F.bpm = zeros(nc, 1);
for c = 1:nc
    e = double(S(c, :)); e = e - median(e);
    e = movmean(abs(qc_filter(e, fsd, 'bandpass', [8 30])), round(0.05 * fsd));
    e = e - mean(e);
    ac = xcorr(e, lagmax, 'coeff'); ac = ac(lagmax + 1 + (lagmin:lagmax));
    [pk, ix] = max(ac);
    F.acpk(c) = pk; F.bpm(c) = 60 * fsd / (lagmin + ix - 1);
end

lbl = repmat({'brain'}, nc, 1);
lbl(F.slope > P.ic_slope)                                                       = {'muscle'};
lbl(F.low > 0.8 & F.frontal > P.ic_frontal)                                     = {'eye'};
lbl(F.kurt > P.ic_blink_kurt & F.low > P.ic_low_ratio & F.frontal > P.ic_frontal) = {'blink'};
lbl(F.acpk > P.ic_ecg_ac & F.bpm >= P.ic_bpm(1) & F.bpm <= P.ic_bpm(2))         = {'cardiac'};
lbl(F.focal > P.ic_focal)                                                       = {'channel'};
lbl(F.line > P.ic_line)                                                         = {'line'};

comp = (1:nc)';
T = table(comp, lbl, F.kurt, F.low, F.hf, F.slope, F.acpk, F.bpm, F.focal, F.frontal, F.line, ...
    'VariableNames', {'comp', 'label', 'kurt', 'low', 'hf', 'slope', 'ecg_ac', 'bpm', 'focal', 'frontal', 'line'});
bad = comp(~strcmp(lbl, 'brain'))';

fprintf('[QC] %d / %d components flagged:\n', numel(bad), nc);
for c = bad, fprintf('   %3d  %-8s kurt %5.1f low %.2f slope %5.2f ecg %.2f (%3.0f bpm) focal %.2f front %.2f\n', ...
        c, lbl{c}, F.kurt(c), F.low(c), F.slope(c), F.acpk(c), F.bpm(c), F.focal(c), F.frontal(c)); end

Q.psd = single(psd(fr <= 200, :)); Q.fr = fr(fr <= 200); Q.topo = topo; Q.topolabel = topolabel;

if nargin > 5 && ~isempty(figprefix)
    plot_sheets(Q, S, fsd, T, lay, P, figprefix);
end
end

function plot_sheets(Q, S, fsd, T, lay, P, figprefix)
nc = height(T);
[~, w0] = max(movmean(max(abs(qc_rz(double(S(T.frontal > 0.4 & T.low > 0.5, :)), 2)), [], 1), round(2*fsd)));
if isempty(w0) || w0 < 1, w0 = round(size(S, 2) / 2); end
tw = max(1, w0 - round(7.5*fsd)) + (0:round(15*fsd) - 1);
tw = tw(tw <= size(S, 2));
[sel, li] = ismember(Q.topolabel, lay.label);
px = lay.pos(li(sel), 1); py = lay.pos(li(sel), 2);
per = P.ic_page;
for pg = 1:ceil(nc / per)
    f = figure('Visible', 'off', 'Position', [0 0 1800 2000], 'Color', 'w');
    cs = (pg-1)*per + 1 : min(nc, pg*per);
    for k = 1:numel(cs)
        c = cs(k);
        bad = ~strcmp(T.label{c}, 'brain');
        col = [0 0 0]; if bad, col = [.8 0 0]; end
        r0 = (k-1);
        axes('Position', [0.01, 1 - (r0+1)/per + 0.005, 0.11, 1/per - 0.01]);
        v = Q.topo(sel, c); v = v / max(abs(v));
        ft_plot_topo(px, py, v, 'mask', lay.mask, 'outline', lay.outline, 'interplim', 'mask', 'gridscale', 60, 'clim', [-1 1]);
        colormap(gca, redblue); axis equal off
        axes('Position', [0.14, 1 - (r0+1)/per + 0.015, 0.62, 1/per - 0.03]);
        plot((tw - tw(1)) / fsd, S(c, tw), 'Color', col, 'LineWidth', .4); axis tight; box off
        set(gca, 'YTick', [], 'FontSize', 7);
        title(sprintf('IC %d  [%s]  kurt %.1f  low %.2f  slope %.2f  ecg %.2f@%.0fbpm  focal %.2f  front %.2f', ...
            c, upper(T.label{c}), T.kurt(c), T.low(c), T.slope(c), T.ecg_ac(c), T.bpm(c), T.focal(c), T.frontal(c)), ...
            'FontSize', 8, 'Color', col, 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1]);
        axes('Position', [0.80, 1 - (r0+1)/per + 0.015, 0.18, 1/per - 0.03]);
        loglog(Q.fr(2:end), Q.psd(2:end, c), 'Color', col); xlim([1 200]); box off; set(gca, 'FontSize', 7, 'YTick', []);
    end
    exportgraphics(f, sprintf('%s_ICs_p%02d.png', figprefix, pg), 'Resolution', 55);
    close(f);
end
end

function c = redblue
m = 128; r = [linspace(0, 1, m) ones(1, m)]'; b = flipud(r); g = [linspace(0, 1, m) linspace(1, 0, m)]';
c = [r g b];
end
