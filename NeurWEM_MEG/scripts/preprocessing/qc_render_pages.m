function files = qc_render_pages(x, art, offset, P, prefix, pages)
xh  = qc_filter(x, P.fs, 'high', P.hp);
n   = size(xh, 2);
L   = round(P.page_len * P.fs);
np  = ceil(n / L);
if nargin < 6 || isempty(pages), pages = 1:np; end
a   = art - offset;
nch = size(xh, 1);
files = {};
for p = pages(:)'
    s = (p-1)*L + 1; e = min(n, p*L);
    t = (s:e) / P.fs;
    f = figure('Visible', 'off', 'Position', [0 0 1400 1800], 'Color', 'w'); hold on
    for k = find(a(:, 2) >= s & a(:, 1) <= e)'
        patch([max(a(k, 1), s) min(a(k, 2), e) min(a(k, 2), e) max(a(k, 1), s)] / P.fs, [0 0 nch+1 nch+1], [1 .75 .75], 'EdgeColor', 'none');
    end
    plot(t, (1:nch)' - xh(:, s:e) / 2e-12, 'k', 'LineWidth', .3);
    set(gca, 'YDir', 'reverse'); ylim([0 nch+1]); xlim([s e] / P.fs);
    title(sprintf('%s  page %d  (%.0f-%.0f s)', prefix, p, (s-1)/P.fs, e/P.fs), 'Interpreter', 'none');
    fn = sprintf('%s_page%02d.png', prefix, p);
    exportgraphics(f, fn, 'Resolution', 60);
    close(f);
    files{end+1} = fn; %#ok<AGROW>
end
end
