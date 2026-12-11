function qc_plot_run(art, info, P, ttl, figfile, art_ref)
if nargin < 6, art_ref = []; end
off = info.offset;
T   = info.nsample / P.fs;

f = figure('Visible', 'off', 'Position', [0 0 2000 1100], 'Color', 'w');
ax(1) = subplot(5, 1, [1 2]);
imagesc([0 T], [1 size(info.rmsmap, 1)], info.rmsmap, [-2 4]); colormap(ax(1), magma_like);
ylabel('channel'); title(ttl, 'Interpreter', 'none'); box off

ax(2) = subplot(5, 1, 3); hold on
plot(info.t, info.muscle, 'Color', [.75 .1 .1], 'LineWidth', .5);
yline(P.muscle_z, ':'); ylabel('muscle z'); box off

ax(3) = subplot(5, 1, 4); hold on
plot(info.t, info.lowfreq, 'Color', [.1 .5 .1], 'LineWidth', .5);
plot(info.t, info.jump / P.jump_z * P.lowfreq_z, 'Color', [.2 .2 .2], 'LineWidth', .5);
yline(P.lowfreq_z, ':'); ylabel('1-7 Hz z / jump'); box off

ax(4) = subplot(5, 1, 5); hold on
bars(art - off, P.fs, 1, [.8 0 0]);
if ~isempty(art_ref), bars(art_ref - off, P.fs, 0, [0 .6 .7]); end
set(gca, 'YTick', [0.4 1.4], 'YTickLabel', {'manual', 'auto'}); ylim([-0.1 2]);
xlabel('time (s)'); box off
linkaxes(ax, 'x'); xlim(ax(1), [0 T]);
for k = 2:3
    axes(ax(k)); yl = ylim; %#ok<LAXES>
    for e = 1:size(art, 1)
        patch((art(e, [1 2 2 1]) - off) / P.fs, yl([1 1 2 2]), [1 .6 .6], 'EdgeColor', 'none', 'FaceAlpha', .3);
    end
end
annotation(f, 'textbox', [.75 .01 .24 .03], 'String', sprintf('auto rejected: %.1f%%  (%d segments)', 100*info.frac, size(art, 1)), 'EdgeColor', 'none', 'HorizontalAlignment', 'right');
exportgraphics(f, figfile, 'Resolution', 80);
close(f);
end

function bars(a, fs, y, col)
for e = 1:size(a, 1)
    patch(a(e, [1 2 2 1]) / fs, [y y y+.8 y+.8], col, 'EdgeColor', 'none');
end
end

function c = magma_like
c = interp1([0 .25 .5 .75 1], [0 0 .02; .3 .07 .45; .72 .21 .47; .98 .5 .35; .99 .99 .75], linspace(0, 1, 256));
end
