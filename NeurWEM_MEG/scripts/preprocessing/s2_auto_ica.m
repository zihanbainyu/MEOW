function s2_auto_ica(subject_id, deriv_dir, opt)
% Automated replacement for s2_ica_local.m: ICA on the artifact-masked,
% 1 Hz high-passed, resampled data, automatic component labelling with QC
% sheets, rejection, and post-ICA artifact re-detection.
%
%   s2_auto_ica('sub304', deriv_dir)
%   opt.recompute = false   reuse an existing _unmixing.mat
%   opt.components = []     override the automatic list (e.g. after review)
%   opt.P                   qc_params overrides

if nargin < 3, opt = struct(); end
if ~isfield(opt, 'recompute'),  opt.recompute = false; end
if ~isfield(opt, 'components'), opt.components = []; end
if ~isfield(opt, 'P'),          opt.P = struct(); end
P = qc_params();
for f = fieldnames(opt.P)', P.(f{1}) = opt.P.(f{1}); end

addpath('/Users/bai/Documents/GitHub/MEOW/toolbox/fieldtrip');
ft_defaults;
set(0, 'DefaultFigureVisible', 'off');

task_name   = 'NeurWEM';
save_prefix = [subject_id '_task-' task_name];
qc_dir      = fullfile(deriv_dir, 'qc');
if ~exist(qc_dir, 'dir'), mkdir(qc_dir); end
diary(fullfile(qc_dir, [save_prefix '_qc_log.txt']));
fprintf('[QC] s2 %s  %s\n', subject_id, datestr(now));

load(fullfile(deriv_dir, [save_prefix '_lay.mat']), 'lay');
load(fullfile(deriv_dir, [save_prefix '_art_vecs.mat']), 'art_vecs');
unmix_file = fullfile(deriv_dir, [save_prefix '_unmixing.mat']);

if opt.recompute || ~exist(unmix_file, 'file')
    load(fullfile(deriv_dir, [save_prefix '_interpolated.mat']), 'data_interp', 'bad_channels');
    n_runs = numel(data_interp.trial);
    meg = 1:157;
    C = zeros(numel(meg));
    train = struct('label', {data_interp.label(meg)}, 'fsample', P.ica_fs, 'trial', {cell(1, n_runs)}, 'time', {cell(1, n_runs)});
    for r = 1:n_runs
        x  = qc_filter(data_interp.trial{r}(meg, :), P.fs, 'high', P.hp);
        C  = C + x * x';
        xr = resample(x', P.ica_fs, P.fs)';
        idx = min(numel(art_vecs{r}), round((1:size(xr, 2)) * P.fs / P.ica_fs));
        xr(:, art_vecs{r}(idx) == 1) = NaN;
        train.trial{r} = xr;
        train.time{r}  = (0:size(xr, 2)-1) / P.ica_fs;
        data_interp.trial{r} = [];
    end
    clear data_interp x xr
    ev  = sort(eig(C), 'descend');
    rnk = sum(ev > ev(1) * 1e-10);
    rnk = min(rnk, numel(meg) - numel(bad_channels));
    fprintf('[QC] rank %d (157 - %d interpolated)\n', rnk, numel(bad_channels));
    save(fullfile(deriv_dir, [save_prefix '_rnk.mat']), 'rnk');

    cfg = [];
    cfg.method = 'runica';
    cfg.numcomponent = rnk;
    comp_train = ft_componentanalysis(cfg, train);
    unmixing  = comp_train.unmixing;
    topolabel = comp_train.topolabel;
    save(unmix_file, 'unmixing', 'topolabel', '-v7.3');
    clear train comp_train
end
u = load(unmix_file);
unmixing = u.unmixing;
if isfield(u, 'topolabel'), topolabel = u.topolabel; end

load(fullfile(deriv_dir, [save_prefix '_interpolated.mat']), 'data_interp');
meg = 1:157;
cfg = []; cfg.channel = data_interp.label(meg);
data_interp = ft_selectdata(cfg, data_interp);
if ~exist('topolabel', 'var'), topolabel = data_interp.label; end
n_runs = numel(data_interp.trial);

[bad_auto, T] = qc_classify_components(unmixing, topolabel, data_interp, lay, P, fullfile(qc_dir, save_prefix));
writetable(T, fullfile(qc_dir, [save_prefix '_components.csv']));
bad_components = bad_auto;
if ~isempty(opt.components)
    bad_components = opt.components;
    fprintf('[QC] using supplied component list %s (auto was %s)\n', mat2str(bad_components), mat2str(bad_auto));
end
fprintf('[QC] rejecting components %s\n', mat2str(bad_components));

cfg = []; cfg.trials = 1; cfg.latency = [0 1];
tiny = ft_selectdata(cfg, data_interp);
cfg = []; cfg.unmixing = unmixing; cfg.topolabel = topolabel;
comp = ft_componentanalysis(cfg, tiny);
clear tiny
for r = 1:n_runs
    cfg = []; cfg.trials = r;
    d1 = ft_selectdata(cfg, data_interp);
    cfg = []; cfg.component = bad_components;
    d1 = ft_rejectcomponent(cfg, comp, d1);
    [~, ix] = ismember(data_interp.label, d1.label);
    data_interp.trial{r} = d1.trial{1}(ix, :);
    grad_clean = d1.grad;
end
data_clean = data_interp;
data_clean.grad = grad_clean;
clear data_interp d1

save(fullfile(deriv_dir, [save_prefix '_clean.mat']), 'data_clean', 'bad_components', '-v7.3');
fprintf('[QC] saved %s\n', fullfile(deriv_dir, [save_prefix '_clean.mat']));

for r = 1:n_runs
    offset = data_clean.sampleinfo(r, 1) - 1;
    [art, info] = qc_mark_artifacts(data_clean.trial{r}, offset, P);
    cfg_art_postica = [];
    cfg_art_postica.artfctdef.visual.artifact = art;
    cfg_art_postica.artfctdef.auto = rmfield(info, 'rmsmap');
    save(fullfile(deriv_dir, sprintf('%s_art_postica_%d.mat', save_prefix, r)), 'cfg_art_postica', '-v7.3');
    qc_plot_run(art, info, P, sprintf('%s run %d post-ICA', subject_id, r), fullfile(qc_dir, sprintf('%s_run%d_postica.png', save_prefix, r)));
    fprintf('[QC] post-ICA run %d: %d segments, %.1f%%\n', r, size(art, 1), 100 * info.frac);
end
fprintf('[QC] s2 done for %s\n', subject_id);
diary off
end
