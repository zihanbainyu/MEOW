function s1_auto_preprocess_sensors(subject_id, in_dir, out_dir, opt)
% Automated replacement for the manual parts of s1_preprocess_sensors.m.
% Writes the same files (_lay, _grad, _art_<run>, _art_vecs, _interpolated)
% plus QC figures in <out_dir>/qc.
%
%   s1_auto_preprocess_sensors('sub304', in_dir, out_dir)
%   opt.overwrite_art = false  keep existing _art_<run>.mat (auto marks go to _art_auto_<run>.mat)
%   opt.pages         = false  also render 20-s databrowser-style pages for review
%   opt.use_config    = true   add subject_config bad_channels to the auto list
%   opt.P             = struct of qc_params overrides

if nargin < 3 || isempty(out_dir), out_dir = in_dir; end
if nargin < 4, opt = struct(); end
opt = defaults(opt, struct('overwrite_art', false, 'pages', false, 'use_config', true, 'P', struct()));
P = qc_params();
for f = fieldnames(opt.P)', P.(f{1}) = opt.P.(f{1}); end

addpath('/Users/bai/Documents/GitHub/MEOW/toolbox/fieldtrip');
ft_defaults;
set(0, 'DefaultFigureVisible', 'off');

task_name   = 'NeurWEM';
save_prefix = [subject_id '_task-' task_name];
qc_dir      = fullfile(out_dir, 'qc');
if ~exist(qc_dir, 'dir'), mkdir(qc_dir); end
logf = fullfile(qc_dir, [save_prefix '_qc_log.txt']);
diary(logf);
fprintf('[QC] %s  %s\n  in : %s\n  out: %s\n', subject_id, datestr(now), in_dir, out_dir);

load(fullfile(in_dir, [save_prefix '_data_struct_raw.mat']), 'data_struct');
n_runs = numel(data_struct.trial);
try
    S = subject_config(subject_id);
    assert(S.n_runs == n_runs, 'run count %d ~= config %d', n_runs, S.n_runs);
catch err
    S = struct('bad_channels', {{}});
    fprintf('[QC] subject_config: %s\n', err.message);
end

meg = 1:157; refc = 158:160;
for r = 1:n_runs
    fprintf('[QC] CALM run %d\n', r);
    data_struct.trial{r} = calm_denoise(data_struct.trial{r}(meg, :), data_struct.trial{r}(refc, :), P.fs, 'window', P.calm_window);
end
data_struct.label = data_struct.label(meg);
if isfield(data_struct, 'hdr'), data_struct = rmfield(data_struct, 'hdr'); end

grad = data_struct.grad;
cfg = []; cfg.grad = grad;
lay = ft_prepare_layout(cfg);
sel = 1:(length(lay.label)-2);
lay.pos(sel, :) = lay.pos(sel, :) * 1.05;
lay.pos(sel, 2) = lay.pos(sel, 2) * 1.08 + 0.02;
cfg = []; cfg.layout = 'CTF151_helmet';
ctf151 = ft_prepare_layout(cfg);
lay.outline = ctf151.outline;
lay.mask    = ctf151.mask;
save(fullfile(out_dir, [save_prefix '_lay.mat']), 'lay');
save(fullfile(out_dir, [save_prefix '_grad.mat']), 'grad');

cfg = []; cfg.method = 'triangulation'; cfg.grad = grad; cfg.feedback = 'no';
neighbours = ft_prepare_neighbours(cfg);

[bad_auto, qc_channels] = qc_bad_channels(data_struct, neighbours, lay, P, fullfile(qc_dir, [save_prefix '_badchannels.png']));
bad_channels = bad_auto;
if opt.use_config && ~isempty(S.bad_channels)
    extra = setdiff(S.bad_channels, bad_auto);
    if ~isempty(extra), fprintf('[QC] adding from subject_config: %s\n', strjoin(extra, ', ')); end
    missed = setdiff(bad_auto, S.bad_channels);
    if ~isempty(missed), fprintf('[QC] auto-only (not in subject_config): %s\n', strjoin(missed, ', ')); end
    bad_channels = union(bad_auto, S.bad_channels, 'stable');
end
bad_channels = bad_channels(:)';
fprintf('[QC] interpolating %d channels: %s\n', numel(bad_channels), strjoin(bad_channels, ', '));

for r = 1:n_runs
    cfg = []; cfg.trials = r;
    d1 = ft_selectdata(cfg, data_struct);
    cfg = []; cfg.method = 'weighted'; cfg.neighbours = neighbours; cfg.grad = grad; cfg.badchannel = bad_channels;
    d1 = ft_channelrepair(cfg, d1);
    [~, ix] = ismember(data_struct.label, d1.label);
    data_struct.trial{r} = d1.trial{1}(ix, :);
end
clear d1
data_interp = data_struct;
clear data_struct

art_vecs = cell(1, n_runs);
summary  = zeros(n_runs, 2);
for r = 1:n_runs
    offset = data_interp.sampleinfo(r, 1) - 1;
    [art, info] = qc_mark_artifacts(data_interp.trial{r}, offset, P);
    cfg_art = [];
    cfg_art.artfctdef.visual.artifact = art;
    cfg_art.artfctdef.auto = rmfield(info, 'rmsmap');

    art_file  = fullfile(out_dir, sprintf('%s_art_%d.mat', save_prefix, r));
    ref_file  = fullfile(in_dir,  sprintf('%s_art_%d.mat', save_prefix, r));
    art_ref = [];
    if exist(ref_file, 'file')
        ref = load(ref_file);
        if ~isfield(ref.cfg_art.artfctdef, 'auto'), art_ref = ref.cfg_art.artfctdef.visual.artifact; end
    end
    if exist(art_file, 'file') && ~opt.overwrite_art
        prev = load(art_file);
        if isfield(prev.cfg_art.artfctdef, 'auto')
            save(art_file, 'cfg_art', '-v7.3');
        else
            save(fullfile(out_dir, sprintf('%s_art_auto_%d.mat', save_prefix, r)), 'cfg_art', '-v7.3');
            fprintf('[QC] run %d: keeping existing manual %s\n', r, art_file);
            cfg_art = prev.cfg_art;
        end
    else
        save(art_file, 'cfg_art', '-v7.3');
    end

    used = cfg_art.artfctdef.visual.artifact - offset;
    n = size(data_interp.trial{r}, 2);
    v = zeros(1, n);
    for a = 1:size(used, 1), v(max(1, used(a, 1)):min(n, used(a, 2))) = 1; end
    art_vecs{r} = v;
    summary(r, :) = [size(art, 1), 100 * info.frac];
    fprintf('[QC] run %d: %d auto segments, %.1f%% (%s)\n', r, size(art, 1), 100 * info.frac, strjoin(unique(info.type), ', '));

    qc_plot_run(art, info, P, sprintf('%s run %d', subject_id, r), fullfile(qc_dir, sprintf('%s_run%d_artifacts.png', save_prefix, r)), art_ref);
    if opt.pages
        qc_render_pages(data_interp.trial{r}, art, offset, P, fullfile(qc_dir, sprintf('%s_run%d', save_prefix, r)));
    end
end

fprintf('[QC] total rejected: %.2f%%\n', 100 * sum(cellfun(@sum, art_vecs)) / sum(cellfun(@numel, art_vecs)));
save(fullfile(out_dir, [save_prefix '_art_vecs.mat']), 'art_vecs', '-v7.3');
save(fullfile(out_dir, [save_prefix '_qc_s1.mat']), 'qc_channels', 'bad_auto', 'bad_channels', 'summary', 'P');
save(fullfile(out_dir, [save_prefix '_interpolated.mat']), 'data_interp', 'bad_channels', '-v7.3');
fprintf('[QC] s1 done for %s\n', subject_id);
diary off
end

function o = defaults(o, d)
for f = fieldnames(d)'
    if ~isfield(o, f{1}), o.(f{1}) = d.(f{1}); end
end
end
