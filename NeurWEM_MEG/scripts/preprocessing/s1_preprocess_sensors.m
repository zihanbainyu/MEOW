%% Init parameters and paths
clear; clc; close all;

subject_id = 'sub304';
%{
sub1-R2538
sub2-R2779
sub3-R2772
sub4-R2775
%}

task_name  = 'NeurWEM';
datatype   = 'raw';   % 'raw' | 'NR2' | 'NR6'

fprintf('Preprocessing sensors for subject %s, %s data\n', subject_id, datatype);

% add FieldTrip
fprintf('adding FieldTrip to path...\n');
addpath('/Users/bai/Documents/GitHub/MEOW/toolbox/fieldtrip');
ft_defaults;

% Paths
local_path = '/Users/bai/Documents/GitHub/MEOW/NeurWEM_MEG/data';
data_path = fullfile(local_path, [subject_id '/' datatype]);
deriv_path = fullfile(local_path, 'BIDS', 'derivatives', 'preprocessing', subject_id);
scripts_path = fullfile('/Users/bai/Documents/GitHub/MEOW/NeurWEM_MEG/scripts/preprocessing');
addpath(scripts_path);

if ~exist(deriv_path, 'dir')
    warning('Output directory does not exist yet -- creating it: %s', deriv_path);
    mkdir(deriv_path);
else
    fprintf('[INFO] Output directory already exists: %s\n', deriv_path);
end

save_prefix = [subject_id '_task-' task_name];
fprintf('[INFO] Output file prefix: %s\n', save_prefix);

S = subject_config(subject_id);

 %% --- Expected run count ---
% Comes from subject_config, not from counting .sqd files: for sub1-R2538 two
% files hold ten runs, so file count and run count are different things.
n_runs_expected = S.n_runs;
fprintf('[INFO] Expecting %d run(s) for %s data\n', n_runs_expected, datatype);

%% --- Load appended data_struct from prepare_data.m ---
data_file = fullfile(deriv_path, [save_prefix '_data_struct_' datatype '.mat']);
fprintf('[INFO] Loading %s\n', data_file);
load(data_file);  % loads data_struct

n_runs = size(data_struct.trial, 2);
assert(n_runs == n_runs_expected, ...
    ['Trial count in data_struct (%d) does not match number of %s .sqd ' ...
     'files found on disk (%d). Re-run prepare_data.m or check %s.'], ...
    n_runs, datatype, n_runs_expected, data_path);
fprintf('[INFO] Run count cross-check passed: %d runs\n', n_runs);

meg_channel_indices = 1:157;

%% CALM-denoising
noise_indices = 158:160;
fprintf('[INFO] CALM-denoising started: ')
for tt = 1 : n_runs
    fprintf('run %s...', num2str(tt))
    % apply the calm filter
    [clean, info] = calm_denoise(data_struct.trial{tt}(meg_channel_indices,:),...
        data_struct.trial{tt}(noise_indices,:), 1000, 'window', 1);
    % plot for each run: raw vs denoised
    figure; hold on;
    title(['denoising for run ', num2str(tt)]);
    plot(mean(data_struct.trial{tt}(meg_channel_indices,:)), 'DisplayName', 'raw')
    data_struct.trial{tt}(meg_channel_indices,:) = clean;
    plot(mean(data_struct.trial{tt}(meg_channel_indices,:)), 'DisplayName', 'denoised')
    legend
end
fprintf('complete\n')

fprintf('\n[INFO] running ft_selectdata\n')
cfg = [];
cfg.channel = data_struct.label(meg_channel_indices);
data_sensors = ft_selectdata(cfg, data_struct);

fprintf('\n[INFO] CALM denoising cell complete\n')

%clear data_struct

%% Create and adjust a layout
fprintf('\n[INFO] Creating a custom layout...\n')

grad = data_sensors.grad;

cfg = [];
cfg.grad = grad;
lay = ft_prepare_layout(cfg);
sel = 1:(length(lay.label)-2); % the last two are COMNT and SCALE

% scale & stretch the position of the sensors
lay.pos(sel,:) = lay.pos(sel,:) * 1.05;
lay.pos(sel,2) = lay.pos(sel,2) * 1.08 + 0.02;

% load the CTF151 helmet and mask
cfg = [];
cfg.layout = 'CTF151_helmet';
ctf151 = ft_prepare_layout(cfg);

% use the CTF151 outline and mask instead of the circle
lay.outline = ctf151.outline;
lay.mask = ctf151.mask;

% plot the custom layout
figure;
ft_plot_layout(lay, ...
    'box', 1, ...
    'fontsize', 4);

% Save subject-specific layout + grad
save(fullfile(deriv_path, [save_prefix '_lay.mat']), 'lay');
save(fullfile(deriv_path, [save_prefix '_grad.mat']), 'grad');
fprintf('\n[INFO] _lay.mat and _grad.mat saved at %s\n', deriv_path)

% Prepare neighborhood structure
cfg = [];
cfg.method = 'triangulation';
cfg.feedback = 'yes';
cfg.grad = grad;
neighbours = ft_prepare_neighbours(cfg);
fprintf('\n[INFO] neighbor preparation (ft_prepare_neighbours) complete\n')

%% Check how many trials
disp(size(data_sensors.trial));

%% ===================================================================
%  Bad-channel identification  (do this BEFORE artifact marking, so
%  dead/noisy channels don't distract from real artifacts and don't
%  get marked as artifacts themselves)
%  ===================================================================

%% Visual spot-check: page through channels 30 at a time, on one run
% 157 traces on one screen are unreadable, so page in blocks of 30. This
% opens ceil(157/30) = 6 windows in sequence (each blocks until closed).

insp_run = 1;   % run to eyeball; change and re-run to inspect another run
cfg = [];
cfg.trials = insp_run;
data_trial = ft_selectdata(cfg, data_sensors);

block = 30;   % channels per screen, for readability
n_ch = numel(data_sensors.label);

for ch_start = 1:block:n_ch
    ch_idx = ch_start:min(ch_start + block - 1, n_ch);

    cfg = [];
    cfg.channel = data_sensors.label(ch_idx);
    cfg.viewmode = 'vertical'; % Vertical view for easier inspection
    cfg.ylim = [-1e-12 1e-12]; % Set limits for magnetometers in tesla
    cfg.blocksize = 20;
    cfg.preproc.hpfilter = 'yes';
    cfg.preproc.hpfreq = 1;
    cfg.layout = lay;
    ft_databrowser(cfg, data_trial);
end

%% Summary view across ALL channels & runs
% Segment into 5 s pseudo-trials first: with only 10 whole-run trials the
% summary metric is averaged over minutes and hides partially-bad channels
% and transient artifacts. Segmenting gives per-channel variance the
% resolution to make bad channels stand out. (Review only -- the returned
% data_channel_review is a record of what got flagged, not fed forward.)
cfg = [];
cfg.length  = 6;    % length of each segment in seconds
cfg.overlap = 0;
data_seg = ft_redefinetrial(cfg, data_sensors);

cfg = [];
cfg.method = 'summary';
cfg.preproc.hpfilter = 'yes';
cfg.preproc.hpfreq = 1;
data_channel_review = ft_rejectvisual(cfg, data_seg);
clear data_seg

%% Bad channels
bad_channels = {'AG129', 'AG093', 'AG114', 'AG079'};   % fill in from the two reviews above, e.g. {'AG015','AG079'}
%?  AG034 AG088
% sub3-R2772: bad_channels = {'AG010', 'AG014', 'AG015', 'AG051', 'AG064', 'AG079', 'AG093', 'AG095', 'AG141', 'AG143'};
% sub2-R2779: bad_channels = {'AG015', 'AG079', 'AG093', 'AG129', 'AG051'};
% sub4-R2775: bad_channels = {'AG015', 'AG079', 'AG008', 'AG010', 'AG051', 'AG093'};

fprintf('\n[INFO] %d channels to remove\n  ', numel(bad_channels))
if ~isempty(bad_channels)
    for idx = 1:numel(bad_channels)
        fprintf('%s, ', bad_channels{idx})
    end
end

%% Interpolate bad channels
visualize_interpolated_data = 0;

fprintf('\n[INFO] Preparing to interpolate bad channels\n')
cfg = [];
cfg.method = 'weighted';
cfg.neighbours = neighbours;
cfg.grad = grad;
cfg.badchannel = bad_channels;
data_interp = ft_channelrepair(cfg, data_sensors);
fprintf('\n[INFO] Channel interpolation complete\n')

% Visualize interpolated data
if visualize_interpolated_data
    cfg = [];
    cfg.viewmode = 'vertical';
    cfg.ylim = [-1e-12 1e-12];
    cfg.blocksize = 40;
    cfg.preproc.hpfilter = 'yes';
    cfg.preproc.hpfreq = 1;
    cfg.layout = lay;
    ft_databrowser(cfg, data_interp);
else
    fprintf('\n[INFO] skipping plots of interpolated data...\n')
end

%% ===================================================================
%  Artifact marking  (on interpolated data -- cleaner than raw, since
%  bad channels are "repaired")
%  ===================================================================

%% Mark artifacts, run by run
% Open one ft_databrowser window per run (blocked until closed). Safe to
%  re-run this loop later to touch up marks -- existing marks for a
%  run are reloaded and pre-populated in the browser before it reopens.

set(0, 'DefaultFigureRenderer', 'painters');

artifact_run = 1; % choose the run(s) to inspect

for run = artifact_run
    fprintf('[INFO] mark (GUI) artifacts for run %s\n', num2str(run))
    art_file = fullfile(deriv_path, sprintf('%s_art_%d.mat', save_prefix, run));

    cfg = [];
    cfg.renderer = 'painters';
    cfg.trials = run;
    data_trial = ft_selectdata(cfg, data_interp);

    cfg = [];
    cfg.renderer = 'painters';
    cfg.channel = data_interp.label;
    cfg.viewmode = 'vertical'; % Vertical view for easier inspection
    cfg.ylim = [-1e-12 1e-12]; % limits for magnetometers in tesla
    cfg.blocksize = 20;
    cfg.preproc.hpfilter = 'yes';
    cfg.preproc.hpfreq = 1;
    cfg.layout = lay;

    if exist(art_file, 'file')
        fprintf('\n[INFO] file exists, loading it...\n')
        cfg.artfctdef.visual.artifact = load(art_file).cfg_art.artfctdef.visual.artifact;
    else
        cfg.artfctdef.visual.artifact = zeros(0, 2);  % no prior marks -- start fresh
    end

    cfg_art = ft_databrowser(cfg, data_trial);
    save(art_file, 'cfg_art', '-v7.3');
    fprintf('[INFO] artifacts for run %s saved (%s).\n', num2str(run), art_file)
    
    clear cfg_art data_trial cfg
    close all force
    drawnow
end

%% Build per-run artifact vectors
% ft_databrowser records artifact marks using each run's global/concatenated
%  sample numbers (per sampleinfo), but each trial's data is indexed locally
%  from 1. Subtract each run's own offset before clamping, or every run after
%  the first ends up with an all-zero artifact mask.

% was here 12/09/2026
fprintf('[INFO] Building per-run artifact vectors\n')
art_vecs = cell(1, n_runs);
total_ones = 0;
total_samples = 0;

for run = 1:n_runs
    n_sample = size(data_interp.trial{run}, 2);
    art_vec = zeros(1, n_sample);

    art_file = fullfile(deriv_path, sprintf('%s_art_%d.mat', save_prefix, run));
    artifact_def = load(art_file).cfg_art.artfctdef.visual.artifact;

    offset = data_interp.sampleinfo(run, 1) - 1;   % global -> local sample numbers
    artifact_def = artifact_def - offset;

    for a = 1:size(artifact_def, 1)
        rel_start = max(1, artifact_def(a, 1));
        rel_end   = min(n_sample, artifact_def(a, 2));
        art_vec(rel_start:rel_end) = 1;
    end

    art_vecs{run} = art_vec;
    total_ones = total_ones + sum(art_vec);
    total_samples = total_samples + n_sample;
end

perc_ones = total_ones / total_samples * 100;
fprintf('[INFO] Total percentage of artifact samples: %.2f%%\n', perc_ones);
fprintf('[INFO] Artifacts file saved at\n  %s\n', fullfile(deriv_path, [save_prefix '_art_vecs.mat']));
save(fullfile(deriv_path, [save_prefix '_art_vecs.mat']), 'art_vecs', '-v7.3');

%% Save interpolated data
% NOTE: this is NOT highpass filtered -- the hpfilter cfgs above are
% display-only (databrowser/rejectvisual). Filtering happens in the ICA
% prep step. _interpolated.mat holds the full-band, interpolated sensor data.
save(fullfile(deriv_path, [save_prefix '_interpolated.mat']), 'data_interp', 'bad_channels', '-v7.3');

fprintf('[INFO] Sensor-level preprocessing complete for %s.\n', save_prefix);
