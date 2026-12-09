%% Init parameters and paths
% Local/interactive ICA: compute the unmixing matrix on a small-footprint
%  (highpass-filtered, artifact-masked, resampled) copy of the data, then
%  immediately review/reject components against the full-resolution data.
% Use this to sanity-check everything works before submitting ica_cluster.m
%  as a SLURM job.
clear; clc; close all;

% sub3-R2772

subject_id = 'sub1-R2538';
task_name  = 'MemForaging';

fprintf('=====================================================\n')
fprintf('Running local ICA (test) for subject %s\n', subject_id);
fprintf('=====================================================\n')

% Load FieldTrip
addpath('/Users/ricardo/Documents/MATLAB/fieldtrip')
ft_defaults;
fprintf('[INFO] FieldTrip path added.\n');

% Paths
local_path  = '/Users/ricardo/Documents/memory_foraging/meg/data/meg/';
deriv_path  = fullfile(local_path, 'BIDS', 'derivatives', 'preprocessing', subject_id);
save_prefix = [subject_id '_task-' task_name];

%% Load data and dependencies
fprintf('\n[INFO] Loading interpolated data and artifact vectors...\n');
load(fullfile(deriv_path, [save_prefix '_interpolated.mat']));  % data_interp, bad_channels
load(fullfile(deriv_path, [save_prefix '_art_vecs.mat']));      % art_vecs

load(fullfile(deriv_path, [save_prefix '_lay.mat']));  % loads variable lay

n_runs = numel(data_interp.trial);

% Only select MEG channels
meg_channel_indices = 1:157;
cfg = [];
cfg.channel = data_interp.label(meg_channel_indices);
data_interp = ft_selectdata(cfg, data_interp);
fprintf('\n[INFO] Loading complete\n');

%% Compute rank
fprintf('[INFO] Computing data rank...');
concat_data = cat(2, data_interp.trial{:});  % channels x total_time
rnk = rank(concat_data);
clear concat_data
fprintf(' Computed rank: %d\n', rnk);
save(fullfile(deriv_path, [save_prefix '_rnk.mat']), 'rnk');

%% Highpass filter and mask artifacts as NaN, per run
fprintf('\n[INFO] high-pass filtering\n')
cfg = [];
cfg.hpfilter = 'yes';
cfg.hpfreq = 1;
data_nan = ft_preprocessing(cfg, data_interp);

fprintf('\n[INFO] masking artifacts as NaNs\n')
for run = 1:n_runs
    data_nan.trial{run}(:, art_vecs{run} == 1) = NaN;
end
fprintf('\n[INFO] high-pass filtering and nan-maksing complete.\n')

%% Resample and compute ICA
fprintf('\n[INFO] Starting ICA...\n')
cfg = [];
cfg.resamplefs = 512;
data_nan = ft_resampledata(cfg, data_nan);

cfg = [];
cfg.method = 'runica';
cfg.numcomponent = rnk;
data_comp_train = ft_componentanalysis(cfg, data_nan);

unmixing = data_comp_train.unmixing;
save(fullfile(deriv_path, [save_prefix '_unmixing.mat']), 'unmixing', '-v7.3');
fprintf('[INFO] ICA compute complete.\n');

fprintf('[INFO] Clearing var(s) "data_nan" and "data_comp_train" from workspace\n')
clear data_nan data_comp_train

%% Apply unmixing to the full-resolution, non-masked data for review
fprintf('[INFO] Applying unmixing \n')
cfg = [];
cfg.unmixing = unmixing;
cfg.topolabel = data_interp.label(1:157);
data_comp = ft_componentanalysis(cfg, data_interp);

fprintf('[INFO] Applying unmixing done\n')
fprintf('[INFO] Clearing var(s) "unmixing" from workspace\n')

%% Review components across all runs
% First concatenate all runs (and their artifact vectors):
artifact_def_all = [];
for run = 1:n_runs
    art_file = fullfile(deriv_path, sprintf('%s_art_%d.mat', save_prefix, run));
    artifact_def = load(art_file).cfg_art.artfctdef.visual.artifact;
    % offset = data_comp.sampleinfo(run, 1) - 1;   % global -> local sample numbers
    % artifact_def = artifact_def - offset;
    artifact_def_all = cat(1, artifact_def_all, artifact_def);
end

% Opens one ft_databrowser window for all runs concatenated, overlaying
% each run's previously marked artifacts (from preprocess_sensors.m) for
% context.
% Note which component numbers look like eye/heart/muscle artifacts.
cfg = [];
cfg.viewmode = 'component';
cfg.continuous = 'yes';
cfg.blocksize = 20;
cfg.artfctdef.visual.artifact = artifact_def_all;
ft_databrowser(cfg, data_comp);

%% Reject bad components
bad_components = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 18, 19, 21, 22, 28, 30, 31, 37, 40, 53, 57, 83, 114, 118, 130, 132, 137, 140, 142, 144];

% sub1-R2538: bad_components = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 18, 19, 21, 22, 28, 30, 31, 37, 40, 53, 57, 83, 114, 118, 130, 132, 137, 140, 142, 144];
% sub2-R2779: bad_components = [1, 2, 3, 4, 5, 6, 9, 10, 12, 13, 14, 42, 46, 77, 112, 123, 136, 139, 150, 152];
% sub3-R2772: bad_components = [1, 2, 3, 4, 6, 7, 9, 14, 18, 42, 57, 83, 97, 119, 125, 130, 146, 147];
% sub4-R2775: bad_components = [1, 2, 3, 4, 5, 8, 15, 16, 17, 33, 44, 64, 135, 151];

fprintf('\n[INFO] rejecting components %s\n', mat2str(bad_components));

cfg = [];
cfg.component = bad_components;
data_clean = ft_rejectcomponent(cfg, data_comp, data_interp);

fprintf('\n[INFO] Clearing var(s) "unmixing", "data_interp" and "data_comp" from workspace...')
clear unmixing data_interp data_comp
fprintf('done\n')

%% Save cleaned data
fprintf('\n[INFO] Saving clean data file %s.\n', fullfile(deriv_path, [save_prefix '_clean.mat']));
save(fullfile(deriv_path, [save_prefix '_clean.mat']), 'data_clean', 'bad_components', '-v7.3');
fprintf('\n[INFO] Saving complete.\n');

clear data_clean

%% Load cleaned data
fprintf('[INFO] loading variable with clean data\n  %s\n', fullfile(deriv_path, [save_prefix '_clean.mat']))
load(fullfile(deriv_path, [save_prefix '_clean.mat']))

%% Inspect cleaned data, run by run
% previously marked artifacts are overlaid, we can remove those and/or select
% new ones.
for run = 9:10
    fprintf('\n[INFO] showing (GUI) previous artifacts for run %s\n', num2str(run))
    cfg = [];
    cfg.trials = run;
    data_clean_trial = ft_selectdata(cfg, data_clean);

    art_file = fullfile(deriv_path, sprintf('%s_art_%d.mat', save_prefix, run));
    artifact_def = load(art_file).cfg_art.artfctdef.visual.artifact;

    cfg = [];
    cfg.layout = lay;
    cfg.viewmode = 'vertical';
    cfg.artfctdef.visual.artifact = artifact_def;
    cfg.ylim = [-1e-12 1e-12];
    cfg.blocksize = 20;
    cfg.preproc.hpfilter = 'yes';
    cfg.preproc.hpfreq = 1;
    
    cfg_art_postica = ft_databrowser(cfg, data_clean_trial);
    art_file_postica = fullfile(deriv_path, sprintf('%s_art_postica_%d.mat', save_prefix, run));
    save(art_file_postica, 'cfg_art_postica', '-v7.3');

    fprintf('\n[INFO] (additional) artifacts for run %s saved (%s).\n', num2str(run), art_file_postica)
    
    clear cfg cfg_art_postica data_clean_trial artifact_def
    close all force
    drawnow
end

fprintf('\n[INFO] Local ICA + component review complete for %s.\n', save_prefix);


