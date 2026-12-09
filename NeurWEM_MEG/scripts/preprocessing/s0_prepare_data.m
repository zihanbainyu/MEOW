
%% Init parameters and paths
clear; clc; close all;

%{
sub1-R2538
sub2-R2779
sub3-R2772
sub4-R2775
%}

subject_id = 'sub5-R2324';
datatype = 'raw'; % 'raw', 'NR2', 'NR6'

fprintf('Preparing data for subject %s, date %s, %s data\n', subject_id, datatype);

% add toolboxes and packages
fprintf('[INFO] Adding scripts dir. to path (/Volumes/ra4933/projects/memory_foraging/meg/analysis/scripts/update)\n')
addpath('/Volumes/ra4933/projects/memory_foraging/meg/analysis/scripts/update');
fprintf('adding natorder to path...\n');
addpath("/Users/ricardo/Library/Application Support/MathWorks/MATLAB Add-Ons/Collections/Customizable Natural-Order Sort")
fprintf('adding FieldTrip to path...\n');
addpath('/Users/ricardo/Documents/MATLAB/fieldtrip')
ft_defaults;

% Task and data type
task_name = 'MemForaging'; % task name was Schemas
meg_data_type = 'meg';

fprintf('[INFO] Subject: %s | Task: %s\n', subject_id, task_name);

% Paths
local_path = '/Users/ricardo/Documents/memory_foraging/meg/data/meg/';
data_path = fullfile(local_path, [subject_id '/' datatype]);
deriv_path = fullfile(local_path, 'BIDS', 'derivatives', 'preprocessing', subject_id);

% Create derivatives directory if needed
if ~exist(deriv_path, 'dir')
    mkdir(deriv_path);
    fprintf('[INFO] Created output directory: %s\n', deriv_path);
else
    fprintf('[INFO] Output directory already exists: %s\n', deriv_path);
end

% Generate BIDS-compliant prefix
save_prefix = [subject_id '_task-' task_name];
fprintf('[INFO] Output file prefix: %s\n', save_prefix);

S = subject_config(subject_id);

%% --- Choose data type to load ---
% Options: 'raw', 'NR2', 'NR6'
fprintf('[INFO] Selected data type: %s\n', datatype);

% --- Find valid .sqd files based on selection
fprintf('[INFO] Searching for .sqd files in %s\n', data_path);
all_sqd_files = dir(fullfile(data_path, '*.sqd'));
all_names = {all_sqd_files.name};
fprintf('[INFO] Found %d .sqd files in %s\n', length(all_names), data_path);

switch datatype
    case 'raw'
        % Include files that do NOT contain '_NR' or 'EmptyRoom'
        include_idx = ~contains(all_names, '_NR2') & ...
                      ~contains(all_names, '_NR6') & ...
                      ~contains(all_names, 'EmptyRoom');
    case 'NR2'
        % Include files that contain '_NR' but NOT '_NR6' or 'EmptyRoom'
        include_idx = contains(all_names, '_NR2') & ...
                      ~contains(all_names, '_NR6') & ...
                      ~contains(all_names, 'EmptyRoom');
    case 'NR6'
        % Include files that contain '_NR6' and not 'EmptyRoom'
        include_idx = contains(all_names, '_NR6') & ...
                      ~contains(all_names, 'EmptyRoom');
    otherwise
        error('[ERROR] Invalid datatype: %s. Use ''raw'', ''NR2'', or ''NR_6''.', datatype);
end

valid_runs = all_sqd_files(include_idx);

if isempty(valid_runs)
    error('[ERROR] No valid .sqd files found for %s data type.', datatype);
else
    fprintf('[INFO] Found %d valid .sqd run(s) for %s data:\n', length(valid_runs), datatype);
end

% Sort files by name for consistent run order
[~, idx] = natsort({valid_runs.name});
valid_runs = valid_runs(idx);
for run_idx=1:numel(valid_runs)
    fprintf(' %s\n', valid_runs(run_idx).name)
end

%% --- Load data, one FieldTrip trial per RUN ---------------------------------
%
% -------------------------------------
% Everything downstream (s1, s2, align_and_headmodel, compute_source_2) assumes:
%
%   1. data_struct has exactly ONE trial per run, in run order.
%   2. data_struct.sampleinfo is monotonic and contiguous: run r starts at
%      sampleinfo(r,1) and the next run starts at sampleinfo(r,2)+1.
%   3. %s_raw_trig<r>.mat holds the trigger channels for run r ONLY, indexed
%      LOCALLY from sample 1.
%
% (2) and (3) are two halves of one mapping. compute_source_2.m converts a
% local trigger index into the global sample space with
%       global = local_idx + data_clean.sampleinfo(r,1) - 1
% so if either half is wrong, every epoch in the source analysis is misplaced.
%
% ONE .sqd IS NOT ALWAYS ONE RUN
% ------------------------------
% For most subjects each run was saved as its own .sqd, so file == run. For
%  sub1-R2538 the MEG recording was stopped and restarted mid-session while
%  PsychoPy kept running, giving 2 files that contain 8 and 2 runs. Note the
%  FILENAMES for that subject are misleading (they say r1-7 / r8-10); the run
%  triggers are authoritative. S.runs_per_file in subject_config.m records the
%  real split, verified with inspect_trigger_structure.m.
%
% So this loop is two nested loops: over FILES (f), and within each file over
% the RUNS it contains (k). run_g is the global run counter that both the
% output filenames and data_files{} are indexed by.

fprintf('[INFO] Beginning data loading and preprocessing...\n');

% Guard: the config must describe every file we found on disk,
% otherwise runs_per_file maps to the wrong recording.
assert(numel(S.runs_per_file) == numel(valid_runs), ...
    'runs_per_file (%d) ~= number of .sqd files found (%d)', ...
    numel(S.runs_per_file), numel(valid_runs));

data_files = {};
run_g = 0;      % global run index, 1..S.n_runs -- names the output files
cum   = 0;      % running total of samples so far, builds sampleinfo
fs    = 1000;

for f = 1:numel(valid_runs)
    rec_filepath = fullfile(valid_runs(f).folder, valid_runs(f).name);
    fprintf('[INFO] Loading file %d/%d: %s\n', f, numel(valid_runs), valid_runs(f).name);

    % Read the whole .sqd as one continuous trial, then flatten to a plain
    % [channels x time] matrix. Channel layout on this system (192 total):
    %   1:157   AG*   MEG axial gradiometers
    %   158:160 RM*   reference magnetometers
    %   161:167       trigger channels ch160..ch166 (note the 1-based offset)
    %   181           photodiode
    cfg = []; cfg.datafile = rec_filepath;
    this_data = ft_preprocessing(cfg);
    data_all  = cat(2, this_data.trial{:});

    % assert that a subject was not
    % recorded with a different channel configuration.
    assert(size(data_all,1) >= 181, 'unexpected channel count (%d)', size(data_all,1));

    % Where do this file's runs begin and end?
    if S.runs_per_file(f) == 1
        % File == run: one segment spanning everything.
        bounds = [1 size(data_all,2)];
    else
        % Multi-run file: derive the boundaries from the run trigger (ch161,
        % row 2).
        % find_run_boundaries cuts at the MIDPOINT of each inter-run
        %  break rather than trimming to the run on/offsets, so no samples are
        %  lost, segments cannot overlap, and every run keeps a wide margin --
        %  which matters because compute_source_2.m epochs up to 50 s past the
        %  first timeline trigger and must stay inside its run.
        %  It also prints out and validates each
        %  segment (duration, playback and timeline counts).
        fprintf('[INFO] splitting into %d runs:\n', S.runs_per_file(f));
        bounds = find_run_boundaries(data_all(161:167,:), fs, S.runs_per_file(f));
    end

    % Cut the FieldTrip struct itself at those same boundaries, so we keep the
    % grad/label/time bookkeeping instead of hand-building a raw struct.
    % Offset column is 0, so each new trial's time axis restarts at 0 -- same
    % as it would be for a run recorded as its own file.
    cfg_r = []; cfg_r.trl = [bounds, zeros(size(bounds,1),1)];
    split_data = ft_redefinetrial(cfg_r, this_data);

    for k = 1:size(bounds,1)
        run_g = run_g + 1;
        s1 = bounds(k,1); s2 = bounds(k,2);

        if strcmp(datatype, 'raw')
            % Per-run side files. Every slice is s1:s2, so these are indexed
            %  LOCALLY from 1 -- point (3) above, and it is what lets 
            %  compute_source_2.m add sampleinfo(r,1)-1 to recover
            %  global sample numbers.
            data_raw      = data_all(1:157,   s1:s2);
            data_ref      = data_all(158:160, s1:s2);
            data_triggers = data_all(161:167, s1:s2);   % LOCAL to this run
            data_photo    = data_all(181,     s1:s2);
            save(fullfile(deriv_path, sprintf('%s_raw_trig%d.mat',  save_prefix, run_g)), 'data_triggers', '-v7.3');
            save(fullfile(deriv_path, sprintf('%s_raw_photo%d.mat', save_prefix, run_g)), 'data_photo',    '-v7.3');
            save(fullfile(deriv_path, sprintf('%s_raw_run%d.mat',   save_prefix, run_g)), 'data_raw',      '-v7.3');
            save(fullfile(deriv_path, sprintf('%s_ref_run%d.mat',   save_prefix, run_g)), 'data_ref',      '-v7.3');
            fprintf('[INFO] saved run %d (%d samples)\n', run_g, s2-s1+1);
        end

        % Pull out this one run and keep MEG + reference channels (1:160).
        % The triggers and photodiode are dropped here because they already
        %  went to their own files (above); s1/s2 only ever need 1:160.
        cfg_s = []; cfg_s.trials = k; cfg_s.channel = this_data.label(1:160);
        run_data = ft_selectdata(cfg_s, split_data);

        % Stamp contiguous GLOBAL sample numbers -- point (2).
        % NB for a subject with a recording gap these are index bookkeeping,
        %  not wall-clock time: the samples are contiguous by construction
        %  even though real time elapsed between the two files.
        n = s2 - s1 + 1;
        run_data.sampleinfo = [cum+1, cum+n];
        cum = cum + n;

        data_files{run_g} = run_data;
    end
end

% Final guard: we produced exactly the number of runs the config promised.
assert(run_g == S.n_runs, 'produced %d runs, config expects %d', run_g, S.n_runs);

%%
% --- Append all runs into a single master data_struct ---
fprintf('[INFO] Appending all runs into master data_struct...\n');
data_struct = ft_appenddata([], data_files{:});

% ft_appenddata does not reliably carry sampleinfo through when the trials
%  came from ft_redefinetrial rather than from separate files, and it will
%  drop or renumber it. Reassert our own numbering, because point (2) is  
%  what every downstream index mapping depends on.
data_struct.sampleinfo = cell2mat(cellfun(@(d) d.sampleinfo, data_files(:), 'UniformOutput', false));

% --- Save the concatenated master data_struct ---
save(fullfile(deriv_path, [save_prefix '_data_struct_' datatype '.mat']), 'data_struct', '-v7.3');
fprintf('[INFO] Finished saving all runs as %s>>.\n', [save_prefix '_data_struct_' datatype '.mat']);
