%% Automated sensor preprocessing + ICA for NeurWEM MEG
% Prerequisite per subject: s0_prepare_data.m (writes _data_struct_raw.mat)
% and a subject_config.m entry.
% QC figures go to <deriv_root>/<subject>/qc; review them instead of the
% databrowser. To override the automatic choices after review:
%   - add channels to subject_config S.bad_channels and rerun s1
%   - pass opt.components = [...] to s2_auto_ica

clear; clc;
addpath('/Users/bai/Documents/GitHub/MEOW/NeurWEM_MEG/scripts/preprocessing');

deriv_root = '/Users/bai/Downloads/BIDS/derivatives/preprocessing';
subjects   = {'sub304'};

for s = 1:numel(subjects)
    sd = fullfile(deriv_root, subjects{s});
    s1_auto_preprocess_sensors(subjects{s}, sd, sd);
    s2_auto_ica(subjects{s}, sd);
end
