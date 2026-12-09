function S = subject_config(subject_id)
%SUBJECT_CONFIG  Single source of truth for per-subject parameters.
%
%   S = subject_config('sub2-R2779')
%
%   Every s*/compute_* script calls this instead of carrying hardcoded
%   values with the other subjects' variants commented out underneath.

switch subject_id

    case 'sub304'
        S.date_exp        = '';
        S.runs_per_file   = ones(1,9);
        S.bad_channels    = {'AG129', 'AG093', 'AG114', 'AG079'};
        S.bad_components  = [];
        S.expstart_runs   = 1;

    otherwise
        error('subject_config:unknown', 'no config for subject "%s"', subject_id);
end

S.subject_id = subject_id;
S.cbi_id     = regexprep(subject_id, '(?<=^sub)\d+', '');
S.n_runs     = sum(S.runs_per_file);
S.n_files    = numel(S.runs_per_file);
