cd('/Users/bai/Documents/GitHub/MEOW/NeurWEM_CN'); addpath('scripts');
build_events_new(113);
d=dir('events_staging/sub-113/*.tsv'); fprintf('OUT sub-113 %d tsv\n',numel(d));
