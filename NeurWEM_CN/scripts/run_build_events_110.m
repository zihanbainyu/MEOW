cd('/Users/bai/Documents/GitHub/MEOW/NeurWEM_CN'); addpath('scripts');
build_events_new(110);
d=dir('events_staging/sub-110/*.tsv'); fprintf('OUT sub-110 %d tsv\n',numel(d));
