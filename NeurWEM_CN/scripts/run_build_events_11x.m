cd('/Users/bai/Documents/GitHub/MEOW/NeurWEM_CN');
addpath('scripts');
for subj=[111 112]
    build_events_new(subj);
end
d1=dir('events_staging/sub-111/*.tsv');
d2=dir('events_staging/sub-112/*.tsv');
fprintf('OUT sub-111 %d tsv, sub-112 %d tsv\n',numel(d1),numel(d2));
