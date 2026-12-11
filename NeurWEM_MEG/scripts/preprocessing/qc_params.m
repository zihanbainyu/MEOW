function P = qc_params()

P.fs          = 1000;
P.line_freq   = 60;
P.calm_window = 1;
P.hp          = 1;

P.seg_len     = 6;
P.hf_band     = [110 140];
P.corr_decim  = 10;
P.flat_z      = -6;
P.var_z       = 5;
P.hf_z        = 3;
P.nbcorr_z    = 5;
P.seg_z       = 4;
P.seg_frac    = 0.2;
P.run_frac    = 0.5;

P.win          = 0.05;
P.smooth       = 0.2;
P.muscle_band  = [30 140];
P.muscle_z     = 3.25;
P.lowfreq_band = [1 7];
P.lowfreq_z    = 6;
P.jump_z       = 25;
P.merge_gap    = 2;
P.pad          = 0.5;

P.ica_fs        = 512;
P.ic_page       = 12;
P.ic_ecg_ac     = 0.3;
P.ic_bpm        = [40 130];
P.ic_blink_kurt = 8;
P.ic_low_ratio  = 0.6;
P.ic_frontal    = 0.45;
P.ic_focal      = 0.5;
P.ic_slope      = -0.6;
P.ic_line       = 20;

P.page_len     = 20;
