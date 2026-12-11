
%==========================================================================
%                  MST N-Back Task
%==========================================================================
% Author: Zihan Bai, zihan.bai@nyu.edu, Michelmann Lab at NYU
%==========================================================================

function main()
    addpath(genpath(fullfile('/Users/Shared/Psychtoolbox')));
    clc;
    sca;
    Priority(0);
    ListenChar(0);
    ShowCursor;
    % Clean-up runs whenever main() exits: normal end, error, OR the MATLAB
    % Stop button / Ctrl+C (which skips the catch block below). Without it a
    % Stop leaves the fullscreen window, ListenChar(2) and realtime priority
    % active, so MATLAB looks frozen and can only be force-quit.
    cleanup_obj = onCleanup(@cleanup_session);

    try
        %%%%%%%%%%%%%%%%%%%%%%%
        % setup
        %%%%%%%%%%%%%%%%%%%%%%%
        rng('shuffle');
        Screen('Preference', 'SkipSyncTests', 1);
        % Apple Silicon: PTB auto-enables its Vulkan display backend for fullscreen
        % windows, which times out in vkWaitForPresentKHR on every flip with this
        % projector + second monitor setup. Opt out and use the OpenGL path; the
        % photodiode gives the true stimulus onsets for the MEG.
        Screen('Preference', 'ConserveVRAM', 8192);
        
        p.subj_id = input('Enter subject ID (e.g., 101): ');
        p.eyetracking = input('Eyetracking? (1=yes, 0=no): ');
        base_dir = '..';
        addpath(genpath(fullfile(base_dir, 'functions')));
        p.stim_dir = fullfile(base_dir, 'stimulus/stim_pool/');
        p.stim_scale = 0.5625;            % images drawn at 56.25% of native size (0.75 * 0.75)
        p.setup_dir = fullfile(base_dir, 'subj_setup');
        p.results_dir  = fullfile(base_dir, 'data', sprintf('sub%03d', p.subj_id));
        if ~exist(p.results_dir, 'dir'), mkdir(p.results_dir); end
        final_data_filename = fullfile(p.results_dir, sprintf('sub%03d_concat.mat', p.subj_id));
        p.backup_dir = fullfile(base_dir, 'data_backup', ...
            sprintf('sub%03d_%s', p.subj_id, datestr(now, 'yyyymmdd_HHMMSS')));
        if ~exist(p.backup_dir, 'dir'), mkdir(p.backup_dir); end
        fprintf('Data folder:   %s\nBackup folder: %s\n', p.results_dir, p.backup_dir);
        setup_filename = fullfile(base_dir, 'subj_setup', sprintf('sub%03d_setup.mat', p.subj_id));
        load(setup_filename, 'subject_data');

        % additional parameters
        p.keys = subject_data.parameters.keys;
        p.timing = subject_data.parameters.timing;
        p.nBlocks = subject_data.parameters.nBlocks;
        p.trig_codes = subject_data.parameters.trig_codes;
        sequence_1_back_all = subject_data.sequence_1_back;
        sequence_2_back_all = subject_data.sequence_2_back;
        

        %%%%%%%%%%%%%%%%%%%%%%%
        % psychotoolbox
        %%%%%%%%%%%%%%%%%%%%%%%
        PsychDefaultSetup(2);
        screens = Screen('Screens');
        screen_number = min(screens);
        p.colors.white=WhiteIndex(screen_number);
        p.colors.black=BlackIndex(screen_number);
        p.colors.bgcolor=[124/255 124/255 124/255];
        p.text_size = 26;
        [p.window, p.windowRect] = PsychImaging('OpenWindow', screen_number, p.colors.bgcolor);
        Screen('TextSize', p.window, p.text_size);
        Screen('TextFont', p.window, 'Helvetica');
        Screen('BlendFunction', p.window, 'GL_SRC_ALPHA', 'GL_ONE_MINUS_SRC_ALPHA');
        Priority(MaxPriority(p.window));
        HideCursor(screen_number);
        p.screenX = p.windowRect(3);
        p.screenY = p.windowRect(4);
        p.centerX = p.screenX/2;
        p.centerY = p.screenY/2;
        [p.xCenter, p.yCenter] = RectCenter(p.windowRect);
        p.ifi = Screen('GetFlipInterval', p.window);
        p.fix_cross_size = 30;
        p.fix_cross_width = 4;
        p.fix_dot_d1    = 36;              % outer disc diameter (px), Thaler et al. (2013) ABC target
        p.fix_dot_d2    = 12;              % central dot diameter / crosshair width (px)
        p.fix_dot_color = p.colors.black;  % disc + central dot colour
        KbName('UnifyKeyNames');
        p.keys.device = -3; % listen to all keyboard (experimenter room + test room)
        p.keys.queue_devices = unique([GetKeyboardIndices, GetKeypadIndices]);
        fprintf('Listening to all keyboards\n');
        disp(' ');
        KbReleaseWait(p.keys.device);

        %%%%%%%%%%%%%%%%%%%%%%%
        % MEG triggers & photodiode
        %%%%%%%%%%%%%%%%%%%%%%%
        % StimTracker over USB serial: 'mh' + 2 bytes sets output lines 0-15
        % (line 0 = ch160). p.trig.write(code) sets the lines to `code`;
        % meg_trigger resets them to 0 after p.trig.pulse. With p.trig.on = 0,
        % nothing is sent to the MEG, but codes are still mirrored to the EyeLink.
        p.trig.on = 1;
        p.trig.pulse = 0.020;
        p.trig.port = '/dev/cu.usbserial-A900a2R9';
        if p.trig.on
            trig_h = IOPort('OpenSerialPort', p.trig.port, 'BaudRate=115200');
            p.trig.write = @(code) IOPort('Write', trig_h, uint8(['mh' code 0]));
            p.trig.write(0);
            WaitSecs(0.1);
            % warm-up pulse: the first trigger after opening the port can be dropped
            p.trig.write(p.trig_codes.fixation);
            WaitSecs(p.trig.pulse);
            p.trig.write(0);
            WaitSecs(0.5);
        end
        p.pd.on = 1;
        p.pd.size = 108;               % px (120 * 0.9); match the photodiode housing
        p.pd.rect = [0, 0, p.pd.size, p.pd.size];   % top-left corner

        %%%%%%%%%%%%%%%%%%%%%%%
        % eyelink
        %%%%%%%%%%%%%%%%%%%%%%%
        el = []; % in case no eyetracking
        if p.eyetracking == 1
            dummymode = 0; % set to 1 for debugging without a tracker
            % Drop any link left open by a crashed/aborted run in this MATLAB
            % session; otherwise EyelinkInit cannot reconnect.
            Eyelink('Shutdown');
            % Point at the Host PC's IP (this Mac is 100.1.1.2 on the USB LAN
            % adapter). Must be set before EyelinkInit.
            Eyelink('SetAddress', '100.1.1.1');
            
            el=EyelinkInitDefaults(p.window);
            % PLACEHOLDER FIX: force the imaging-pipeline callback that draws the
            % camera image + calibration targets INTO the PTB window. Without this
            % the Host's "Calibrate" hands off to a Display PC that draws nothing
            % (screen drops to desktop) and the Host pauses. Must precede
            % EyelinkUpdateDefaults(el) below so it is applied. Revisit if the
            % scanner projector still shows no targets (check resolution/focus).
            el.callback = 'PsychEyelinkDispatchCallback';
            % Call Initialize directly instead of EyelinkInit: on a failed
            % connection EyelinkInit opens a "Run in dummy mode?" questdlg,
            % which sits hidden behind the fullscreen PTB window and freezes
            % MATLAB. Erroring out lets the catch block close the window.
            if dummymode
                status = Eyelink('InitializeDummy', el.callback);
            else
                status = Eyelink('Initialize', el.callback);
            end
            if status ~= 0
                error('EYELINK_INIT_FAILED: no connection to the Host PC at 100.1.1.1 (status %d).', status);
            end
            [v vs]=Eyelink('GetTrackerVersion');
            WaitSecs(0.05);
    
            % eyelink configuration
            Eyelink('command', 'sample_rate = 1000');
            Eyelink('command', 'pupil_model = ELLIPSE');
            Eyelink('command', 'pupil_size_diameter = YES');
            [width, height] = Screen('WindowSize', screen_number);
            Eyelink('command','screen_pixel_coords = %ld %ld %ld %ld', 0, 0, width-1, height-1);
            Eyelink('message', 'DISPLAY_COORDS %ld %ld %ld %ld', 0, 0, width-1, height-1);
            Eyelink('command', 'calibration_type = HV9');
            Eyelink('command', 'calibration_area_proportion 0.50 0.60');
            Eyelink('command', 'validation_area_proportion 0.50 0.60');
            Eyelink('command', 'file_event_filter = LEFT,RIGHT,FIXATION,SACCADE,BLINK,MESSAGE,BUTTON,INPUT');
            Eyelink('command', 'link_event_filter = LEFT,RIGHT,FIXATION,SACCADE,BLINK,MESSAGE,BUTTON,INPUT');
    
            if sscanf(vs(12:end),'%f') >= 4
                Eyelink('command', 'file_sample_data = LEFT,RIGHT,GAZE,PUPIL,HREF,VELOCITY,HTARGET,GAZERES,STATUS,INPUT');
                Eyelink('command', 'link_sample_data = LEFT,RIGHT,GAZE,PUPIL,VELOCITY,GAZERES,HTARGET,STATUS,INPUT');
            else
                Eyelink('command', 'file_sample_data = LEFT,RIGHT,GAZE,PUPIL,HREF,VELOCITY,GAZERES,STATUS,INPUT');
                Eyelink('command', 'link_sample_data = LEFT,RIGHT,GAZE,PUPIL,VELOCITY,GAZERES,STATUS,INPUT');
            end
            Eyelink('command', 'button_function 5 "accept_target_fixation"');
    
            % make sure we're still connected
            if Eyelink('IsConnected')~=1 && dummymode == 0
                error('EYELINK_CONNECTION_LOST');
            end
            el.backgroundcolour = p.colors.bgcolor;
            el.foregroundcolour = p.colors.black;
            el.calibrationtargetcolour = p.colors.black;
            el.targetbeep   = 0;
            el.feedbackbeep = 0;
            EyelinkUpdateDefaults(el);
        end
    
        %%%%%%%%%%%%%%%%%%%%%%%
        % run experiment
        %%%%%%%%%%%%%%%%%%%%%%%
        fprintf('***Experiment begins\n\n\n');

        %%%%%%%%%%%%%%%%%%%%%%%
        % eye-tracker calibration
        %%%%%%%%%%%%%%%%%%%%%%%
        if p.eyetracking == 1
            instructions(p, 'calibration', KbName('f'));
            fprintf('Performing initial calibration\n');
            EyelinkDoTrackerSetup(el);
        end

        %%%%%%%%%%%%%%%%%%%%%%%
        % which blocks to run
        %%%%%%%%%%%%%%%%%%%%%%%
        b_to_run = 0; % 0 = all; [x] = specific block numbers [2 3 4]
        if b_to_run == 0, b_seq = 1:p.nBlocks; else, b_seq = b_to_run; end

        edf_to_transfer = {};

        for b = b_seq
            fprintf('Block...%d\n\n', b);

            %%%%%%%%%%%%%%%%%%%%%%%
            % Part 1: 1-back
            %%%%%%%%%%%%%%%%%%%%%%%
            fprintf('   Run 1-back\n');
            sequence_1_back_block = subject_data.sequence_1_back(subject_data.sequence_1_back.block == b, :);

            %%%%%%%%%%%%%%%%%%%%%%%
            % eyetracking version
            %%%%%%%%%%%%%%%%%%%%%%%
            if p.eyetracking == 1
                edf_filename = sprintf('%d_1_%d.edf', p.subj_id, b);
                Eyelink('OpenFile', edf_filename);
                fprintf('EYELINK: opened edf file: %s\n', edf_filename);
                Eyelink('command', 'add_file_preamble_text ''1_Back, Block %d''', b);

                results_1_back = C_run_1_back(p, el, sequence_1_back_block, b);
            else
            %%%%%%%%%%%%%%%%%%%%%%%
            % behavior-only version
            %%%%%%%%%%%%%%%%%%%%%%%
                results_1_back = C_run_1_back(p, el, sequence_1_back_block, b);
            end

            %%%%%%%%%%%%%%%%%%%%%%%
            % save 1-back data
            %%%%%%%%%%%%%%%%%%%%%%%
            if p.eyetracking == 1
                Eyelink('CloseFile');
                edf_to_transfer{end+1} = edf_filename;
            end
            block_filepath = fullfile(p.results_dir, sprintf('sub%03d_1_back_b%d.mat', p.subj_id, b));
            robust_save(block_filepath, 'results_1_back', results_1_back, p.backup_dir);
            fprintf('1-back block %d data saved.\n', b);

            %%%%%%%%%%%%%%%%%%%%%%%
            % rest
            %%%%%%%%%%%%%%%%%%%%%%%
            message = sprintf('Take a break.\n\nThe experimenter will continue when you are ready.');
            fprintf('Rest: waiting for experimenter to advance (press f)...\n');
            rest_break(p, message);

            %%%%%%%%%%%%%%%%%%%%%%%
            % optional recalibration
            %%%%%%%%%%%%%%%%%%%%%%%
            if p.eyetracking == 1
                fprintf('Checking Calibration\n');
                ask_for_recalibration(p, el);
            end

            %%%%%%%%%%%%%%%%%%%%%%%
            % Part 1: 2-back
            %%%%%%%%%%%%%%%%%%%%%%%
            fprintf('   Running 2-back\n\n');
            sequence_2_back_block = subject_data.sequence_2_back(subject_data.sequence_2_back.block == b, :);

            %%%%%%%%%%%%%%%%%%%%%%%
            % eyetracking version
            %%%%%%%%%%%%%%%%%%%%%%%
            if p.eyetracking == 1
                edf_filename = sprintf('%d_2_%d.edf', p.subj_id, b);
                fprintf('EYELINK: opening edf file: %s\n', edf_filename);
                Eyelink('OpenFile', edf_filename);
                Eyelink('command', 'add_file_preamble_text ''2_Back, Block %d''', b);
                results_2_back = D_run_2_back(p, el, sequence_2_back_block, b);
            else
            %%%%%%%%%%%%%%%%%%%%%%%
            % behavior-only version
            %%%%%%%%%%%%%%%%%%%%%%%
                results_2_back = D_run_2_back(p, el, sequence_2_back_block, b);
            end

            %%%%%%%%%%%%%%%%%%%%%%%
            % rest
            %%%%%%%%%%%%%%%%%%%%%%%
            if b < p.nBlocks
                %%%%%%%%%%%%%%%%%%%%%%%
                % save 2-back data
                %%%%%%%%%%%%%%%%%%%%%%%
                if p.eyetracking == 1
                    Eyelink('CloseFile');
                    edf_to_transfer{end+1} = edf_filename;
                end
                block_filepath = fullfile(p.results_dir, sprintf('sub%03d_2_back_b%d.mat', p.subj_id, b));
                robust_save(block_filepath, 'results_2_back', results_2_back, p.backup_dir);
                fprintf('2-back block %d data saved.\n', b);

                message = sprintf('You have completed this block.\n\nTake a break.\n\nThe experimenter will continue when you are ready.');
                fprintf('Rest: waiting for experimenter to advance (press f)...\n');
                rest_break(p, message);

                %%%%%%%%%%%%%%%%%%%%%%%
                % optional recalibration
                %%%%%%%%%%%%%%%%%%%%%%%
                if p.eyetracking == 1
                    fprintf('Checking Calibration\n');
                    ask_for_recalibration(p, el);
                end
            else

                if p.eyetracking == 1
                    Eyelink('CloseFile');
                    edf_to_transfer{end+1} = edf_filename;
                end
                block_filepath = fullfile(p.results_dir, sprintf('sub%03d_2_back_b%d.mat', p.subj_id, b));
                robust_save(block_filepath, 'results_2_back', results_2_back, p.backup_dir);
                fprintf('2-back block %d data saved.\n', b);
            end
        end % block loop ends

        %%%%%%%%%%%%%%%%%%%%%%%
        % save 1-back & 2-back data
        %%%%%%%%%%%%%%%%%%%%%%%
        results_1_back_all = consolidate_data(p, '1_back');
        results_2_back_all = consolidate_data(p, '2_back');
        final_data_output.subj_id = p.subj_id;
        final_data_output.parameters = p;
        final_data_output.results_1_back_all = results_1_back_all;
        final_data_output.results_2_back_all = results_2_back_all;
        robust_save(final_data_filename, 'final_data_output', final_data_output, p.backup_dir);
        fprintf('Part 1 (1-back & 2-back) data saved to:\n%s\n', final_data_filename);

        %%%%%%%%%%%%%%%%%%%%%%%
        % Part 2: post-task MST (old / similar / new)
        %%%%%%%%%%%%%%%%%%%%%%%
        fprintf('\n   Running Part 2: MST\n\n');
        sequence_mst = subject_data.sequence_mst;
        if p.eyetracking == 1
            fprintf('Calibration check before the MST\n');
            ask_for_recalibration(p, el);
        end
        if p.eyetracking == 1
            edf_filename = sprintf('%d_mst.edf', p.subj_id);
            Eyelink('OpenFile', edf_filename);
            fprintf('EYELINK: opened edf file: %s\n', edf_filename);
            Eyelink('command', 'add_file_preamble_text ''Post-task MST''');
            results_mst = F_run_mst(p, el, sequence_mst);
            Eyelink('CloseFile');
            edf_to_transfer{end+1} = edf_filename;
        else
            results_mst = F_run_mst(p, el, sequence_mst);
        end
        mst_filepath = fullfile(p.results_dir, sprintf('sub%03d_mst.mat', p.subj_id));
        robust_save(mst_filepath, 'results_mst', results_mst, p.backup_dir);
        fprintf('MST data saved.\n');

        %%%%%%%%%%%%%%%%%%%%%%%
        % append the MST to the concatenated file
        %%%%%%%%%%%%%%%%%%%%%%%
        final_data_output.results_mst = results_mst;
        robust_save(final_data_filename, 'final_data_output', final_data_output, p.backup_dir);
        fprintf('All data saved to:\n%s\n', final_data_filename);

        %%%%%%%%%%%%%%%%%%%%%%%
        % transfer all EDF files
        %%%%%%%%%%%%%%%%%%%%%%%
        if p.eyetracking == 1 && ~isempty(edf_to_transfer)
            fprintf('EYELINK: transferring %d EDF file(s) from Host PC...\n', numel(edf_to_transfer));
            for k = 1:numel(edf_to_transfer)
                try
                    Eyelink('ReceiveFile', edf_to_transfer{k}, p.results_dir, 1);
                    fprintf('  received %s\n', edf_to_transfer{k});
                catch ME
                    fprintf(2, '  Problem receiving %s: %s\n', edf_to_transfer{k}, ME.message);
                end
            end
        end
    
    catch ME
        fprintf(2, '\n! AN ERROR OCCURRED: %s !\n', ME.message);
        fprintf(2, '%s\n', getReport(ME, 'extended', 'hyperlinks', 'off'));
    end
    % clean up: done by cleanup_session (onCleanup above) when main() returns
end

%%%%%%%%%%%%%%%%%%%%%%%
% Functions
%%%%%%%%%%%%%%%%%%%%%%%
function cleanup_session()
    % Each step in its own try so one failure (e.g. Eyelink never opened)
    % does not stop the rest. Keyboard + window first: those are what make
    % MATLAB unusable if left behind.
    try ListenChar(0); catch, end
    try Priority(0); catch, end
    try
        for d = unique([GetKeyboardIndices, GetKeypadIndices])
            try KbQueueRelease(d); catch, end
        end
    catch
    end
    try sca; catch, end
    try ShowCursor; catch, end
    [~, loaded_mex] = inmem;
    if any(strcmpi(loaded_mex, 'Eyelink'))   % only if this session used the tracker
        try
            if Eyelink('IsConnected') ~= 0
                Eyelink('StopRecording');
                Eyelink('CloseFile');
            end
            Eyelink('Shutdown');   % always, so a failed init doesn't block the next run
        catch
        end
    end
    try IOPort('CloseAll'); catch, end
    fprintf('\nThe End.\n');
end

function ask_for_recalibration(p, el)
    recal_text = 'Welcome back! Recalibrate eye tracker?\n\nPlease wait for the experimenter';
    DrawFormattedText(p.window, recal_text, 'center', 'center', p.colors.black);
    Screen('Flip', p.window);
    KbReleaseWait(p.keys.device);
    while true
        [~, ~, keyCode] = KbCheck(p.keys.device);
        if keyCode(KbName('y'))
            fprintf('Recalibrating...\n');
            EyelinkDoTrackerSetup(el);
            break;
        elseif keyCode(KbName('n'))
            fprintf('Skipping recalibration.\n');
            break;
        end
        WaitSecs(0.001);
    end
    Screen('Flip', p.window);
    WaitSecs(0.5);
end

function rest_break(p, message)
    DrawFormattedText(p.window, message, 'center', 'center', p.colors.black);
    Screen('Flip', p.window);

    continue_key = KbName('f');
    escape_key   = KbName(p.keys.quit);

    KbReleaseWait(p.keys.device);   % wait until all keys are released
    while true
        [keyIsDown, ~, keyCode] = KbCheck(p.keys.device);
        if keyIsDown
            if keyCode(continue_key)
                break;
            elseif keyCode(escape_key)
                error('USER_ABORT:ExperimentAborted', 'Experiment aborted by user.');
            end
        end
        WaitSecs(0.001);
    end
    KbReleaseWait(p.keys.device);   % wait for release before continuing
end

function [full_data_table] = consolidate_data(p, task_name)
    full_data_table = table();
    for b = 1:p.nBlocks
        block_filename = sprintf('sub%03d_%s_b%d.mat', p.subj_id, task_name, b);
        block_filepath = fullfile(p.results_dir, block_filename);
        if ~exist(block_filepath, 'file') && isfield(p, 'backup_dir')
            block_filepath = fullfile(p.backup_dir, block_filename);   % fall back to the backup copy
        end
        if exist(block_filepath, 'file')
            loaded_data = load(block_filepath);
    
            if isfield(loaded_data, 'results_1_back')
                full_data_table = [full_data_table; loaded_data.results_1_back];
            elseif isfield(loaded_data, 'results_2_back')
                full_data_table = [full_data_table; loaded_data.results_2_back];
            else
                warning('Variable (results_1_back/results_2_back) not found in file: %s.', block_filename);
            end
        else
            warning('Data file not found in primary OR backup: %s. Final set incomplete.', block_filename);
        end
    end
end

function robust_save(primary_path, varname, data, backup_dir)
    S = struct(); S.(varname) = data;
    [~, nm, ext] = fileparts(primary_path);
    targets = {primary_path};
    if nargin >= 4 && ~isempty(backup_dir)
        targets{end+1} = fullfile(backup_dir, [nm ext]);
    end
    saved_any = false;
    for i = 1:numel(targets)
        try
            save(targets{i}, '-struct', 'S');
            saved_any = true;
        catch ME
            warning('SAVE_FAILED: %s  (%s)', targets{i}, ME.message);
        end
    end
    if ~saved_any
        fprintf(2, '\n!! CRITICAL: %s could not be saved to ANY location !!\n\n', varname);
    end
end
