%==========================================================================
%              instructions & practice (before the MEG session)
%==========================================================================
% Author: Zihan Bai, zihan.bai@nyu.edu, Michelmann Lab at NYU
% Same for every participant: no subject ID, no setup file, nothing saved.
%==========================================================================
function run_practice()
    addpath(genpath(fullfile('/Users/Shared/Psychtoolbox')));
    clear; clc; sca; Priority(0); ListenChar(0); ShowCursor;
    % Clean-up runs on normal end, error, OR the Stop button / Ctrl+C (which
    % skips the catch block); otherwise a Stop leaves MATLAB looking frozen.
    cleanup_obj = onCleanup(@() cleanup_session('Practice done.'));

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

        base_dir = '..';
        p.stim_dir = fullfile(base_dir, 'stimulus/stim_pool/');
        p.stim_scale = 0.5625;            % images drawn at 56.25% of native size (0.75 * 0.75)
        p.keys.quit = 'escape';
        p.timing.image_dur = 1.5;          % matches the MEG runs

        %%%%%%%%%%%%%%%%%%%%%%%
        % psychtoolbox
        %%%%%%%%%%%%%%%%%%%%%%%
        PsychDefaultSetup(2);
        screens = Screen('Screens');
        screen_number = max(screens);
        p.colors.white   = WhiteIndex(screen_number);
        p.colors.black   = BlackIndex(screen_number);
        p.colors.bgcolor = [124/255 124/255 124/255];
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
        p.fix_dot_d1    = 36;              % outer disc diameter (px), Thaler et al. (2013) ABC target
        p.fix_dot_d2    = 12;              % central dot diameter / crosshair width (px)
        p.fix_dot_color = p.colors.black;
        KbName('UnifyKeyNames');
        p.keys.device = -3;               % listen to all keyboards
        p.keys.queue_devices = unique([GetKeyboardIndices, GetKeypadIndices]);
        KbReleaseWait(p.keys.device);
        % Block keystrokes from reaching MATLAB (editor / command window) for the
        % whole session; KbQueue/KbCheck still read the keyboard. Restored by
        % ListenChar(0) in the clean-up below, also after an error.
        ListenChar(-1);

        %%%%%%%%%%%%%%%%%%%%%%%
        % 1-back: intro -> practice -> post-practice recap (with example images)
        %%%%%%%%%%%%%%%%%%%%%%%
        instructions(p, 'oneback');
        fprintf('   Run 1-back practice\n');
        C_run_1_back_practice(p);
        instructions(p, 'oneback_pp');

        %%%%%%%%%%%%%%%%%%%%%%%
        % 2-back: intro -> practice -> post-practice recap (with example images)
        %%%%%%%%%%%%%%%%%%%%%%%
        instructions(p, 'twoback');
        fprintf('   Run 2-back practice\n');
        D_run_2_back_practice(p);
        instructions(p, 'twoback_pp');

        instructions(p, 'final');

    catch ME
        fprintf(2, '\n! AN ERROR OCCURRED: %s !\n', ME.message);
        disp(getReport(ME, 'extended'));
    end

    % clean up: done by cleanup_session (onCleanup above) when this returns
end

function cleanup_session(msg)
    % Runs on normal end, error, or the MATLAB Stop button / Ctrl+C.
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
    fprintf('\n%s\n', msg);
end

