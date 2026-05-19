%%  fNIRS Preprocessing Pipeline — All Participants
%  IMPORTANT: needs to have run_preprocessing function in the same folder. 
%% Author:
%  Laura Fernández-Merino adapted from Trinh Nguyen, Pascal
%  Vrticka, Stefanie Hoehl (2021) & Victoria St Clair et al., (2025)
%  Last change April 29th, 2025. 
%  For future users: Please notify changes made to the script 
%% Script logic
%  Loops over a parent folder where each subfolder is one dyad,
%  finds the adult and child .nirs files, and runs the full pipeline
%  for each. Output files are saved in the same dyad subfolder.
%
%  Steps:
%    1. Load .nirs file
%    2. Raw intensity --> Optical Density (OD)
%    3. Motion correction — MARA (LOESS smoothing, adapted for 3 wavelengths)
%    4. Band-pass filter (2nd-order Butterworth, 12 dB/octave, zero-phase)
%    5. OD --> HbO / HbR (age-dependent DPF via Scholkmann & Wolf 2013)
%
%  EXPECTED FOLDER STRUCTURE:
%    data_dir/
%      JCM_001/
%        JCM_001_..._adult.nirs
%        JCM_001_..._child.nirs
%      JCM_002/
%        JCM_002_..._adult.nirs
%        JCM_002_..._child.nirs
%      ...
%
% =========================================================================

clearvars; clc;

%% =========================================================================
%  USER PARAMETERS — IMPORTANT!!! edit here before running
% =========================================================================

% Parent folder containing one subfolder per dyad
data_dir = '/Volumes/babylab/General Lab Resources/Studies/JCM/05_Analysis/05_Laura_caregiver_audio_synchrony/01_fNIRS_Data';

% Toolbox paths
homer_path     = '/Volumes/babylab/General Lab Resources/Studies/JCM/05_Analysis/05_Laura_caregiver_audio_synchrony/toolboxes/homer2';
spm_fnirs_path = '/Volumes/babylab/General Lab Resources/Studies/JCM/05_Analysis/05_Laura_caregiver_audio_synchrony/toolboxes/spm_fnirs';

% Age in years (used for age-dependent DPF correction)
% Edit per participant if ages vary — or extend into a lookup table
age_adult = 35;
age_child  = 2.5;

% Wavelengths (nm) 
wavelengths = [780, 805, 830];

% --- MARA parameters --------------------------------------------------------
mara_T     = 0.01;   % MSD threshold for artifact detection
mara_L     = 50;     % MSD window length (samples); rule of thumb: ~2 x fs
mara_alpha = 4;      % LOESS smoothing window for artifact removal

% --- Band-pass filter -------------------------------------------------------
hpf          = 0.01;  % Hz — high-pass cutoff
lpf          = 0.5;   % Hz — low-pass cutoff
filter_order = 2;     % 2nd-order Butterworth; filtfilt -> 12 dB/octave


%  END OF USER PARAMETERS

%% Setup
addpath(genpath(homer_path))
addpath(genpath(spm_fnirs_path))

% Find all dyad subfolders
dyad_folders = dir(data_dir);
dyad_folders = dyad_folders([dyad_folders.isdir]);
dyad_folders = dyad_folders(~ismember({dyad_folders.name}, {'.','..'}));
% 
% if isempty(dyad_folders)
%     error('No subfolders found in:\n  %s', data_dir);
% end
% fprintf('Found %d dyad folder(s).\n\n', numel(dyad_folders));

%%  MAIN LOOP — iterate over dyads
for d = 1:numel(dyad_folders)

    dyad_path = fullfile(data_dir, dyad_folders(d).name);
    fprintf('=== [%d/%d] Dyad: %s ===\n', d, numel(dyad_folders), dyad_folders(d).name);

    % Find all .nirs files in this dyad folder
    nirs_files = dir(fullfile(dyad_path, '*.nirs'));

    if isempty(nirs_files)
        warning('No .nirs files found in %s — skipping.\n', dyad_path);
        continue
    end

    % Identify adult and child files by filename suffix
    adult_file = '';
    child_file = '';
    for f = 1:numel(nirs_files)
        name = nirs_files(f).name;
        if contains(lower(name), '_adult')
            adult_file = fullfile(dyad_path, name);
        elseif contains(lower(name), '_child')
            child_file = fullfile(dyad_path, name);
        end
    end

    % Process each participant in the dyad
    participants = {};
    roles        = {};
    ages         = [];
    if ~isempty(adult_file)
        participants{end+1} = adult_file;
        roles{end+1}        = 'adult';
        ages(end+1)         = age_adult;
    else
        warning('  No adult file found in %s', dyad_folders(d).name);
    end
    if ~isempty(child_file)
        participants{end+1} = child_file;
        roles{end+1}        = 'child';
        ages(end+1)         = age_child;
    else
        warning('  No child file found in %s', dyad_folders(d).name);
    end

    for p = 1:numel(participants)
        filename     = participants{p};
        childORadult = roles{p};
        age          = ages(p);

        [~, fname, ~] = fileparts(filename);
        fprintf('\n  -- %s (%s, age=%.1f yr) --\n', fname, childORadult, age);

        try
            run_preprocessing(filename, childORadult, age, wavelengths, ...
                mara_T, mara_L, mara_alpha, hpf, lpf, filter_order);
        catch ME
            warning('  ERROR processing %s:\n  %s\n', fname, ME.message);
        end

    end % participant loop

    fprintf('\n');
end % dyad loop

fprintf('=== Pipeline complete. ===\n');

