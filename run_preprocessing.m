%% =========================================================================
%  PREPROCESSING FUNCTION
%  Laura Fernández-Merino adapted from Trinh Nguyen, Pascal
%  Vrticka, Stefanie Hoehl (2021) & Victoria St Clair et al., (2025)
%  Last change April 29th, 2025. 
%  For future users: Please notify changes made to the script 
%% =========================================================================

function run_preprocessing(filename, childORadult, age, wavelengths, ...
        mara_T, mara_L, mara_alpha, hpf, lpf, filter_order)

    [pathName, prevName] = fileparts(filename);

    %% Load .nirs file
    fprintf('    Loading...\n');
    load(filename, '-mat');

    fs = 1 / (t(2) - t(1));
    fprintf('    fs=%.2f Hz | %d samples | %d channels\n', fs, size(d,1), size(d,2));

    %% Step 1: Intensity --> OD
    fprintf('    [1/4] Intensity --> OD...\n');
    dod = hmrIntensity2OD(d);

    %% Step 2: MARA motion correction
    fprintf('    [2/4] MARA (T=%.4f, L=%d, alpha=%d)...\n', mara_T, mara_L, mara_alpha);
    dodMARA = zeros(size(dod));
    warning('off', 'all');
    for ch = 1:size(dod, 2)
        try
            dodMARA(:, ch) = spm_fnirs_MARA(dod(:, ch), fs, mara_T, mara_L, mara_alpha);
        catch
            dodMARA(:, ch) = dod(:, ch);   % no artifacts — keep original
        end
    end
    warning('on', 'all');
    fprintf('    Done. %d channels processed.\n', size(dod,2));

    %% Step 3: Band-pass filter
    fprintf('    [3/4] Band-pass filter (%.3f-%.3f Hz, order %d)...\n', hpf, lpf, filter_order);
    nyq = fs / 2;
    Wn  = [hpf, lpf] / nyq;
    if any(Wn <= 0) || any(Wn >= 1)
        error('Cutoffs out of range: 0 < %.4f < %.4f < Nyquist (%.4f Hz).', hpf, lpf, nyq);
    end
    [b, a] = butter(filter_order, Wn, 'bandpass');
    dodBP  = zeros(size(dodMARA));
    for ch = 1:size(dodMARA, 2)
        dodBP(:, ch) = filtfilt(b, a, dodMARA(:, ch));
    end

    %% Step 4: OD --> HbO & HbR
    fprintf('    [4/4] HbO/HbR (age=%.1f yr)...\n', age);

    ml      = SD.MeasList;
    wl1_idx = find(ml(:,4) == 1);
    wl2_idx = find(ml(:,4) == 2);
    wl3_idx = find(ml(:,4) == 3);
    n_pairs = numel(wl1_idx);
    n_time  = size(dodBP, 1);

    % Source-detector distances (mm -> cm)
    wl1_rows  = ml(ml(:,4) == 1, :);
    distances = zeros(n_pairs, 1);
    for k = 1:n_pairs
        src          = wl1_rows(k, 1);
        det          = wl1_rows(k, 2);
        diff_pos     = SD.SrcPos(src, :) - SD.DetPos(det, :);
        distances(k) = norm(diff_pos) / 10;
    end

    % Build P struct
    P       = struct();
    P.wav   = wavelengths;
    P.fs    = fs;
    P.nch   = size(dodBP, 2);
    P.ns    = n_time;
    P.age   = age;
    P.mask  = ones(1, size(dodBP, 2));
    P.d     = distances;
    P.base  = [1, n_time];

    % Molar absorption coefficients from acoef_MCope.mat (UCL BORL)
    load('acoef_MCope.mat');
    for w = 1:numel(P.wav)
        wdiff        = abs(acoef(:,1) - P.wav(w));
        indx         = find(wdiff == min(wdiff));
        P.acoef(w,:) = mean(acoef(indx, 2:3), 1);
    end

    % DPF — Scholkmann & Wolf (2013)
    P.dpf = 223.3 + 0.05624*(P.age^0.8493) + (-5.723e-7).*(P.wav.^3) ...
                  + 0.001245.*(P.wav.^2)    + (-0.9025).*P.wav;

    % Least-squares HbO/HbR across 3 wavelengths using pseudo-inverse
    HbO = zeros(n_time, n_pairs);
    HbR = zeros(n_time, n_pairs);
    for k = 1:n_pairs
        OD3 = [dodBP(:, wl1_idx(k)), dodBP(:, wl2_idx(k)), dodBP(:, wl3_idx(k))];
        A   = diag(P.dpf(:) .* distances(k)) * P.acoef;
        Hb  = pinv(A) * OD3';
        HbO(:, k) = Hb(1, :)';
        HbR(:, k) = Hb(2, :)';
    end
    fprintf('    Done. HbO/HbR computed for %d channel pairs.\n', n_pairs);

    %% Store results
    procResult.dod         = dod;
    procResult.dodMARA     = dodMARA;
    procResult.dodBP       = dodBP;
    procResult.dc          = zeros(n_time, 3, n_pairs);
    procResult.dc(:, 1, :) = HbO;
    procResult.dc(:, 2, :) = HbR;
    procResult.dc(:, 3, :) = HbO + HbR;

    %% Save outputs
    csvwrite([pathName, '/', prevName, '_oxyHb.csv'],   procResult.dc(:,1,:));
    csvwrite([pathName, '/', prevName, '_deoxyHb.csv'], procResult.dc(:,2,:));
    csvwrite([pathName, '/', prevName, '_totalHb.csv'], procResult.dc(:,3,:));
    csvwrite([pathName, '/', prevName, '_fs.csv'],       fs);
    save([pathName, '/', prevName, '_preprocessed.nirs']);
    fprintf('    Saved to: %s\n', pathName);

end
