function [y] = spm_fnirs_MARA(x,fs,T,L,alpha)
%__________________________________________________________________________
% Function to apply the movement artifact removal algorithm (MARA)
% presented in Scholkmann et al. (2010). How to detect and reduce movement
% artifacts in near-infrared imaging using moving standard deviation and 
% spline interpolation. Physiological Measurement, 31, 649-662.

% This version (v.1.1) is slightly different to the original approach
% presented in the paper: Instead of using the spline
% interpolation this version implements a smoothing based on local 
% regression using weighted linear least squares and a 2nd degree 
% polynomial model. This imrproves the reconstruction of the signal parts
% that are affectes by the artifacts.

% FIXES (vs original):
%   - q1 is now initialised to zeros before the detection loop, preventing
%     an "Unrecognized function or variable 'q1'" crash when no artifacts
%     are detected in a channel.
%   - T is automatically clamped to the valid range of the MSD signal
%     (between min and max MSD) on a per-channel basis, so the function
%     never errors due to an out-of-range threshold. A warning is printed
%     if clamping occurs.
%   - If no artifacts are detected after thresholding, the original signal
%     is returned unchanged (y = x).

%
% INPUT
% x:        Input signal
% fs:       Sampling frequency [Hz]
% L:        Length of the moving-window to calculate the moving standard
%           deviation (MSD)
% T:        Threshold for artifact detection
% alpha:    Parameter that defined how much high-frequency information should 
%           be preserved by the removal of the artifact (i.e., it corresponds 
%           to the length of the LOESS smoothing window)

% OUTPUT:
% y:        Denoised signal

% Example 1: [y] = spm_fnirs_MARA(x1,10,0.0005,100,4);
% (Here, the sampling frequency is 10 Hz, the threshold is 0.0005, the MSD window
% length is 100 and 4 refers to the window for the LOESS smoothing.

% Example 2: [y] = spm_fnirs_MARA(x6,50,25,300,50);
% (Here, the sampling frequency is 50 Hz, the threshold is 25, the MSD window
% length is 300 and 100 refers to the window for the LOESS smoothing.

%__________________________________________________________________________
% Dr. Felix Scholkmann, Biomedical Optics Research Laboratory (BORL), 
% Universtiy Hospital Zurich, University of Zurich, Zurich, Switzerland
% Felix.Scholkmann@usz.ch
% Version 1: 30 September 2008. This version: 29 May 2015
% Bug fixes: q1 initialisation, T auto-clamping, no-artifact passthrough.
%_________________________________________________________________________

%%
% (1) Artifact detection
k = round(L/2);
[A_Idx, s2_1, s2_2] = MADetection(x, k, T, fs, alpha);

% If no artifacts were detected, return the original signal unchanged
if isempty(A_Idx)
    y = x;
    return
end

% (2) Segmentation
[segments] = MASegmentation(x, A_Idx);

% (3) Artifact removal
[x_n] = MARemoval(segments, alpha);

% (4) Signal reconstruction
[y] = MAReconstruction(segments, x_n);

%__________________________________________________________________________
a = size(x_n);
for i = 1:a(2)
    s(i) = length(x_n{:,i});
end
S = sum(s); l = length(x);
ASR = (S/l)*100; SAR = 100-ASR;


%%_Subfunctions____________________________________________________________

function [A_Idx,s2_1,s2_2] = MADetection(x,L,T,fs,alpha)

% (1) Calculation of the MSD
[s2] = MovStd(x,L); s2_1 = s2;

% Auto-clamp T to valid MSD range to prevent out-of-bounds errors
msd_min = min(s2(~isnan(s2)));
msd_max = max(s2(~isnan(s2)));

if T >= msd_max
    warning('spm_fnirs_MARA: T (%.5f) >= max MSD (%.5f). Clamping T to 0.95 * max MSD.', ...
        T, msd_max);
    T = 0.95 * msd_max;
end

if T <= msd_min
    warning('spm_fnirs_MARA: T (%.5f) <= min MSD (%.5f). Clamping T to 1.05 * min MSD.', ...
        T, msd_min);
    T = 1.05 * msd_min;
end

% (2) Thresholding the MSD time series
s2_2 = (abs(s2_1) > T) .* s2_1;

% (3) Detection of beginning and end indices of artifacts
% FIX: initialise q1 to zeros so it always exists even if the loop
% never assigns to it (i.e. when no samples exceed the threshold)
q1 = zeros(1, length(s2_2));

for i = 1:length(s2_2)
    if i < length(s2_2)
        if ((s2_2(i) == 0) && ((s2_2(i+1) - s2_2(i)) > 0))
            q1(i) = i;
        elseif ((s2_2(i+1) == 0) && ((s2_2(i) - s2_2(i+1)) > 0))
            q1(i) = i;
        end
    end
end

d     = find(q1 > 0);
A_Idx = q1(d);


%__________________________________________________________________________

function [y] = MAReconstruction(segments,x_n)

x_n;
segmentsNEU = segments;

for i = 2:2:length(segments)
    segmentsNEU{2,i} = x_n{i};
end

for i = 2:length(segmentsNEU)
    if length(segmentsNEU{2,i-1}) <= 30
        a = mean(segmentsNEU{2,i-1}(1:end));
        if length(segmentsNEU{2,i}) <= 30
            b = mean(segmentsNEU{2,i}(1:end));
        elseif ((length(segmentsNEU{2,i}) > 30) && (length(segmentsNEU{2,i}) < 200))
            b = mean(segmentsNEU{2,i}(1:30));
        else
            b = mean(segmentsNEU{2,i}(1:round(0.1*length(segmentsNEU{2,i}))));
        end
    elseif ((length(segmentsNEU{2,i-1}) > 30) && (length(segmentsNEU{2,i-1}) < 200))
        a = mean(segmentsNEU{2,i-1}(end-30:end));
        if length(segmentsNEU{2,i}) <= 30
            b = mean(segmentsNEU{2,i}(1:end));
        elseif ((length(segmentsNEU{2,i}) > 30) && (length(segmentsNEU{2,i}) < 200))
            b = mean(segmentsNEU{2,i}(1:30));
        else
            b = mean(segmentsNEU{2,i}(1:round(0.1*length(segmentsNEU{2,i}))));
        end
    else
        a = mean(segmentsNEU{2,i-1}(end-round(0.1*length(segmentsNEU{2,i-1})):end));
        if length(segmentsNEU{2,i}) <= 30
            b = mean(segmentsNEU{2,i}(1:end));
        elseif ((length(segmentsNEU{2,i}) > 30) && (length(segmentsNEU{2,i}) < 200))
            b = mean(segmentsNEU{2,i}(1:30));
        else
            b = mean(segmentsNEU{2,i}(1:round(0.1*length(segmentsNEU{2,i}))));
        end
    end
    D = b - a;
    c = segmentsNEU{2,i} - D;
    segmentsNEU{2,i} = c;
end

y = [];
for i = 1:length(segmentsNEU)
    y = [y; segmentsNEU{2,i}];
end


%__________________________________________________________________________

function [x_n] = MARemoval(segments,alpha)

for i = 2:2:length(segments)
    if length(segments{2,i}) > 4
        S = smooth(segments{2,i}, alpha, 'loess');
        x_S(i) = {S};
        x_s = segments{2,i} - interpft(x_S{i}, length(segments{2,i}));
        x_n(i) = {x_s};
    else
        x_n(i) = {segments{2,i}};
    end
end


%__________________________________________________________________________

function [segments] = MASegmentation(x,A_Idx)

% (1) Add 0 to the beginning of the vector with segmentation indices
A_Idx = A_Idx(end:-1:1);
A_Idx(length(A_Idx)+1) = 0;
A_Idx = A_Idx(end:-1:1);

% (2) Segmentation
for i = 1:length(A_Idx)-1
    str = num2str(i);
    seg = 'segment_';
    segments(i).number = strcat(seg,str);
    segments(i).data = x(A_Idx(i)+1:A_Idx(i+1));
end

str = num2str(length(A_Idx));
seg = 'segment_';
segments(length(A_Idx)).number = strcat(seg,str);
segments(length(A_Idx)).data = x(A_Idx(length(A_Idx))+1:end);

segments.number;
segments.data;
segments = struct2cell(segments);


%%_Subsubfunctions_________________________________________________________

function [y1] = MovStd(x,k)
%__________________________________________________________________________
% Function to calculate the moving standard deviation.
%
% INPUT
% x:    input signal
% k:    half of the centered window length (w = 1 + 2*k)
%__________________________________________________________________________

y1 = NaN(length(x),1);
for i = k+1:length(x)-k
    y1(i) = std(x(i-k:i+k));
end
