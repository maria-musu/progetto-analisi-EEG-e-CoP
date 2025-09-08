% In this code we inted to analyze the EEG signal and the CoP signal to
% assess postural stability. Participant is one healthy adult recorded in 
% quiet upright standing on a foam surface with eyes closed before (T0) and
% after (T1) a treatment. Participant is instructed to keep the feet position 
% parallel and at shoulder width. EEG data are recorded using a high-density 
% EEG system (64 channels) and CoP sway is recorded using a force
% platform. The sampling rate is 500 Hz for EEG data and 1000 Hz for CoP data

clc
clear
close all

%% 1 Load the filtered EEG data

eeg_T0=load("EEG_AIS01_foamCE_T0.mat"); % Loading of EEG_T0 data
eeg_T2=load("EEG_AIS01_foamCE_T2.mat"); % Loading of EEG_T2 data
fs=500;                                 % Sampling frequency of the EEG
dati_0=eeg_T0.dati';                    % Matlab works per columns, EEGlab per rows
dati_2=eeg_T2.dati';

%% 2 Compute the average spectrum
% Initialisation of variables
L_0 = size(dati_0,1); % number of samples
L_2 = size(dati_2,1);

f_0 = fs*(0:(L_0/2))/L_0; % frequency vectors normalised to fs
f_2 = fs*(0:(L_2/2))/L_2;

window = fs; % window size
% La finestra utilizzata per l'analisi ha una lunghezza di fs, ovvero 1 secondo 
% (500 campioni, visto che fs = 500 Hz).

noverlap = 0.5*window; % overlap between windows
%La sovrapposizione tra le finestre successive è impostata al 50%, 
% cioè ogni finestra si sovrappone alla precedente per metà della sua lunghezza. 
% Questo aiuta a ridurre la varianza nella stima dello spettro.

% Calculation of power spectrum before and after treatment
[pxx_0,f_0] = pwelch(dati_0,window,noverlap,f_0,fs);
[pxx_2,f_2] = pwelch(dati_2,window,noverlap,f_2,fs);

% Average spectrum plot
figure
subplot(121)
plot(f_0,pxx_0)
xlim([0 30])
ylim([0 15])
xlabel('Frequency (Hz)')
ylabel('\mu V ^2 /Hz')
title('Average spectrum - T0')
subplot(122)
plot(f_2,pxx_2)
xlim([0 30])
ylim([0 15])
xlabel('Frequency (Hz)')
ylabel('\mu V ^2 /Hz')
title('Average spectrum - T2')

%% 3 Compute the absolute and the relative power spectra in the canonical EEG frequency bands
freq_bands = [1 4; 4 8; 8 13; 14 24]; % Hz
band_names = {'Delta', 'Theta', 'Alpha', 'Beta'};

abs_power_0 = zeros(size(dati_0, 2), length(band_names)); % Initialization of variables
rel_power_0 = zeros(size(dati_0, 2), length(band_names));
abs_power_2 = zeros(size(dati_2, 2), length(band_names));
rel_power_2 = zeros(size(dati_2, 2), length(band_names));

% Before treatment
for ch = 1:size(dati_0,2)  
    % Find the extremes of the complete frequency range
    f_min = find(f_0 >= 1, 1, 'first');  
    f_max = find(f_0 >= 24, 1, 'first');   

    % Calculates the total power over the entire frequency range
    tot_power_0 = trapz(f_0(f_min:f_max), pxx_0(f_min:f_max, ch));

    for i = 1:length(band_names)
        % Find specific band indices
        f1 = find(f_0 >= freq_bands(i, 1), 1, 'first');  
        f2 = find(f_0 >= freq_bands(i, 2), 1, 'first');   

        % Calculates the absolute power in the selected band
        abs_power_0(ch, i) = trapz(f_0(f1:f2), pxx_0(f1:f2, ch));

        % Calculates the relative power with respect to the entire interval
        rel_power_0(ch, i) = abs_power_0(ch, i) / tot_power_0;
    end 
end

% After treatment
for ch = 1:size(dati_2,2)  
    f_min = find(f_2 >= 1, 1, 'first');  
    f_max = find(f_2 >= 24, 1, 'first');   

    tot_power_2 = trapz(f_2(f_min:f_max), pxx_2(f_min:f_max, ch));

    for i = 1:length(band_names)
        f1 = find(f_2 >= freq_bands(i, 1), 1, 'first');  
        f2 = find(f_2 >= freq_bands(i, 2), 1, 'first');   
        abs_power_2(ch, i) = trapz(f_2(f1:f2), pxx_2(f1:f2, ch));
        rel_power_2(ch, i) = abs_power_2(ch, i) / tot_power_2;
    end 
end

%% 4 Visualization of the relative power spectra values for each channel through the eeglab function topoplot
eeglab
chanlocs = readlocs('channel_location_61antneuro.ced');

EEG_0 = pop_loadset('filename', 'EEG_0.set'); 
figure
for i=1:size(rel_power_0,2)
    subplot(1,4,i)
    topoplot(rel_power_0(:,i), chanlocs,'style','both','electrodes','labelpoint');
    colorbar;
    clim([0 0.4])
    colormap('jet');
    title(band_names{i})
end

EEG_2 = pop_loadset('filename', 'EEG_2.set');
figure
for i=1:size(rel_power_2,2)
    subplot(1,4,i)
    topoplot(rel_power_2(:,i), chanlocs, 'style','both','electrodes','labelpoint');
    colorbar;
    clim([0 0.4])
    colormap('jet')
    title(band_names{i})
end

%% 5 Compute Higuchi fractal measure for all the electrodes and visualize its topographical distribution
kmax = 75; % maximum value of k for which the relationship between log(L(k)) and log(k) is linear
klin = 6; % maximum value of k considered in the calculation of the curve L(k)

segment_length = 4 * fs; % Segment length in samples (4 seconds)

num_segments_0 = floor(size(dati_0, 1) / segment_length); % Number of segments for data_0
num_segments_2 = floor(size(dati_2, 1) / segment_length); % Number of segments for data_2

% Initializing the matrices for the results
Higuchi_0_segments = zeros(num_segments_0, size(dati_0, 2));
Higuchi_2_segments = zeros(num_segments_2, size(dati_2, 2));

% Calculating the Higuchi fractal measure for each segment of dati_0
for seg = 1:num_segments_0 
    start_idx = (seg - 1) * segment_length + 1;
    end_idx = seg * segment_length;
    
    segments_0 = dati_0(start_idx:end_idx, :);
    
    % Calculating the Higuchi fractal measure for the segment
    Higuchi_values_0 = featuresExtraction2(segments_0', klin, kmax);
    Higuchi_0_segments(seg, :) = Higuchi_values_0';
end
% Calculating the average of the Higuchi fractal measures for all segments
Higuchi_0_mean = mean(Higuchi_0_segments, 1);

% Calculating the Higuchi fractal measure for each segment of dati_2
for seg = 1:num_segments_2
    start_idx = (seg - 1) * segment_length + 1;
    end_idx = seg * segment_length;
    
    segments_2 = dati_2(start_idx:end_idx, :); 
    
    Higuchi_values_2 = featuresExtraction2(segments_2', klin, kmax);
    Higuchi_2_segments(seg, :) = Higuchi_values_2';
end

Higuchi_2_mean = mean(Higuchi_2_segments, 1);

% Plot of average topographic distribution
figure;
subplot(1,2,1)
topoplot(Higuchi_0_mean, chanlocs, 'maplimits', [1 1.05]);
colorbar;
title('Higuchi Fractal Dimension Media - T0');

subplot(1,2,2)
topoplot(Higuchi_2_mean, chanlocs, 'maplimits', [1 1.05]);
colorbar;
title('Higuchi Fractal Dimension Media - T2');

%% 6
% Load the CoP data (of the same subject) and apply pre-processing steps: filtering (low-pass at 10 Hz) 
% and detrending (check detrend.m function). Select the central 60 s of the signal

% Loading data 
CoP_0 = load("CoP_AIS01_foamCE_T0.mat");
CoP_2 = load("CoP_AIS01_foamCE_T2.mat");
fs_CoP = 1000;  % Sampling frequency [Hz]

% CoP data extraction
dati_0_ML = CoP_0.CoP(:,1);
dati_0_AP = CoP_0.CoP(:,2);
dati_2_ML = CoP_2.CoP(:,1);
dati_2_AP = CoP_2.CoP(:,2);

% Number of samples
num_campioni_0_ML = length(dati_0_ML);
num_campioni_2_ML = length(dati_2_ML);

% Converting samples to time (seconds)
tempo_0 = (0:num_campioni_0_ML-1) / fs_CoP;
tempo_2 = (0:num_campioni_2_ML-1) / fs_CoP;

% Plot of raw data before and after treatment in both the ML and AP directions
figure
subplot(221)
plot(tempo_0, dati_0_ML)
xlabel('Time [s]')
ylabel('Amplitude [mm]')
xlim([0 max(tempo_0)])
ylim([160 260])
title('Raw Data ML pre-treatment')

subplot(222)
plot(tempo_0, dati_0_AP)
xlabel('Time [s]')
ylabel('Amplitude [mm]')
xlim([0 max(tempo_0)])
ylim([220 360])
title('Raw Data AP pre-treatment')

subplot(223)
plot(tempo_2, dati_2_ML)
xlabel('Time [s]')
ylabel('Amplitude [mm]')
xlim([0 max(tempo_2)])
ylim([160 260])
title('Raw Data ML post-treatment')

subplot(224)
plot(tempo_2, dati_2_AP)
xlabel('Time [s]')
ylabel('Amplitude [mm]')
xlim([0 max(tempo_2)])
ylim([220 360])
title('Raw Data AP post-treatment')

%% Data's pre-processing

fc = 10; % % Cutoff frequency for the low-pass filter
order=4; % Order

% Creation of the 4th order Butterworth filter
[b, a] = butter(order, fc/(fs_CoP / 2), 'low');

% Application of the filter to the X (ML) and Y (AP) components of the CoP of pre-processed data
cop_0_filteredX = filter(b, a, CoP_0.CoP(:,1));  % Filtro per CoP in X
cop_0_filteredY = filter(b, a, CoP_0.CoP(:,2));  % Filtro per CoP in Y

% Detrending of the signal before treatment 
cop_0_detrendingX = detrend(cop_0_filteredX);  % Remove the trend from signal X
cop_0_detrendingY = detrend(cop_0_filteredY);  % Remove the trend from signal Y

% Calculation of the number of samples corresponding to 60 seconds
num_samples_60s = 60 * fs_CoP;  % 60 seconds * sampling frequency 

% Calculation of the central index of the signal 
center_index_0 = floor(length(cop_0_detrendingX) / 2);

% Calculation of the indices to select the central 60 seconds
start_index_0 = center_index_0 - floor(num_samples_60s / 2);
end_index_0 = start_index_0 + num_samples_60s - 1;

% Selection of the 60-second segment from the signal
CoP_segment0_X = cop_0_detrendingX(start_index_0:end_index_0);
CoP_segment0_Y = cop_0_detrendingY(start_index_0:end_index_0);

% Creation of the time vector
time_vector_0 = (start_index_0:end_index_0) / fs_CoP;

% Visualization of the filtered, detrended, and segmented signal
figure
subplot(211);
plot(time_vector_0, CoP_segment0_X, 'DisplayName', 'CoP X (Filtered & Detrended)');
title('CoP Signal - X components (60s segment)');
xlabel('Time [s]');
xlim([start_index_0/fs_CoP end_index_0/fs_CoP]);
ylim([-50 50])
ylabel('CoP position');
hold on;
subplot(212)
plot(time_vector_0, CoP_segment0_Y, 'DisplayName', 'CoP Y (Filtered & Detrended)');
title('CoP Signal - Y components (60s segment)');
xlabel('Time [s]');
xlim([start_index_0/fs_CoP end_index_0/fs_CoP]);
ylim([-50 50])
ylabel('CoP position');

%% After treatment
% Application of the filter to the X and Y components of the CoP
cop_2_filteredX = filter(b, a, CoP_2.CoP(:,1)); 
cop_2_filteredY = filter(b, a, CoP_2.CoP(:,2));  

% Detrending of the signal after treatment 
cop_2_detrendingX = detrend(cop_2_filteredX); 
cop_2_detrendingY = detrend(cop_2_filteredY);  

% Calculation of the central index of the signal
center_index_2 = floor(length(cop_2_detrendingX) / 2);

% Calculation of the indices to select the central 60 seconds
start_index_2 = center_index_2 - floor(num_samples_60s / 2);
end_index_2 = start_index_2 + num_samples_60s - 1;

% Selection of the 60-second segment from the signal
CoP_segment2_X = cop_2_detrendingX(start_index_2:end_index_2);
CoP_segment2_Y = cop_2_detrendingY(start_index_2:end_index_2);

% Creation of the time vector
time_vector_2 = (start_index_2:end_index_2) / fs_CoP;

% Visualization of the filtered, detrended, and segmented signal
figure
subplot(2, 1, 1);
plot(time_vector_2, CoP_segment2_X, 'DisplayName', 'CoP X (Filtered & Detrended)');
title('CoP Signal - X components (60s segment)');
xlabel('Time [s]');
ylabel('CoP position');
xlim([start_index_2/fs_CoP end_index_2/fs_CoP]);
ylim([-50 50])
hold on;
subplot(212)
plot(time_vector_2, CoP_segment2_Y, 'DisplayName', 'CoP Y (Filtered & Detrended)');
title('CoP Signal - Y components (60s segment)');
xlabel('Time [s]');
xlim([start_index_2/fs_CoP end_index_2/fs_CoP]);
ylim([-50 50])
ylabel('CoP position');

%%  7.1 After treatment
% Compute the following parameters: 
% - average distance of the CoP from the centre of the trajectory in the mediolateral (ML) and 
% anteroposterior (AP) directions
% - standard deviation of the trajectory in the ML and AP directions
% Bioengineering for Neurorehabilitation A.A. 2024-2025 
% - maximum distance between two stabilogram points in the ML and AP directions
% - sway length in ML, AP directions and in both directions
% - average velocity in ML, AP directions and in both directions
% - area of the ellipse enclosing 95% of the points of the CoP trajectory 

% Calculation of the average distance from the trajectory in the ML (X) 
% and AP (Y) directions
center_X_0=mean(CoP_segment0_X);
center_Y_0=mean(CoP_segment0_Y);

mean_dist_ML=mean(abs(CoP_segment0_X-center_X_0));
mean_dist_AP=mean(abs(CoP_segment0_Y-center_Y_0));

% Calculation of the standard deviation of the trajectory in the ML 
% and AP directions
rms_ML=std(CoP_segment0_X);
rms_AP=std(CoP_segment0_Y);

% Maximum distance between two stabilogram points in ML and AP direction [mm]
max_distance_ML = max(CoP_segment0_X) - min(CoP_segment0_X);
max_distance_AP = max(CoP_segment0_Y) - min(CoP_segment0_Y);

%Sum of distances between consecutive points in ML, AP directions 
% and in both directions [mm]
sway_length_ML = sum(abs(diff(CoP_segment0_X)));
sway_length_AP = sum(abs(diff(CoP_segment0_Y)));
sway_length_total = sum(sqrt(diff(CoP_segment0_X).^2 + diff(CoP_segment0_Y).^2));

% Average velocity in ML, AP directions and in both directions [mm/s]
avg_velocity_ML = sway_length_ML / (length(CoP_segment0_X) / fs_CoP);
avg_velocity_AP = sway_length_AP / (length(CoP_segment0_Y) / fs_CoP);
avg_velocity_total = sway_length_total / (length(CoP_segment0_X) / fs_CoP);

% Compute area of the ellipse enclosing 95% of the points of the CoP trajectory
[area, translated_ellipse]=ellipseArea(CoP_segment0_X,CoP_segment0_Y);

%% 8.1 Pre treatment

% Plot the CoP statokinesiogram and the ellipse enclosing 95 per cent of 
% the points of the CoP trajectory.
figure
scatter(CoP_segment0_X, CoP_segment0_Y, 'k.');
hold on;

% Plot of the ellipse (shifted)
plot(translated_ellipse(1,:), translated_ellipse(2,:),'r-','LineWidth',2);
title('CoP trajectory')
xlabel('ML displacement (mm)')
ylabel('AP displacement (mm)')
xlim([-60 60]);
ylim([-60 60]);
legend('Original trajectory','Confidence ellipse')


%% 7.2 Post Treatment 

% Calculation of the average distance from the trajectory in the ML (X) and AP (Y) directions
center_X_2=mean(CoP_segment2_X);
center_Y_2=mean(CoP_segment2_Y);

mean_dist_ML_2=mean(abs(CoP_segment2_X-center_X_2));
mean_dist_AP_2=mean(abs(CoP_segment2_Y-center_Y_2));

% Calculation of the standard deviation of the trajectory in the ML and AP directions
rms_ML_2=std(CoP_segment2_X);
rms_AP_2=std(CoP_segment2_Y);

% Maximum distance between two stabilogram points in ML and AP direction [mm]
max_distance_ML_2 = max(CoP_segment2_X) - min(CoP_segment2_X);
max_distance_AP_2 = max(CoP_segment2_Y) - min(CoP_segment2_Y);

% Sum of distances between consecutive points in ML, AP directions and in both directions [mm]
sway_length_ML_2 = sum(abs(diff(CoP_segment2_X)));
sway_length_AP_2 = sum(abs(diff(CoP_segment2_Y)));
sway_length_total_2 = sum(sqrt(diff(CoP_segment2_X).^2 + diff(CoP_segment2_Y).^2));

% Average velocity in ML, AP directions and in both directions [mm/s]
avg_velocity_ML_2 = sway_length_ML_2 / (length(CoP_segment2_X) / fs_CoP);
avg_velocity_AP_2 = sway_length_AP_2 / (length(CoP_segment2_Y) / fs_CoP);
avg_velocity_total_2 = sway_length_total_2 / (length(CoP_segment2_X) / fs_CoP);

% Compute area of the ellipse enclosing 95% of the points of the CoP trajectory
[area_2, translated_ellipse_2]=ellipseArea(CoP_segment2_X,CoP_segment2_Y);

%% 8.2 Post treatment 

% Plot the CoP statokinesiogram and the ellipse enclosing 95 per cent of the points of the CoP trajectory.
figure
scatter(CoP_segment2_X, CoP_segment2_Y, 'k.')
hold on;

% Plot of the ellipse (shifted)
plot(translated_ellipse_2(1,:), translated_ellipse_2(2,:), 'r-', 'LineWidth', 2)
title('CoP trajectory')
xlabel('ML displacement (mm)')
ylabel('AP displacement (mm)')
xlim([-60 60]);
ylim([-60 60]);
legend('Original trajectory','Confidence ellipse')


