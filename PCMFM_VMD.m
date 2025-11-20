% Enhanced PCM-FM Telemetry System with Intelligent VMD Mode Selection
clear all; close all; clc;

%% Parameters (no fixed seed - random bitstream each run)
bit_rate = 10e3;            % 10 kbps
Tb = 1/bit_rate;            % Bit duration
fc = 70e6;                  % Carrier frequency (70 MHz)
fs = 280e6;                 % Sampling frequency (4x carrier, Nyquist compliant)
num_bits = 10;              % Number of bits to visualize
delta_f = 220e3;            % Frequency deviation for FM (100 kHz for 70 MHz carrier)

%% Generate Random Binary Message
message_bits = randi([0 1], 1, num_bits);
fprintf('Message bits: %s\n', num2str(message_bits));

%% PCM Signal Generation (NRZ)
samples_per_bit = round(Tb * fs);
total_samples = num_bits * samples_per_bit;
t = linspace(0, num_bits*Tb, total_samples);
pcm_signal = [];

for i = 1:num_bits
    if message_bits(i) == 1
        pcm_signal = [pcm_signal ones(1, samples_per_bit)];
    else
        pcm_signal = [pcm_signal -ones(1, samples_per_bit)];
    end
end

% Ensure same length
pcm_signal = pcm_signal(1:length(t));
t = t(1:length(pcm_signal));

%% FM Modulation (Frequency Modulation)
integral_signal = cumsum(pcm_signal) / fs;
fm_signal = cos(2*pi*fc*t + 2*pi*delta_f*integral_signal);

%% Add Chirp Interference
chirp_start_freq = 65e6;    % Start below carrier
chirp_end_freq = 75e6;      % End above carrier
chirp_signal = 0.3 * chirp(t, chirp_start_freq, t(end), chirp_end_freq);

%% Add AWGN Noise
SNR_dB = 5;
combined_signal = fm_signal + chirp_signal;
noisy_fm = awgn(combined_signal, SNR_dB, 'measured');

%% VMD Parameters and Denoising
K = 8;                      % More modes for higher frequency
alpha = 2000;               % Higher alpha for 70 MHz carrier
tau = 0;                    % Noise tolerance
DC = 0;                     % No DC component
init = 1;                   % Initialize omegas uniformly
tol = 1e-7;                 % Convergence tolerance

fprintf('Applying VMD denoising...\n');
[u, ~, omega] = VMD(noisy_fm, alpha, tau, K, DC, init, tol);

% Ensure omega is a column vector
omega = omega(:);

%% Intelligent Mode Selection - Enhanced
% Method 1: Correlation with original FM signal
correlations = zeros(K, 1);
for i = 1:K
    corr_matrix = corrcoef(u(i, :), fm_signal);
    correlations(i) = abs(corr_matrix(1, 2));
end

fprintf('\nMode correlations with original signal:\n');
disp(correlations');
fprintf('Mode center frequencies (Hz):\n');
disp((omega * fs)');

% Method 2: Energy-based selection
energies = sum(u.^2, 2);
energy_ratios = energies / sum(energies) * 100;
fprintf('Mode energy ratios (%%):\n');
disp(energy_ratios');

% Method 3: Frequency-based selection
freq_distances = abs(omega * fs - fc);
fprintf('Frequency distance from carrier (Hz):\n');
disp(freq_distances');

%% Score-based Mode Selection
scores = zeros(K, 1);
for i = 1:K
    % Normalize metrics to 0-1 range
    corr_score = correlations(i);
    energy_score = min(energy_ratios(i) / 50.0, 1.0);
    freq_score = max(0.0, 1.0 - freq_distances(i) / (10e6));  % 10 MHz threshold for 70 MHz
    
    % Combined score with weights
    scores(i) = 0.5 * corr_score + 0.3 * energy_score + 0.2 * freq_score;
end

fprintf('Mode selection scores:\n');
disp(scores');

% Select top modes by score (more modes for high frequency)
num_modes_to_select = 4;  % Use 4 modes for 70 MHz carrier
[~, sorted_indices] = sort(scores, 'descend');
selected_modes = sort(sorted_indices(1:num_modes_to_select));

fprintf('\nSelected modes for reconstruction: %s\n', num2str(selected_modes'));
fprintf('Selected mode scores: %s\n', num2str(scores(selected_modes)'));

% Reconstruct signal from selected modes
denoised_signal = sum(u(selected_modes, :), 1);

%% FM Demodulation - Enhanced with Hilbert Transform
% Hilbert transform based demodulation
analytic_signal = hilbert(denoised_signal);
instantaneous_phase = unwrap(angle(analytic_signal));
instantaneous_freq = diff(instantaneous_phase) / (2*pi) * fs;

% Normalize and center the frequency
fm_demod_hilbert = instantaneous_freq - mean(instantaneous_freq);
fm_demod_hilbert = [fm_demod_hilbert(1) fm_demod_hilbert];

% Design Butterworth low-pass filter
cutoff_freq = bit_rate * 2;
[b, a] = butter(4, cutoff_freq/(fs/2), 'low');
fm_demod = filtfilt(b, a, fm_demod_hilbert);

% Normalize demodulated signal
if max(abs(fm_demod)) > 0
    fm_demod = fm_demod / max(abs(fm_demod));
end

% Additional smoothing
window_size = max(1, floor(samples_per_bit / 10));
if window_size > 1
    fm_demod = conv(fm_demod, ones(1, window_size)/window_size, 'same');
end

%% Bit Decision - Enhanced with Adaptive Threshold
received_bits = zeros(1, num_bits);
bit_values = zeros(1, num_bits);

for i = 1:num_bits
    start_idx = (i-1) * samples_per_bit + 1;
    end_idx = min(i * samples_per_bit, length(fm_demod));
    bit_segment = fm_demod(start_idx:end_idx);
    
    % Use median for robustness
    bit_values(i) = median(bit_segment);
end

% Adaptive threshold
threshold = mean(bit_values);

for i = 1:num_bits
    if bit_values(i) > threshold
        received_bits(i) = 1;
    else
        received_bits(i) = 0;
    end
end

fprintf('Bit values: %s\n', num2str(bit_values));
fprintf('Adaptive threshold: %.4f\n', threshold);
fprintf('Received bits: %s\n', num2str(received_bits));

bit_errors = sum(message_bits ~= received_bits);
ber = bit_errors / num_bits * 100;
fprintf('Bit Error Rate: %.2f%%\n', ber);

%% Visualization - Main Signal Processing Chain
figure('Position', [100 100 1200 900]);

% Plot 1: Original Message Signal
subplot(4,1,1);
time_bits = (0:num_bits) * Tb;
pcm_steps = [pcm_signal(1) pcm_signal(1:samples_per_bit:end)];
stairs(time_bits, pcm_steps, 'b', 'LineWidth', 2);
grid on;
xlim([0 num_bits*Tb]);
ylim([-1.5 1.5]);
xlabel('Time (s)');
ylabel('Amplitude');
title('Original Message Signal', 'FontSize', 12, 'FontWeight', 'bold');

% Plot 2: Carrier Frequency Signal
subplot(4,1,2);
plot(t, fm_signal, 'b', 'LineWidth', 0.5);
grid on;
xlim([0 num_bits*Tb]);
ylim([-1.2 1.2]);
xlabel('Time (s)');
ylabel('Carrier (V)');
title('Carrier Frequency Signal', 'FontSize', 12, 'FontWeight', 'bold');

% Plot 3: Frequency Modulated Signal with Interference
subplot(4,1,3);
plot(t, noisy_fm, 'b', 'LineWidth', 0.5);
grid on;
xlim([0 num_bits*Tb]);
ylim([-1.5 1.5]);
xlabel('Time (s)');
ylabel('Amplitude');
title('Frequency Modulated Signal (with Chirp + AWGN)', 'FontSize', 12, 'FontWeight', 'bold');

% Plot 4: VMD Denoised Signal with Demodulated Output
subplot(4,1,4);
plot(t, denoised_signal, 'b', 'LineWidth', 0.5, 'DisplayName', 'Denoised');
hold on;
t_demod = t(1:length(fm_demod));
plot(t_demod, fm_demod * 0.5, 'r', 'LineWidth', 1, 'DisplayName', 'Demodulated');
hold off;
grid on;
xlim([0 num_bits*Tb]);
ylim([-1.5 1.5]);
xlabel('Time (s)');
ylabel('Amplitude');
title('VMD Denoised Signal + Demodulated Output', 'FontSize', 12, 'FontWeight', 'bold');
legend('Location', 'best');

%% Visualization - VMD Modes
figure('Position', [100 100 1200 1000]);
for i = 1:K
    subplot(K, 1, i);
    if ismember(i, selected_modes)
        plot(t, u(i, :), 'g', 'LineWidth', 1.0);
        set(gca, 'Color', [0.94 1 0.94]); % Light green background
        title_str = sprintf('Mode %d (f=%.2fMHz, E=%.1f%%, Corr=%.3f, Score=%.3f) ✓ SELECTED', ...
            i, omega(i)*fs/1e6, energy_ratios(i), correlations(i), scores(i));
    else
        plot(t, u(i, :), 'b', 'LineWidth', 0.5);
        title_str = sprintf('Mode %d (f=%.2fMHz, E=%.1f%%, Corr=%.3f, Score=%.3f)', ...
            i, omega(i)*fs/1e6, energy_ratios(i), correlations(i), scores(i));
    end
    xlim([0 num_bits*Tb]);
    ylabel('Amplitude');
    title(title_str, 'FontSize', 9);
    grid on;
    if i == K
        xlabel('Time (s)');
    end
end
sgtitle('VMD Decomposition - Individual Modes (Selected modes highlighted)', ...
    'FontSize', 14, 'FontWeight', 'bold');

%% Visualization - Mode Selection Analysis
figure('Position', [100 100 1200 800]);

% Prepare colors for bars
bar_colors = zeros(K, 3);
for i = 1:K
    if ismember(i, selected_modes)
        bar_colors(i, :) = [0 1 0]; % Green
    else
        bar_colors(i, :) = [0 0 1]; % Blue
    end
end

% Plot 1: Mode Correlations
subplot(2, 2, 1);
bar(1:K, correlations, 'FaceColor', 'flat', 'CData', bar_colors);
hold on;
yline(0.2, 'r--', 'LineWidth', 1.5, 'Label', 'Threshold=0.2');
hold off;
xlabel('Mode Number');
ylabel('Correlation');
title('Mode Correlation with Original Signal');
grid on;

% Plot 2: Mode Energies
subplot(2, 2, 2);
bar(1:K, energy_ratios, 'FaceColor', 'flat', 'CData', bar_colors);
hold on;
yline(5, 'r--', 'LineWidth', 1.5, 'Label', 'Threshold=5%');
hold off;
xlabel('Mode Number');
ylabel('Energy (%)');
title('Mode Energy Distribution');
grid on;

% Plot 3: Mode Center Frequencies
subplot(2, 2, 3);
bar(1:K, omega*fs/1e6, 'FaceColor', 'flat', 'CData', bar_colors);  % Display in MHz
hold on;
yline(fc/1e6, 'r--', 'LineWidth', 1.5, 'Label', sprintf('Carrier=%.1fMHz', fc/1e6));
hold off;
xlabel('Mode Number');
ylabel('Frequency (MHz)');
title('Mode Center Frequencies');
grid on;

% Plot 4: Frequency Distance from Carrier
subplot(2, 2, 4);
bar(1:K, freq_distances/1e6, 'FaceColor', 'flat', 'CData', bar_colors);  % Display in MHz
hold on;
yline(10, 'r--', 'LineWidth', 1.5, 'Label', 'Threshold=10MHz');
hold off;
xlabel('Mode Number');
ylabel('Distance (MHz)');
title('Frequency Distance from Carrier');
grid on;

sgtitle('VMD Mode Selection Analysis', 'FontSize', 14, 'FontWeight', 'bold');

fprintf('\nSimulation completed successfully!\n');

%% VMD Function Implementation
function [u, u_hat, omega] = VMD(signal, alpha, tau, K, DC, init, tol)
    % Variational Mode Decomposition
    
    % Prepare signal
    signal = signal(:)';  % Ensure row vector
    T = length(signal);
    
    % Mirroring for better boundary conditions
    f_mirror = [signal(floor(T/2):-1:1), signal, signal(T:-1:floor(T/2)+1)];
    T = length(f_mirror);
    
    % Frequency domain setup
    freqs = (0:T-1)/T - 0.5;
    
    % Initialize variables
    u_hat = zeros(K, T);
    omega = zeros(K, 1);
    lambda_hat = zeros(1, T);
    
    % Initialize omegas
    if init == 1
        for k = 1:K
            omega(k) = (0.5/K)*(k-1);
        end
    end
    
    % Main VMD loop
    n = 0;
    uDiff = tol + eps;
    
    % FFT of signal
    f_hat = fftshift(fft(f_mirror));
    f_hat_plus = f_hat;
    f_hat_plus(1:floor(T/2)) = 0;
    
    while (uDiff > tol && n < 500)
        % Update modes
        u_hat_old = u_hat;
        
        for k = 1:K
            % Update mode spectrum
            sum_uk = sum(u_hat, 1) - u_hat(k, :) + lambda_hat/2;
            u_hat(k, :) = (f_hat_plus - sum_uk) ./ (1 + alpha*(freqs - omega(k)).^2);
            
            % Update center frequency
            omega(k) = sum(freqs .* abs(u_hat(k, :)).^2) / sum(abs(u_hat(k, :)).^2);
        end
        
        % Update Lagrange multiplier
        lambda_hat = lambda_hat + tau*(sum(u_hat, 1) - f_hat_plus);
        
        % Check convergence
        n = n + 1;
        uDiff = eps;
        for k = 1:K
            uDiff = uDiff + 1/T * (u_hat(k, :) - u_hat_old(k, :)) * (u_hat(k, :) - u_hat_old(k, :))';
        end
        uDiff = abs(uDiff);
    end
    
    % Extract modes
    N = length(signal);
    u = zeros(K, N);
    for k = 1:K
        u_temp = real(ifft(ifftshift(u_hat(k, :))));
        u_temp = u_temp(floor(T/4)+1:floor(T/4)+N);
        u(k, :) = u_temp(1:N);
    end
end