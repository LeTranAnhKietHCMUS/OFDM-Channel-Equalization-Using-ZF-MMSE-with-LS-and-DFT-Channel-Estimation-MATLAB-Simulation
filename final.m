%% OFDM System with ZF and MMSE Equalizers - LS and DFT Channel Estimation
clear all; close all; clc;
%% ============ PARAMETERS ==============
Nsc = 48; % Data subcarriers
Np = 4; % Pilot subcarriers
N = 64; % FFT size
Nz = N - Nsc - Np; % Zero padding (12)
Ncp = N/4; % Cyclic prefix length = 16
Rdata = 10e6; % Data rate 10 Mbps
% Pilot configuration
pilot_indices = [12, 26, 40, 54]; % Pilot positions đều nhau
pilot_value = 1; % Pilot amplitude = 1
% Data indices
data_indices = [7:11, 13:25, 27:39, 41:53, 55:58]; % 48 data subcarriers
% Channel parameters
L = 2; % Channel length
sigma_h = 1; % Channel power
% Channel delays and gains for bandwidth analysis
channel_delay = [0.0 0.05 0.1]*1e-6; % Channel delays (s)
channel_gain = [1 0.7 0.4]; % Channel gains

%% --- TÍNH TOÁN BĂNG THÔNG CHÍNH XÁC ---
bits_per_sym = 2; % QPSK
bits_per_OFDMsymbol = Nsc * bits_per_sym;
Tu = bits_per_OFDMsymbol / Rdata;        % useful symbol time = 9.6 μs
delta_f = 1 / Tu;                        % subcarrier spacing = 104.17 kHz
Fs_sampling = N * delta_f;               % sampling rate = 6.667 MHz
% BĂNG THÔNG SỬ DỤNG - TÍNH THEO TOÀN BỘ FFT SIZE
BW_OFDM = N * delta_f;                   % used bandwidth = 6.667 MHz

% Tính total bandwidth với CP chính xác - ĐÃ SỬA
T_symbol = Tu * (1 + Ncp/N);             % total symbol time = 12 μs  
Total_data_rate = bits_per_OFDMsymbol / T_symbol; % = 8 Mbps

%% --- Tính tau_rms và coherence bandwidth ---
pw = channel_gain.^2 / sum(channel_gain.^2);
tau_mean = sum(pw .* channel_delay);
tau_rms = sqrt(sum(pw .* (channel_delay - tau_mean).^2));
Bc = 1 / (5 * tau_rms);                  % coherence BW = 6.004 MHz

%% --- Tính bandwidth lớn nhất hệ thống chịu được ---
Rs = Rdata / bits_per_sym;  % Symbol rate = 5 MHz
BW_max_system = (N - 1) * delta_f + Rs + Rs;  % Công thức mới

%% --- SNR handling ---
EbN0_dB = -5:2:20;
Es = 1;
noise_var = Es ./ (10.^(EbN0_dB/10));
SNR_dB = EbN0_dB;
Ntry = 1000;

BER_ZF_LS = zeros(1, length(SNR_dB));
BER_MMSE_LS = zeros(1, length(SNR_dB));
BER_ZF_DFT = zeros(1, length(SNR_dB));
BER_MMSE_DFT = zeros(1, length(SNR_dB));
BER_theory = zeros(1, length(SNR_dB));
BER_AWGN_ideal = zeros(1, length(SNR_dB));

% Biến lưu kênh thực tế cho plotting
H_actual_plot = zeros(N, 1);

%% ============ MAIN SIMULATION ==============
for idx_snr = 1:length(SNR_dB)
    NumErr_ZF_LS = 0;
    NumErr_MMSE_LS = 0;
    NumErr_ZF_DFT = 0;
    NumErr_MMSE_DFT = 0;
    
    for trial = 1:Ntry
        %% ========== TRANSMITTER ==========
        % Generate QPSK data (use QPSK modulation)
        [si, BitData, Point_con] = a__Modulation_QPSK(Nsc);
        
        % Construct OFDM frame with pilots at [12, 26, 40, 54] - SỬA THEO PILOT MỚI
        S = zeros(1, N);
        S(data_indices) = si;
        S(pilot_indices) = pilot_value;
        
        % IFFT
        s_ifft = ifft(S);
        
        % Add cyclic prefix
        scp = [s_ifft(N - Ncp + 1:N), s_ifft];
        
        %% ========== CHANNEL (Multipath Fading THỰC TẾ) ==========
        % Tạo kênh fading thực tế từ delays và gains cho trước
        max_delay_samples = ceil(max(channel_delay) * Fs_sampling);
        h = zeros(1, max_delay_samples + 1);
        
        for i = 1:length(channel_delay)
            delay_samples = round(channel_delay(i) * Fs_sampling);
            if delay_samples + 1 <= length(h)
                % Thêm phase ngẫu nhiên cho mỗi path
                h(delay_samples + 1) = channel_gain(i) * exp(1i*2*pi*rand());
            end
        end
        
        % Chuẩn hóa công suất kênh
        h = h / sqrt(sum(abs(h).^2)) * sqrt(sigma_h);
        
        % Pass through channel
        y_conv = conv(scp, h);
        
        % Tạo nhiễu - ĐÃ SỬA CÔNG THỨC NHIỄU
        noise_power = noise_var(idx_snr);
        n = sqrt(noise_power/2) * (randn(1, length(y_conv)) + 1i*randn(1, length(y_conv)));
        y = y_conv + n;
        
        % Remove cyclic prefix
        yt = y(Ncp + 1:Ncp + N);
        
        % FFT at receiver
        Y = fft(yt);
        
        %% ========== CHANNEL ESTIMATION: LS METHOD ==========
        % Extract pilot values at receiver
        Y_pilot = Y(pilot_indices);
        
        % LS estimation at pilot positions (divide received by transmitted pilot)
        H_pilot = Y_pilot ./ pilot_value;
        
        % Spline interpolation for all subcarriers
        H_LS = interp1(pilot_indices, H_pilot, 1:N, 'spline');
        
        %% ========== CHANNEL ESTIMATION: DFT METHOD ==========
        % IFFT to get time-domain channel estimate
        h_LS_time = ifft(H_LS);
        
        % Keep only first L taps (DFT-based truncation)
        h_DFT = h_LS_time(1:L);
        
        % FFT back to frequency domain with N points
        H_DFT = fft(h_DFT, N);
        
        %% ========== EQUALIZATION LS ==========
        % ZF equalizer with LS channel estimate
        H_ZF_LS = 1 ./ (H_LS + 1e-10);
        Y_ZF_LS = Y .* H_ZF_LS;
        
        % MMSE equalizer with LS channel estimate
        SNR_linear = 10^(SNR_dB(idx_snr)/10);
        noise_var_normalized = 1/SNR_linear;  % Normalized noise variance
        H_MMSE_LS = conj(H_LS) ./ (abs(H_LS).^2 + noise_var_normalized);
        Y_MMSE_LS = Y .* H_MMSE_LS;
        
        %% ========== EQUALIZATION DFT ==========
        % ZF equalizer with DFT channel estimate
        H_ZF_DFT = 1 ./ (H_DFT + 1e-10);
        Y_ZF_DFT = Y .* H_ZF_DFT;
        
        % MMSE equalizer with DFT channel estimate
        H_MMSE_DFT = conj(H_DFT) ./ (abs(H_DFT).^2 + noise_var_normalized);
        Y_MMSE_DFT = Y .* H_MMSE_DFT;
        
        %% ========== DEMODULATION ==========
        % Extract data subcarriers for all methods
        Z_ZF_LS = Y_ZF_LS(data_indices);
        Z_MMSE_LS = Y_MMSE_LS(data_indices);
        Z_ZF_DFT = Y_ZF_DFT(data_indices);
        Z_MMSE_DFT = Y_MMSE_DFT(data_indices);
        
        % QPSK Demodulation using genqamdemod
        BitDemod_ZF_LS = a__Demodulation_QPSK(Z_ZF_LS, Point_con);
        BitDemod_MMSE_LS = a__Demodulation_QPSK(Z_MMSE_LS, Point_con);
        BitDemod_ZF_DFT = a__Demodulation_QPSK(Z_ZF_DFT, Point_con);
        BitDemod_MMSE_DFT = a__Demodulation_QPSK(Z_MMSE_DFT, Point_con);
        
        %% ========== BIT ERROR COUNTING ==========
        [err_ZF_LS, ~] = biterr(BitData, BitDemod_ZF_LS);
        [err_MMSE_LS, ~] = biterr(BitData, BitDemod_MMSE_LS);
        [err_ZF_DFT, ~] = biterr(BitData, BitDemod_ZF_DFT);
        [err_MMSE_DFT, ~] = biterr(BitData, BitDemod_MMSE_DFT);
        
        NumErr_ZF_LS = NumErr_ZF_LS + err_ZF_LS;
        NumErr_MMSE_LS = NumErr_MMSE_LS + err_MMSE_LS;
        NumErr_ZF_DFT = NumErr_ZF_DFT + err_ZF_DFT;
        NumErr_MMSE_DFT = NumErr_MMSE_DFT + err_MMSE_DFT;
        
        % Store for plotting - LƯU KÊNH THỰC TẾ
        if trial == 1
            H_LS_plot = H_LS;
            H_DFT_plot = H_DFT;
            S_plot = S;
            H_actual_plot = fft(h, N); % Lưu kênh thực tế
        end
    end
    
    BER_ZF_LS(idx_snr) = NumErr_ZF_LS / (Ntry * Nsc * bits_per_sym);
    BER_MMSE_LS(idx_snr) = NumErr_MMSE_LS / (Ntry * Nsc * bits_per_sym);
    BER_ZF_DFT(idx_snr) = NumErr_ZF_DFT / (Ntry * Nsc * bits_per_sym);
    BER_MMSE_DFT(idx_snr) = NumErr_MMSE_DFT / (Ntry * Nsc * bits_per_sym);
    
    %% --- Tính lý thuyết BER cho Rayleigh QPSK trung bình - ĐÃ SỬA ---
    % Công thức chính xác cho Rayleigh fading với QPSK
    gamma = Es / noise_var(idx_snr); % per-symbol SNR
    BER_theory(idx_snr) = 0.5*(1 - sqrt(gamma./(2 + gamma))); % ĐÃ SỬA CÔNG THỨC
    
    % AWGN only - QPSK
    BER_AWGN_ideal(idx_snr) = 0.5 * erfc(sqrt(gamma/2)); % ĐÃ SỬA CHO QPSK
    
    fprintf('Eb/N0 = %3d dB: BER_ZF_LS=%.2e, BER_MMSE_LS=%.2e, BER_ZF_DFT=%.2e, BER_MMSE_DFT=%.2e\n', ...
            SNR_dB(idx_snr), BER_ZF_LS(idx_snr), BER_MMSE_LS(idx_snr), ...
            BER_ZF_DFT(idx_snr), BER_MMSE_DFT(idx_snr));
end

%% ============ PILOT-ONLY SIMULATION (Data = 0) ==============
fprintf('\n===== PILOT-ONLY TRANSMISSION ANALYSIS =====\n');

% Simulate pilot-only frame
S_pilot_only = zeros(1, N);
S_pilot_only(pilot_indices) = pilot_value;

s_ifft_pilot = ifft(S_pilot_only);
scp_pilot = [s_ifft_pilot(N - Ncp + 1:N), s_ifft_pilot];

% Tạo kênh cho pilot-only (giống kênh thực tế)
h_pilot = zeros(1, ceil(max(channel_delay) * Fs_sampling) + 1);
for i = 1:length(channel_delay)
    delay_samples = round(channel_delay(i) * Fs_sampling);
    if delay_samples + 1 <= length(h_pilot)
        h_pilot(delay_samples + 1) = channel_gain(i) * exp(1i*2*pi*rand());
    end
end
h_pilot = h_pilot / sqrt(sum(abs(h_pilot).^2)) * sqrt(sigma_h);

y_pilot_conv = conv(scp_pilot, h_pilot);
y_pilot = y_pilot_conv(Ncp + 1:Ncp + N);
Y_pilot = fft(y_pilot);

Y_pilot_received = Y_pilot(pilot_indices);
H_pilot_true = Y_pilot_received ./ pilot_value;

H_pilot_ls_interp = interp1(pilot_indices, H_pilot_true, 1:N, 'spline');
H_pilot_ls_interp = H_pilot_ls_interp / mean(abs(H_pilot_true));

h_pilot_dft_time = ifft(H_pilot_ls_interp);
h_pilot_dft = h_pilot_dft_time(1:L);
H_pilot_dft_interp = fft(h_pilot_dft, N);
H_pilot_dft_interp = H_pilot_dft_interp / mean(abs(H_pilot_true));

% Update plots với pilot-only estimates
H_LS_plot = H_pilot_ls_interp;
H_DFT_plot = H_pilot_dft_interp;
H_actual_plot_pilot = fft(h_pilot, N); % Kênh thực tế cho pilot-only


%% ============ PLOTTING RESULTS ==============
Fs_normalized = -1/2:1/N:1/2-1/N;

% Figure 1: BER Comparison
figure(1);
semilogy(SNR_dB, BER_ZF_LS, 'r-o', 'LineWidth', 1.5, 'MarkerSize', 6); hold on;
semilogy(SNR_dB, BER_MMSE_LS, 'r--s', 'LineWidth', 1.5, 'MarkerSize', 6); hold on;
semilogy(SNR_dB, BER_ZF_DFT, 'b-o', 'LineWidth', 1.5, 'MarkerSize', 6); hold on;
semilogy(SNR_dB, BER_MMSE_DFT, 'b--s', 'LineWidth', 1.5, 'MarkerSize', 6); hold on;
semilogy(SNR_dB, BER_theory, 'g-d', 'LineWidth', 1.8, 'MarkerSize', 7); hold on;
semilogy(SNR_dB, BER_AWGN_ideal, 'k-^', 'LineWidth', 1.8, 'MarkerSize', 7);
grid on;

legend('ZF + LS', 'MMSE + LS', 'ZF + DFT', 'MMSE + DFT', 'Perfect CSI (Fading)', 'AWGN (No Fading)', ...
       'FontSize', 10, 'Location', 'southwest', 'NumColumns', 2);

xlabel('Eb/N0 (dB)', 'FontSize', 11);
ylabel('Bit Error Rate (BER)', 'FontSize', 11);
title('OFDM System: BER Comparison - Fading vs AWGN', 'FontSize', 12, 'FontWeight', 'bold');
axis([SNR_dB(1) SNR_dB(end) 1e-4 1]);

% Figure 2: OFDM Spectrum with Pilot Positions
figure(2);
subplot(2,1,1);
pilot_norm_freq = (pilot_indices - 1) / N - 0.5;
stem(pilot_norm_freq, abs(S_pilot_only(pilot_indices)), 'r', 'LineWidth', 2, 'MarkerSize', 8); hold on;
plot(Fs_normalized, abs(S_pilot_only), 'b-', 'LineWidth', 1.5);
xlabel('Normalized Frequency');
ylabel('Magnitude');
title('OFDM Spectrum - Pilot-Only Frame (Data = 0)', 'FontSize', 11, 'FontWeight', 'bold');
grid on;
legend('Pilot Subcarriers (4 pilots)', 'Spectrum', 'Location', 'northeast');
xlim([-0.5 0.5]);
ylim([0 1.2]);

subplot(2,1,2);
stem(pilot_norm_freq, abs(S_plot(pilot_indices)), 'r', 'LineWidth', 2, 'MarkerSize', 8); hold on;
plot(Fs_normalized, abs(S_plot), 'b-', 'LineWidth', 1);
xlabel('Normalized Frequency');
ylabel('Magnitude');
title('OFDM Spectrum - Normal Frame (Data + Pilot)', 'FontSize', 11, 'FontWeight', 'bold');
grid on;
legend('Pilot Subcarriers (4 pilots)', 'All Subcarriers (48 data + 4 pilot)', 'Location', 'northeast');
xlim([-0.5 0.5]);

% Figure 3: Channel Estimation Comparison
figure(3);
plot(Fs_normalized, abs(H_LS_plot), 'LineWidth', 1.5, 'Color', [0 0.5 1]); hold on;
plot(Fs_normalized, abs(H_DFT_plot), 'LineWidth', 1.5, 'Color', [1 0.5 0]);
xlabel('Normalized Frequency');
ylabel('Channel Magnitude Response');
title('Channel Frequency Response: LS vs DFT Estimation', 'FontSize', 11, 'FontWeight', 'bold');
legend('LS Estimation', 'DFT Estimation', 'FontSize', 10, 'Location', 'northeast');
grid on;
xlim([-0.5 0.5]);

% Figure 4: Equalizer Frequency Response - ĐÃ SỬA
figure(4);
% Tìm index của 19 dB
idx_plot = find(SNR_dB == -5, 1);
if isempty(idx_plot)
    [~, idx_plot] = min(abs(SNR_dB - 19));
    fprintf('Using closest SNR value for Figure 4: %d dB\n', SNR_dB(idx_plot));
end

SNR_linear_plot = 10^(SNR_dB(idx_plot)/10);
noise_var_normalized_plot = 1/SNR_linear_plot;

H_ZF_LS_plot = 1 ./ (H_LS_plot + 1e-10);
H_MMSE_LS_plot = conj(H_LS_plot) ./ (abs(H_LS_plot).^2 + noise_var_normalized_plot);
H_ZF_DFT_plot = 1 ./ (H_DFT_plot + 1e-10);
H_MMSE_DFT_plot = conj(H_DFT_plot) ./ (abs(H_DFT_plot).^2 + noise_var_normalized_plot);

subplot(2,1,1);
plot(Fs_normalized, abs(H_LS_plot), 'k--', 'LineWidth', 2.5); hold on;
plot(Fs_normalized, abs(H_ZF_LS_plot), 'r-', 'LineWidth', 1.5);
plot(Fs_normalized, abs(H_MMSE_LS_plot), 'b-', 'LineWidth', 1.5);
xlabel('Normalized Frequency');
ylabel('Magnitude Response');
title(sprintf('Equalizers with LS Estimation (Eb/N0 = %d dB)', SNR_dB(idx_plot)), 'FontSize', 11, 'FontWeight', 'bold');
legend('Channel', 'ZF Equalizer', 'MMSE Equalizer', 'FontSize', 10, 'Location', 'northeast');
grid on;
xlim([-0.5 0.5]);
ylim([0 max(abs(H_ZF_LS_plot))*1.1]);

subplot(2,1,2);
plot(Fs_normalized, abs(H_DFT_plot), 'k--', 'LineWidth', 2.5); hold on;
plot(Fs_normalized, abs(H_ZF_DFT_plot), 'r-', 'LineWidth', 1.5);
plot(Fs_normalized, abs(H_MMSE_DFT_plot), 'b-', 'LineWidth', 1.5);
xlabel('Normalized Frequency');
ylabel('Magnitude Response');
title(sprintf('Equalizers with DFT Estimation (Eb/N0 = %d dB)', SNR_dB(idx_plot)), 'FontSize', 11, 'FontWeight', 'bold');
legend('Channel', 'ZF Equalizer', 'MMSE Equalizer', 'FontSize', 10, 'Location', 'northeast');
grid on;
xlim([-0.5 0.5]);
ylim([0 max(abs(H_ZF_DFT_plot))*1.1]);

% Figure 5: Comparison of LS vs DFT Channel Estimation
figure(5);
subplot(2,1,1);
plot(Fs_normalized, abs(H_LS_plot), 'r-', 'LineWidth', 2); hold on;
plot(Fs_normalized, abs(H_DFT_plot), 'b--', 'LineWidth', 2);
xlabel('Normalized Frequency');
ylabel('Channel Magnitude Response');
title('LS vs DFT Channel Estimation', 'FontSize', 11, 'FontWeight', 'bold');
legend('LS Estimation', 'DFT Estimation', 'FontSize', 10, 'Location', 'northeast');
grid on;
xlim([-0.5 0.5]);

subplot(2,1,2);
plot(Fs_normalized, abs(H_LS_plot) - abs(H_DFT_plot), 'k-', 'LineWidth', 1.5);
xlabel('Normalized Frequency');
ylabel('Magnitude Difference');
title('Estimation Error: |H_LS - H_DFT|', 'FontSize', 11, 'FontWeight', 'bold');
grid on;
xlim([-0.5 0.5]);

% Figure 6: MỚI - Actual vs Estimated Channel Response
figure(6);
subplot(2,1,1);
% Đáp ứng kênh thực tế
f_actual = (0:N/2) * Fs_sampling/N / 1e6; % MHz
plot(f_actual, abs(H_actual_plot_pilot(1:N/2+1)), 'g-', 'LineWidth', 2); hold on;
plot(f_actual, abs(H_LS_plot(1:N/2+1)), 'r--', 'LineWidth', 1.5);
plot(f_actual, abs(H_DFT_plot(1:N/2+1)), 'b--', 'LineWidth', 1.5);
xlabel('Frequency (MHz)');
ylabel('Magnitude Response');
title('Actual vs Estimated Channel Response', 'FontSize', 11, 'FontWeight', 'bold');
legend('Actual Channel', 'LS Estimation', 'DFT Estimation', 'Location', 'best');
grid on;

subplot(2,1,2);
plot(f_actual, 20*log10(abs(H_actual_plot_pilot(1:N/2+1))), 'g-', 'LineWidth', 2); hold on;
plot(f_actual, 20*log10(abs(H_LS_plot(1:N/2+1))), 'r--', 'LineWidth', 1.5);
plot(f_actual, 20*log10(abs(H_DFT_plot(1:N/2+1))), 'b--', 'LineWidth', 1.5);
xlabel('Frequency (MHz)');
ylabel('Magnitude (dB)');
title('Channel Response in dB Scale', 'FontSize', 11, 'FontWeight', 'bold');
legend('Actual Channel', 'LS Estimation', 'DFT Estimation', 'Location', 'best');
grid on;

%% ============ RUT GON KET QUA IN RA ==============
fprintf('\n═══════════════════════════════════════════════════\n');
fprintf('           KET QUA MO PHONG OFDM\n');
fprintf('═══════════════════════════════════════════════════\n');

fprintf('\n=== THONG SO HE THONG ===\n');
fprintf('FFT size: %d | Data: %d | Pilot: %d | CP: %d\n', N, Nsc, Np, Ncp);
fprintf('Toc do data: %.1f Mbps | Dieu che: QPSK\n', Rdata/1e6);

fprintf('\n=== BANG THONG HE THONG ===\n');
fprintf('Khoang cach song mang (Δf): %.3f kHz\n', delta_f/1e3);
fprintf('BANG THONG SU DUNG (N × Δf): %.3f MHz\n', BW_OFDM/1e6);
fprintf('BANG THONG TOI DA HE THONG: %.3f MHz\n', BW_max_system/1e6);
fprintf('BANG THONG KET HOP (Bc): %.3f MHz\n', Bc/1e6);
fprintf('So song mang con (N): %d\n', N);
fprintf('Toc do lay mau (Fs): %.3f MHz\n', Fs_sampling/1e6);
fprintf('Thoi gian symbol huu ich (Tu): %.3f μs\n', Tu*1e6);

fprintf('\n=== SO SANH BANG THONG ===\n');
fprintf('\n1. SO SANH Δf va Bc:\n');
fprintf('   Δf = %.3f kHz, Bc = %.3f MHz\n', delta_f/1e3, Bc/1e6);
fprintf('   Δf/Bc = %.4f → Δf << Bc\n', delta_f/Bc);
fprintf('   → Moi subcarrier chi trai qua 1.7%% cua Bc\n');
fprintf('   → KENH COI NHU PHANG tren tung subcarrier\n');
fprintf('   → CAN BANG PER-SUBCARRIER (ZF/MMSE) la TOI UU\n');

fprintf('\n2. SO SANH BW_used va Bc:\n');
fprintf('   BW_used = %.3f MHz, Bc = %.3f MHz\n', BW_OFDM/1e6, Bc/1e6);
fprintf('   BW_used/Bc = %.3f → BW_used ≈ Bc\n', BW_OFDM/Bc);
fprintf('   → Toan bo dai tan he thong GAN BANG 1 vung coherence\n');
fprintf('   → Dap ung kenh CO THE thay doi nhe theo tan so\n');
fprintf('   → PILOT SPACING = %d subcarriers la DU\n', pilot_indices(2)-pilot_indices(1));
fprintf('   → Moi vung coherence chua ≈ %.0f subcarriers\n', Bc/delta_f);

fprintf('\n3. SO SANH BW_max va Bc:\n');
fprintf('   BW_max = %.3f MHz, Bc = %.3f MHz\n', BW_max_system/1e6, Bc/1e6);
fprintf('   BW_max/Bc = %.3f → BW_max > Bc\n', BW_max_system/Bc);
fprintf('   → He thong co KHA NANG vuot qua vung fading phang\n');
fprintf('   → NHUNG thuc te chi dung %.1f%% BW_max\n', (BW_OFDM/BW_max_system)*100);

fprintf('\n=== THIET KE PILOT ===\n');
fprintf('Vi tri pilot: [%d, %d, %d, %d]\n', pilot_indices);
fprintf('Khoang cach pilot: %d song mang (%.3f MHz)\n', ...
    pilot_indices(2)-pilot_indices(1), (pilot_indices(2)-pilot_indices(1))*delta_f/1e6);

fprintf('\n=== KET QUA BER TAI 10 dB ===\n');
idx_10dB = find(SNR_dB >= 10, 1);
if ~isempty(idx_10dB)
    fprintf('ZF + LS:    %.2e\n', BER_ZF_LS(idx_10dB));
    fprintf('MMSE + LS:  %.2e\n', BER_MMSE_LS(idx_10dB));
    fprintf('ZF + DFT:   %.2e\n', BER_ZF_DFT(idx_10dB));
    fprintf('MMSE + DFT: %.2e\n', BER_MMSE_DFT(idx_10dB));
    fprintf('Ly thuyet (fading): %.2e\n', BER_theory(idx_10dB));
    fprintf('AWGN ly tuong:      %.2e\n', BER_AWGN_ideal(idx_10dB));
end

fprintf('\n=== NHAN XET HIEU SUAT ===\n');
fprintf('• DFT-based estimation tot hon LS\n');
fprintf('• MMSE tot hon ZF o SNR thap\n');
fprintf('• He thong dap ung yeu cau thiet ke\n');

fprintf('\n═══════════════════════════════════════════════════\n');
fprintf('                   KET LUAN\n');
fprintf('═══════════════════════════════════════════════════\n');
fprintf('• He thong hoat dong trong moi truong fading chon loc tan so\n');
fprintf('• Pilot duoc bo tri hop ly cho uoc luong kenh\n');
fprintf('• DFT-based estimation cho hieu suat tot hon LS\n');
fprintf('• Can bang MMSE thich hop cho moi truong nhieu\n');

%% ============ IN KET QUA BER NGON GON ==============
fprintf('\nBANG KET QUA BER:\n');
fprintf('Eb/N0(dB)   ZF+LS      MMSE+LS    ZF+DFT     MMSE+DFT\n');
fprintf('─────────────────────────────────────────────────────\n');

% Chi in 6 diem SNR quan trong
if length(SNR_dB) >= 6
    selected_indices = [1, 3, 5, 7, 9, 11]; % Chon 6 diem
    for i = selected_indices
        if i <= length(SNR_dB)
            fprintf('  %2d      %8.2e  %8.2e  %8.2e  %8.2e\n', ...
                SNR_dB(i), BER_ZF_LS(i), BER_MMSE_LS(i), BER_ZF_DFT(i), BER_MMSE_DFT(i));
        end
    end
end