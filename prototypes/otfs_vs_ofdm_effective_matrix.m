%% TÜBİTAK 2242: OTFS vs OFDM - Efektif Matris Tabanlı Gecikme-Doppler Simülasyonu
clear; clc; close all;

% --- 1. Sistem ve Çerçeve Parametreleri ---
M = 32;                 % Alt taşıyıcı sayısı (Gecikme boyutu)
N = 16;                 % OTFS sembol sayısı (Doppler boyutu)
MN = M * N;             % Toplam çerçeve boyutu
L_cp = 8;               % Cyclic Prefix uzunluğu (Maksimum gecikmeyi örtmek için)
M_qam = 4;              % 4-QAM (QPSK)
num_frames = 50;        % İstatistiksel düzgünlük için çerçeve sayısı
SNR_dB = 0:5:30;        % Test aralığı

% Kanal Seyreklik Parametreleri
P = 4;                  % Yayılım yolu sayısı
tau_taps = [0, 1, 2, 3]; % Gecikme (Delay) tapleri

% Hız Senaryoları (Kalıntı Doppler Tapleri)
% Not: LEO uydusundan kaynaklanan devasa Doppler, alıcı/verici tarafından 
% büyük ölçüde pre-kompanse edilir. Burada İHA hareketinden doğan 'kalıntı' 
% (residual) Doppler simüle edilmektedir.
v_uav_kmh = [0, 150, 300]; 
doppler_scenarios = { [0, 0, 0, 0],    % 0 km/h: Statik (Doppler yok)
                      [0, 1, -1, 2],   % 150 km/h: Orta Doppler
                      [0, 2, -2, 4] }; % 300 km/h: Yüksek Doppler (ICI tetikleyici)

BER_OTFS = zeros(length(v_uav_kmh), length(SNR_dB));
BER_OFDM = zeros(length(v_uav_kmh), length(SNR_dB));

fprintf('--- TÜBİTAK 2242 Simülasyonu Başlıyor ---\n');

for v_idx = 1:length(v_uav_kmh)
    doppler_taps = doppler_scenarios{v_idx};
    fprintf('Senaryo %d: İHA Hızı = %d km/h test ediliyor...\n', v_idx, v_uav_kmh(v_idx));
    
    err_otfs = zeros(1, length(SNR_dB));
    err_ofdm = zeros(1, length(SNR_dB));
    total_bits = 0;
    
    for frame = 1:num_frames
        % Rastgele Seyrek Kanal Üretimi (Gücü 1'e normalize edilmiş)
        h_gain = (randn(1,P) + 1j*randn(1,P)) / sqrt(2);
        h_gain = h_gain / norm(h_gain); 
        
        % Zaman-Düzlemi lineer kanal matrislerinin oluşturulması (H_mat)
        H_mat_ofdm = build_H_mat(tau_taps, doppler_taps, h_gain, (M+L_cp)*N, MN);
        H_mat_otfs = build_H_mat(tau_taps, doppler_taps, h_gain, MN+L_cp, MN);
        
        % --- EFEKTİF KANAL MATRİSLERİNİN ÇIKARTILMASI ($H_{eff}$) ---
        H_eff_ofdm = zeros(MN, MN);
        H_eff_otfs = zeros(MN, MN);
        
        % Birim impulslar göndererek uçtan uca matrisi tarama
        for i = 1:MN
            x = zeros(MN, 1); x(i) = 1;
            
            % -- OFDM Zinciri --
            X_mat = reshape(x, M, N);
            S_mat = sqrt(M) * ifft(X_mat, M, 1);
            S_cp = [S_mat(end-L_cp+1:end, :); S_mat]; % Sembol bazlı CP
            s_tx = S_cp(:);
            r_rx = H_mat_ofdm * s_tx; % Kanaldan geçiş
            R_mat = reshape(r_rx, M+L_cp, N);
            R_no_cp = R_mat(L_cp+1:end, :);
            Y_mat = (1/sqrt(M)) * fft(R_no_cp, M, 1);
            H_eff_ofdm(:, i) = Y_mat(:);
            
            % -- OTFS Zinciri --
            X_tf = fft(ifft(X_mat, M, 1), N, 2); % ISFFT
            S_mat_otfs = sqrt(M) * ifft(X_tf, M, 1); % Heisenberg
            s_tx_otfs = S_mat_otfs(:);
            s_tx_cp = [s_tx_otfs(end-L_cp+1:end); s_tx_otfs]; % Çerçeve bazlı CP
            r_rx_otfs = H_mat_otfs * s_tx_cp; % Kanaldan geçiş
            r_no_cp_otfs = r_rx_otfs(L_cp+1:end);
            R_mat_otfs = reshape(r_no_cp_otfs, M, N);
            Y_tf_rx = (1/sqrt(M)) * fft(R_mat_otfs, M, 1); % Wigner
            Y_dd_rx = ifft(fft(Y_tf_rx, M, 1), N, 2);      % SFFT
            H_eff_otfs(:, i) = Y_dd_rx(:);
        end
        
        % --- VERİ İLETİMİ VE DENGELEME (EQUALIZATION) ---
        data_bits = randi([0 1], MN*log2(M_qam), 1);
        x_qam = qammod(data_bits, M_qam, 'InputType', 'bit', 'UnitAveragePower', true);
        
        for s_idx = 1:length(SNR_dB)
            snr_lin = 10^(SNR_dB(s_idx)/10);
            noise_var = 1 / snr_lin;
            noise_vec = sqrt(noise_var/2) * (randn(MN,1) + 1j*randn(MN,1));
            
            % OFDM: 1-Tap Equalizer (Endüstri Standardı - ICI'ı yok sayar, bu yüzden çöker)
            y_ofdm = H_eff_ofdm * x_qam + noise_vec;
            H_diag = diag(H_eff_ofdm);
            x_hat_ofdm = y_ofdm ./ H_diag; 
            bits_ofdm = qamdemod(x_hat_ofdm, M_qam, 'OutputType', 'bit', 'UnitAveragePower', true);
            err_ofdm(s_idx) = err_ofdm(s_idx) + biterr(data_bits, bits_ofdm);
            
            % OTFS: MMSE Equalizer (Girişimi ve Doppler'i tamamen çözer)
            y_otfs = H_eff_otfs * x_qam + noise_vec;
            % MMSE Denklemi: (H^H * H + N0 * I)^-1 * H^H * y
            x_hat_otfs = (H_eff_otfs' * H_eff_otfs + noise_var * eye(MN)) \ (H_eff_otfs' * y_otfs);
            bits_otfs = qamdemod(x_hat_otfs, M_qam, 'OutputType', 'bit', 'UnitAveragePower', true);
            err_otfs(s_idx) = err_otfs(s_idx) + biterr(data_bits, bits_otfs);
        end
        total_bits = total_bits + length(data_bits);
    end
    
    BER_OTFS(v_idx, :) = err_otfs / total_bits;
    BER_OFDM(v_idx, :) = err_ofdm / total_bits;
end

% --- GÖRSELLEŞTİRME ---
figure('Name', 'TUBITAK 2242: OTFS vs OFDM', 'Color', 'w', 'Position', [100, 100, 850, 650]);
markers = {'s', 'o', '^'}; 
colors = {'#77AC30', '#D95319', '#0072BD'}; % Yeşil (0), Turuncu (150), Mavi (300)

for v_idx = 1:length(v_uav_kmh)
    % OFDM Çizimi (Kesikli)
    semilogy(SNR_dB, BER_OFDM(v_idx, :), ['--' markers{v_idx}], 'Color', colors{v_idx}, ...
             'LineWidth', 1.5, 'MarkerSize', 8, 'DisplayName', sprintf('OFDM (%d km/h)', v_uav_kmh(v_idx)));
    hold on;
    % OTFS Çizimi (Düz)
    semilogy(SNR_dB, BER_OTFS(v_idx, :), ['-' markers{v_idx}], 'Color', colors{v_idx}, ...
             'LineWidth', 2.5, 'MarkerSize', 8, 'DisplayName', sprintf('OTFS (%d km/h)', v_uav_kmh(v_idx)));
end

grid on; set(gca, 'YScale', 'log', 'FontSize', 11);
xlabel('SNR (dB)', 'FontWeight', 'bold');
ylabel('Bit Hata Oranı (BER)', 'FontWeight', 'bold');
title('LEO-İHA Haberleşmesi: Hız Senaryolarına Göre OTFS ve OFDM Performansı');
legend('Location', 'southwest', 'FontSize', 10);
ylim([1e-5 1]);

% --- Yardımcı Fonksiyon ---
function H_mat = build_H_mat(tau_taps, doppler_taps, h_gain, L, N_frame)
    % Lineer zamanla değişen konvolüsyon matrisi oluşturucu
    H_mat = zeros(L, L);
    for p = 1:length(h_gain)
        delay = tau_taps(p);
        doppler = doppler_taps(p);
        for t = 1:L
            if (t - delay) > 0
                % Fiziksel Doppler faz dönüşümü
                H_mat(t, t - delay) = H_mat(t, t - delay) + ...
                    h_gain(p) * exp(1j * 2 * pi * doppler * (t-1) / N_frame);
            end
        end
    end
end