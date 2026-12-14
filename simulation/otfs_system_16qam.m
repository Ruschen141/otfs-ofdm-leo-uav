%% ========================================================================
%% TÜBİTAK 2242 — OTFS Uçtan Uca Simülasyon Sistemi (16-QAM)
%% Yazar: Semih Ruşen Ünüvar
%% Parametreler: M=512, N=128, f_c=1.5 GHz, Hızlar: 0, 150, 300 km/h
%% ========================================================================
clear; clc; close all;

%% 1. Temel Simülasyon Parametreleri
M       = 512;               % Gecikme ekseni (Alt taşıyıcı sayısı)
N       = 128;               % Doppler ekseni (Zaman slotu sayısı)
MN      = M * N;             % Toplam ızgara boyutu (65.536)
delta_f = 15e3;              % Alt taşıyıcı aralığı (15 kHz)
fc      = 1.5e9;             % Merkez frekans (1.5 GHz)
c       = 3e8;               % Işık hızı

%% --- 16-QAM Alfabesi ve Gray Haritalama (LUT) ---
% Değerler: -3, -1, +1, +3 (Enerji normalizasyonu için sqrt(10)'a bölünür)
pam_vals = [-3, -1, 1, 3] / sqrt(10); 
gray_bits = [0 0; 0 1; 1 1; 1 0]; % PAM için Gray kodları

A = zeros(1, 16);          % 16-QAM Sembolleri
bit_table = zeros(16, 4);  % Her sembolün 4-bitlik karşılığı
idx = 1;
for i = 1:4     % Reel Kısım (I)
    for q = 1:4 % İmajiner Kısım (Q)
        A(idx) = pam_vals(i) + 1j * pam_vals(q);
        bit_table(idx, :) = [gray_bits(i,:), gray_bits(q,:)];
        idx = idx + 1;
    end
end
num_sym = 16; 

%% Senaryo Parametreleri
ue_speeds  = [0, 150, 300];  
snr_db_vec = 0:2:24;         % 16-QAM daha fazla güce ihtiyaç duyar, aralığı 24'e çektik
max_iter   = 25;             % MP Alıcısı maksimum iterasyon sayısı

fprintf('--- OTFS Simülasyonu Başlıyor (16-QAM) ---\n');
fprintf('Grid: %dx%d, Frekans: %.1f GHz\n\n', M, N, fc/1e9);

%% 2. Simülasyon Döngüsü (Hızlar ve SNR)
figure('Position', [100, 100, 850, 600]); hold on; grid on;
colors  = {'b', 'r', 'm'};
markers = {'o', 's', '^'};

for si = 1:length(ue_speeds)
    speed_kmh = ue_speeds(si);
    v_ms = speed_kmh / 3.6;
    nu_max = (v_ms / c) * fc; % Maksimum Doppler kayması (Hz)
    
    fprintf('=== Senaryo: %d km/h | Max Doppler: %.1f Hz ===\n', speed_kmh, nu_max);
    ber_sim = zeros(1, length(snr_db_vec));
    
    for ki = 1:length(snr_db_vec)
        snr_db = snr_db_vec(ki);
        snr_lin = 10^(snr_db/10);
        noise_var = 1 / (2 * snr_lin); % Es=1 olduğu için varyans bu şekildedir
        
        errors = 0; total_bits = 0;
        
        % Monte Carlo Döngüsü (Hata ve Blok Kısıtı)
        min_blocks = 10; % 16-QAM yavaş çalışacağı için minimum 10 blokta tuttuk
        while (errors < 500 || total_bits < (MN * 4 * min_blocks)) && total_bits < 3e6
            
            %% ADIM 3: Veri Üretimi ve OTFS Modülatörü
            % Rastgele sembol indeksleri üret (1'den 16'ya kadar)
            sym_idx = randi([1 16], MN, 1);
            bits = bit_table(sym_idx, :);  % Gerçek bitler (MN x 4 matrisi)
            x_dd_vec = A(sym_idx).';       % DD düzlemi sembolleri (MN x 1)
            x_dd = reshape(x_dd_vec, M, N);
            
            % ISFFT (Gecikme-Doppler -> Zaman-Frekans)
            X_tf = fft(ifft(x_dd, [], 1), [], 2);
            
            % Heisenberg Dönüşümü (Zaman-Frekans -> Zaman Sinyali)
            s_mat = ifft(X_tf, [], 1) * sqrt(M);
            s_t = s_mat(:);
            
            %% ADIM 4: Kanal Modeli (Temsili Çok Yollu ve Doppler)
            P_paths = 5; 
            taps_delay = randi([0, 10], 1, P_paths); 
            
            % Fiziksel hızı OTFS Doppler ızgarasına (k_max) dönüştürme
            doppler_res = delta_f / N; 
            k_max = round(nu_max / doppler_res);
            
            if k_max == 0
                taps_dopp = zeros(1, P_paths); 
            else
                taps_dopp = randi([-k_max, k_max], 1, P_paths); 
            end
            
            path_gains = (randn(1, P_paths) + 1j*randn(1, P_paths)) / sqrt(2*P_paths);
            
            % --- SPARSE KANAL MATRİSİ (H) ---
            row_idx = zeros(MN * P_paths, 1);
            col_idx = zeros(MN * P_paths, 1);
            vals    = zeros(MN * P_paths, 1);
            idx_cnt = 1;
            
            for p = 1:P_paths
                for n = 0:N-1
                    for m = 0:M-1
                        m_idx = mod(m + taps_delay(p), M); 
                        n_idx = mod(n + taps_dopp(p), N);  
                        
                        col = n * M + m + 1;
                        row = n_idx * M + m_idx + 1;
                        
                        phase = exp(1j * 2 * pi * (m - taps_delay(p)) * taps_dopp(p) / (M * N));
                        
                        row_idx(idx_cnt) = row;
                        col_idx(idx_cnt) = col;
                        vals(idx_cnt)    = path_gains(p) * phase;
                        idx_cnt = idx_cnt + 1;
                    end
                end
            end
            H_sparse = sparse(row_idx, col_idx, vals, MN, MN);
            
            %% ADIM 5: Sinyalin İletimi
            y_t = H_sparse * x_dd_vec;
            noise = sqrt(noise_var) * (randn(MN, 1) + 1j*randn(MN, 1));
            rx_signal = y_t + noise;
            
            %% ADIM 6: Message Passing (MP) Alıcısı [GA-MP]
            P_prob = ones(MN, num_sym) / num_sym; % Başlangıç %6.25 olasılık
            
            H_power = sum(abs(H_sparse).^2, 1).'; 
            H_power = max(H_power, 1e-10);        
            H_abs2 = abs(H_sparse).^2;            
            H_abs2_T = H_abs2.';                  
            
            damping = 0.6; % 16-QAM için sönümleme daha agresif 
            
            for iter = 1:max_iter
                E_x = sum(P_prob .* A, 2);
                Var_x = sum(P_prob .* (abs(A).^2), 2) - abs(E_x).^2;
                Var_x = max(Var_x, 1e-10);
                
                Mean_tot = H_sparse * E_x;
                Var_tot  = H_abs2 * Var_x;
                
                r = rx_signal - Mean_tot;
                z = E_x + (H_sparse' * r) ./ H_power;
                
                var_eff = (noise_var + H_abs2_T * Var_tot) ./ (H_power.^2);
                var_eff = max(var_eff, 1e-6); % 16-QAM algoritma zehirlenmesini önlemek için alt limit
                
                P_new = zeros(MN, num_sym);
                for j = 1:num_sym
                    exponent = - (abs(z - A(j)).^2) ./ var_eff;
                    P_new(:, j) = exp(max(exponent, -50)); 
                end
                
                P_sum = sum(P_new, 2);
                P_new = P_new ./ P_sum;
                P_prob = damping * P_new + (1 - damping) * P_prob; 
            end
            
            %% ADIM 7: Hard Decision Karar ve BER Hesabı
            [~, max_idx] = max(P_prob, [], 2);
            bits_hat = bit_table(max_idx, :); % Tahmin edilen indeksleri tekrar bitlere çevir
            
            errors = errors + sum(bits(:) ~= bits_hat(:));
            total_bits = total_bits + (MN * 4); % Her sembol artık 4 bit taşıyor
        end
        
        ber_sim(ki) = errors / total_bits;
        fprintf('  SNR = %2d dB | Bit = %8d | Hata = %5d | BER = %.3e\n', ...
            snr_db, total_bits, errors, ber_sim(ki));
    end
    
    % Çizim
    semilogy(snr_db_vec, ber_sim, [colors{si}, markers{si}, '-'], ...
        'LineWidth', 2, 'MarkerSize', 8, ...
        'DisplayName', sprintf('OTFS MP 16-QAM %d km/h', speed_kmh));
end

%% 8. Grafik Düzenlemeleri
set(gca, 'YScale', 'log');
ylim([1e-5 1]); xlim([0 24]);
xlabel('SNR - E_s/N_0 (dB)', 'FontSize', 12);
ylabel('BER', 'FontSize', 12);
title({'OTFS BER — 16-QAM, Gecikme-Doppler Kanalı, MP Alıcı'; ...
       sprintf('M=%d, N=%d, f_c=%.1f GHz', M, N, fc/1e9)}, 'FontSize', 11);
legend('Location', 'southwest');