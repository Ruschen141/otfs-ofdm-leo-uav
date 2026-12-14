%% ========================================================================
%% TÜBİTAK 2242 — OTFS Uçtan Uca Simülasyon Sistemi (QPSK)
%% Yazar: Semih Ruşen Ünüvar
%% Parametreler: M=512, N=128, f_c=1.5 GHz, Hızlar: 0, 150, 300 km/h
%% ========================================================================
clear; clc; close all;

%% 1. Temel Simülasyon Parametreleri
M       = 512;               % Gecikme ekseni (Alt taşıyıcı sayısı)
N       = 128;               % Doppler ekseni (Zaman slotu sayısı)
MN      = M * N;             % Toplam ızgara boyutu (65.536)
delta_f = 15e3;              % Alt taşıyıcı aralığı (15 kHz)
T       = 1 / delta_f;       % Sembol süresi
fc      = 1.5e9;             % Merkez frekans (1.5 GHz)
c       = 3e8;               % Işık hızı

% Modülasyon (QPSK)
mod_order = 4;               
A = [1+1j, 1-1j, -1+1j, -1-1j] / sqrt(2); % QPSK Alfabesi (Es=1 normalize)
num_sym = length(A);

% Senaryo Parametreleri
ue_speeds  = [0, 150, 300];  % Ekip kararı ile düzeltilen hızlar (km/h)
snr_db_vec = 0:2:20;
max_iter   = 10;             % MP Alıcısı maksimum iterasyon sayısı

fprintf('--- OTFS Simülasyonu Başlıyor ---\n');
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
        noise_var = 1 / (2 * snr_lin);
        
        errors = 0; total_bits = 0;
        
        % Monte Carlo Döngüsü (Hata sayısı yeterli seviyeye gelene kadar)
        min_blocks = 50;
        while (errors < 500 || total_bits < (MN * 2 * min_blocks)) && total_bits < 5e6
            
            %% ADIM 3: Veri Üretimi ve OTFS Modülatörü
            % Rastgele bitler ve QPSK haritalama
            bits = randi([0 1], MN, 2);
            dec_idx = bits(:,1)*2 + bits(:,2);
            x_dd_vec = A(dec_idx + 1).'; % MNx1 boyutunda DD vektörü
            x_dd = reshape(x_dd_vec, M, N);
            
            % ISFFT (Gecikme-Doppler -> Zaman-Frekans)
            X_tf = fft(ifft(x_dd, [], 1), [], 2);
            
            % Heisenberg Dönüşümü (Zaman-Frekans -> Zaman Sinyali)
            s_mat = ifft(X_tf, [], 1) * sqrt(M);
            s_t = s_mat(:); % Vektörize edilmiş zaman sinyali (MNx1)
            
            %% ADIM 4: Kanal Modeli (Ali Osman'ın Kodlarına Entegrasyon Noktası)
            % NOT: Burada temsili bir EVA profili ile DD kanal matrisi (H) oluşturulmaktadır.
            % Gerçek testlerde 'eva_channel.m' çıktısını kullanarak H matrisini güncelle.
            
%% ADIM 4: Kanal Modeli
            P_paths = 5; % Temsili yansıma sayısı
            taps_delay = randi([0, 10], 1, P_paths); 
            
            % Fiziksel hızı OTFS Doppler ızgarasına (k_max) dönüştürme
            doppler_res = delta_f / N; 
            k_max = round(nu_max / doppler_res);
            
            if k_max == 0
                taps_dopp = zeros(1, P_paths); % 0 km/h için Doppler yok
            else
                taps_dopp = randi([-k_max, k_max], 1, P_paths); % Hıza göre Doppler
            end
            
            path_gains = (randn(1, P_paths) + 1j*randn(1, P_paths)) / sqrt(2*P_paths);
            
            % *** SPARSE KANAL MATRİSİ (H) OLUŞTURMA ***
            row_idx = zeros(MN * P_paths, 1);
            col_idx = zeros(MN * P_paths, 1);
            vals    = zeros(MN * P_paths, 1);
            idx_cnt = 1;
            
            for p = 1:P_paths
                for n = 0:N-1
                    for m = 0:M-1
                        % Düzeltilmiş H_sparse İndekslemesi
                        m_idx = mod(m + taps_delay(p), M); % Gecikme ileri sarar
                        n_idx = mod(n + taps_dopp(p), N);  % Doppler eklenir
                        
                        col = n * M + m + 1;
                        row = n_idx * M + m_idx + 1;
                        
                        % Faz kayması (Zaman-Frekans bağımlılığı)
                        phase = exp(1j * 2 * pi * (m - taps_delay(p)) * taps_dopp(p) / (M * N));
                        
                        row_idx(idx_cnt) = row;
                        col_idx(idx_cnt) = col;
                        vals(idx_cnt)    = path_gains(p) * phase;
                        idx_cnt = idx_cnt + 1;
                    end
                end
            end
            % H matrisi RAM taşmasını engellemek için SADECE sparse olarak oluşturulur
            H_sparse = sparse(row_idx, col_idx, vals, MN, MN);
            
            %% ADIM 5: Sinyalin İletimi ve Jammer Eklemesi
            % Kanal etkisi
            y_t = H_sparse * x_dd_vec;
            
            % AWGN Gürültüsü
            noise = sqrt(noise_var) * (randn(MN, 1) + 1j*randn(MN, 1));
            
            % --- BARRAGE JAMMER ENTEGRASYON NOKTASI ---
            % JSR_dB = 10; % Şule'nin wiretap modelinden veya test senaryosundan gelecek
            % P_signal = mean(abs(y_t).^2);
            % P_jammer = P_signal * 10^(JSR_dB / 10);
            % jammer_noise = sqrt(P_jammer/2) * (randn(MN, 1) + 1j*randn(MN, 1));
            % y_t = y_t + jammer_noise;
            % noise_var = noise_var + (P_jammer/2); % MP alıcısına yeni varyansı bildir
            
            rx_signal = y_t + noise;
            
            %% ADIM 6: Message Passing (MP) Alıcısı [Düzeltilmiş ve Güçlendirilmiş GA-MP]
            P_prob = ones(MN, num_sym) / num_sym; 

            % Döngüden önce: H matrisinin güçlerini önceden hesapla (Hız kazandırır)
            H_power = sum(abs(H_sparse).^2, 1).'; % Sütun gücü (MNx1)
            H_power = max(H_power, 1e-10);        % Sıfıra bölme koruması
            H_abs2 = abs(H_sparse).^2;            % Matrisin karesi
            H_abs2_T = H_abs2.';                  % Transpozesi
            
            damping = 0.4; % Salınımı (bouncing) önlemek için sönümleme faktörü

            for iter = 1:max_iter
                % 6.1: Beklenen değer ve varyans
                E_x = sum(P_prob .* A, 2);
                Var_x = sum(P_prob .* (abs(A).^2), 2) - abs(E_x).^2;
                Var_x = max(Var_x, 1e-10);
                
                % 6.2: Alınan sinyaldeki toplam girişim (Interference)
                Mean_tot = H_sparse * E_x;
                Var_tot  = H_abs2 * Var_x;
                
                % 6.3: Artık Hata (Residual)
                r = rx_signal - Mean_tot;
                
                % 6.4: Uyumlu Filtre Çıkışı (Matched Filter)
                z = E_x + (H_sparse' * r) ./ H_power;
                
                % 6.5: ETKİN VARYANS (Eksik olan kritik nokta burasıydı!)
                % Gürültü + Diğer sembollerin henüz temizlenememiş girişimi
                var_eff = (noise_var + H_abs2_T * Var_tot) ./ (H_power.^2);
                var_eff = max(var_eff, 1e-4);
                
                % 6.6: Bayes Olasılık Güncellemesi
                P_new = zeros(MN, num_sym);
                for j = 1:num_sym
                    exponent = - (abs(z - A(j)).^2) ./ var_eff;
                    % Aşırı küçük/büyük sayıları (NaN) önlemek için limit
                    P_new(:, j) = exp(max(exponent, -50)); 
                end
                
                % Normalizasyon ve Sönümleme (Damping)
                P_sum = sum(P_new, 2);
                P_new = P_new ./ P_sum;
                P_prob = damping * P_new + (1 - damping) * P_prob; 
            end
            %% ADIM 7: Hard Decision Karar ve BER Hesabı
            [~, max_idx] = max(P_prob, [], 2);
            x_hat_vec = A(max_idx).';
            
            % QPSK Demapping
            bits_hat = zeros(MN, 2);
            bits_hat(real(x_hat_vec) < 0, 1) = 1;
            bits_hat(imag(x_hat_vec) < 0, 2) = 1;
            
            errors = errors + sum(bits(:) ~= bits_hat(:));
            total_bits = total_bits + (MN * 2);
        end
        
        ber_sim(ki) = errors / total_bits;
        fprintf('  SNR = %2d dB | Bit = %8d | Hata = %5d | BER = %.3e\n', ...
            snr_db, total_bits, errors, ber_sim(ki));
    end
    
    % Çizim
    semilogy(snr_db_vec, ber_sim, [colors{si}, markers{si}, '-'], ...
        'LineWidth', 2, 'MarkerSize', 8, ...
        'DisplayName', sprintf('OTFS MP %d km/h', speed_kmh));
end

%% 8. Grafik Düzenlemeleri
set(gca, 'YScale', 'log');
ylim([1e-5 1]); xlim([0 20]);
xlabel('SNR - E_s/N_0 (dB)', 'FontSize', 12);
ylabel('BER', 'FontSize', 12);
title({'OTFS BER — QPSK, Gecikme-Doppler Kanalı, MP Alıcı'; ...
       sprintf('M=%d, N=%d, f_c=%.1f GHz', M, N, fc/1e9)}, 'FontSize', 11);
legend('Location', 'southwest');