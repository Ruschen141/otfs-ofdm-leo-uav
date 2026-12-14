%% =========================================================
%% TÜBİTAK 2242 — OTFS Sistem Simülasyonu (Nihai Master Script)
%% Yazarlar: Semih Ruşen Ünüvar & Şule Betül Budak
%% - QPSK ve 16-QAM, SADECE LEO (EVA Kanalı)
%% - Message Passing (MP) Alıcısı
%% - Wyner Wiretap SC & Barrage Jammer Entegrasyonu
%% - AWGN Simülasyonları Çıkarıldı (Teorik referans hariç)
%% =========================================================
clear; clc; close all;

%% =========================================================
%% Adım 1 — Parametreler
%% =========================================================
M       = 512;               % Gecikme ekseni (Alt taşıyıcı)
N       = 128;               % Doppler ekseni (Zaman slotu)
MN      = M * N;
delta_f = 15e3;              % 15 kHz
fc      = 1.5e9;             % 1.5 GHz L-Bandı
c       = 3e8;
delta_Eve_dB = 7;            % Eve, Bob'dan kaç dB zayıf

fprintf('============================================\n');
fprintf('   OTFS Sistem Parametre Tablosu\n');
fprintf('============================================\n');
fprintf('  M (Gecikme)           : %d\n', M);
fprintf('  N (Doppler)           : %d\n', N);
fprintf('  Grid Boyutu           : %d sembol\n', MN);
fprintf('  Tasiyici frekansi     : %.1f GHz\n', fc/1e9);
fprintf('  Modulasyon            : QPSK ve 16-QAM\n');
fprintf('  Alici Tipi            : Iteratif Message Passing (MP)\n');
fprintf('============================================\n\n');

%% =========================================================
%% Adım 1b — Modülasyon Alfabesi (QPSK ve 16-QAM)
%% =========================================================
A_QPSK = [1+1j, 1-1j, -1+1j, -1-1j] / sqrt(2); 

pam_vals = [-3, -1, 1, 3] / sqrt(10); 
gray_bits = [0 0; 0 1; 1 1; 1 0];
A_16QAM = zeros(1, 16);
bit_table_16 = zeros(16, 4);
idx = 1;
for i = 1:4
    for q = 1:4
        A_16QAM(idx) = pam_vals(i) + 1j * pam_vals(q);
        bit_table_16(idx, :) = [gray_bits(i,:), gray_bits(q,:)];
        idx = idx + 1;
    end
end

%% =========================================================
%% Adım 2 — BER Simülasyon Dizileri ve Matrisler
%% =========================================================
snr_db_vec   = 0:2:24; 
EbN0_qpsk_dB  = snr_db_vec - 10*log10(2);
EbN0_16qam_dB = snr_db_vec - 10*log10(4);

h_sat_km  = 600;
theta_deg = 30;
speed_list = [0, 150, 300];
N_speeds   = length(speed_list);

% Depolama Matrisleri (SADECE LEO)
ber_qpsk_leo   = nan(N_speeds, length(snr_db_vec));
ber_16qam_leo  = nan(N_speeds, length(snr_db_vec));

sc_qpsk_leo   = nan(N_speeds, length(snr_db_vec));
sc_16qam_leo  = nan(N_speeds, length(snr_db_vec));

% Jammer (JSR) Matrisleri
JSR_dB_vec = [0, 5, 10, 15, 20];
n_JSR      = length(JSR_dB_vec);
n_SNR      = length(snr_db_vec);

sc_qpsk_leo_jsr   = nan(N_speeds, n_JSR, n_SNR);
sc_16qam_leo_jsr  = nan(N_speeds, n_JSR, n_SNR);
ber_qpsk_leo_jsr  = nan(N_speeds, n_JSR, n_SNR);
ber_16qam_leo_jsr = nan(N_speeds, n_JSR, n_SNR);

fd_list = zeros(1, N_speeds);

%% =========================================================
%% Adım 3 — LEO / EVA KANALI VE MP ALICISI 
%% =========================================================
for si = 1:N_speeds
    v_kmh = speed_list(si);
    [h_gains, tau_ns, fd_taps] = eva_channel(v_kmh, h_sat_km, theta_deg);
    h_gains = h_gains / norm(h_gains); % Enerji koruması
    P_paths = length(h_gains);
    
    taps_delay = round(tau_ns * 1e-9 * M * delta_f); 
    taps_dopp  = round(fd_taps / (delta_f / N));
    fd_list(si) = max(fd_taps);
    
    % Sparse DD Kanal Matrisi (H_sparse)
    row_idx = zeros(MN * P_paths, 1); col_idx = zeros(MN * P_paths, 1); vals = zeros(MN * P_paths, 1);
    idx_cnt = 1;
    for p = 1:P_paths
        for n = 0:N-1
            for m = 0:M-1
                m_idx = mod(m + taps_delay(p), M); n_idx = mod(n + taps_dopp(p), N);
                col = n * M + m + 1; row = n_idx * M + m_idx + 1;
                phase = exp(1j * 2 * pi * (m - taps_delay(p)) * taps_dopp(p) / (M * N));
                row_idx(idx_cnt) = row; col_idx(idx_cnt) = col; vals(idx_cnt) = h_gains(p) * phase; 
                idx_cnt = idx_cnt + 1;
            end
        end
    end
    H_sparse = sparse(row_idx, col_idx, vals, MN, MN);
    H_power = max(sum(abs(H_sparse).^2, 1).', 1e-10);        
    H_abs2 = abs(H_sparse).^2; H_abs2_T = H_abs2.';
    
    fprintf('\n=== LEO BER | v=%d km/h | MP Alici Calisiyor ===\n', v_kmh);
    
    for ki = 1:length(snr_db_vec)
        snr_db = snr_db_vec(ki);
        thermal_noise_var = 1 / (2 * 10^(snr_db/10)); 
        noise_t = sqrt(thermal_noise_var) * (randn(MN,1) + 1j*randn(MN,1));
        
        %% QPSK İletimi
        bits_qpsk = randi([0 1], MN, 2);
        x_qpsk = A_QPSK(bits_qpsk(:,1)*2 + bits_qpsk(:,2) + 1).';
        y_qpsk_clean = H_sparse * x_qpsk;
        rx_qpsk = y_qpsk_clean + noise_t;
        
        P_prob = ones(MN, 4) / 4;
        for iter = 1:8 % Hizlandirilmis MP iterasyonu
            E_x = sum(P_prob .* A_QPSK, 2);
            Var_x = max(sum(P_prob .* (abs(A_QPSK).^2), 2) - abs(E_x).^2, 1e-10);
            r = rx_qpsk - H_sparse * E_x; z = E_x + (H_sparse' * r) ./ H_power;
            var_eff = max((thermal_noise_var + H_abs2_T * (H_abs2 * Var_x)) ./ (H_power.^2), 1e-4);
            
            P_new = zeros(MN, 4);
            for j = 1:4
                P_new(:, j) = exp(max(- (abs(z - A_QPSK(j)).^2) ./ var_eff, -50));
            end
            P_prob = 0.4 * (P_new ./ sum(P_new, 2)) + 0.6 * P_prob;
        end
        [~, max_idx] = max(P_prob, [], 2); x_hat = A_QPSK(max_idx).';
        bits_hat_qpsk = zeros(MN, 2);
        bits_hat_qpsk(real(x_hat) < 0, 1) = 1; bits_hat_qpsk(imag(x_hat) < 0, 2) = 1;
        ber_qpsk_leo(si, ki) = sum(bits_qpsk(:) ~= bits_hat_qpsk(:)) / (MN*2);
        
        %% Gizlilik Kapasitesi (SC LEO)
        EsN0_qpsk_dB  = EbN0_qpsk_dB(ki)  + 10*log10(2);
        EsN0_eff_qpsk = EsN0_qpsk_dB; 
        [sc_qpsk_leo(si,ki), ~, ~] = wiretap_model(EsN0_eff_qpsk, EsN0_eff_qpsk - delta_Eve_dB);

        %% KRİTİK: JSR Simülasyonu (Sadece 300 km/h ve belirli SNR'larda çalışsın)
        if v_kmh == 300 && (snr_db == 10 || snr_db == 14 || snr_db == 20)
            for j = 1:n_JSR
                [noise_j, total_var, ~, sc_val, ~, ~] = barrage_jammer_model_local(y_qpsk_clean, JSR_dB_vec(j), EsN0_qpsk_dB, EsN0_qpsk_dB - delta_Eve_dB, thermal_noise_var);
                rx_j = y_qpsk_clean + noise_t + noise_j;
                
                % Jammer altı MP Alıcı
                P_prob_j = ones(MN, 4) / 4;
                for iter = 1:5 
                    E_x = sum(P_prob_j .* A_QPSK, 2);
                    Var_x = max(sum(P_prob_j .* (abs(A_QPSK).^2), 2) - abs(E_x).^2, 1e-10);
                    r = rx_j - H_sparse * E_x; z = E_x + (H_sparse' * r) ./ H_power;
                    var_eff = max((total_var + H_abs2_T * (H_abs2 * Var_x)) ./ (H_power.^2), 1e-4);
                    P_new = zeros(MN, 4);
                    for j_idx = 1:4
                        P_new(:, j_idx) = exp(max(- (abs(z - A_QPSK(j_idx)).^2) ./ var_eff, -50));
                    end
                    P_prob_j = 0.4 * (P_new ./ sum(P_new, 2)) + 0.6 * P_prob_j;
                end
                [~, max_idx] = max(P_prob_j, [], 2); x_hat = A_QPSK(max_idx).';
                b_hat = zeros(MN, 2); b_hat(real(x_hat) < 0, 1) = 1; b_hat(imag(x_hat) < 0, 2) = 1;
                
                ber_qpsk_leo_jsr(si,j,ki) = sum(bits_qpsk(:) ~= b_hat(:)) / (MN*2);
                sc_qpsk_leo_jsr(si,j,ki) = sc_val;
            end
        end
        fprintf('  SNR: %2d dB | BER: %.3e\n', snr_db, ber_qpsk_leo(si, ki));
    end
end

%% =========================================================
%% GRAFİK ÇİZİMLERİ (ŞULE FORMATI, AWGN HARİÇ)
%% =========================================================
colors  = {'r','m',[0.8 0.4 0]}; markers = {'s-','o-','^-'};
EsN0_lin_vec = 10.^(snr_db_vec/10);
ber_th_qpsk  = 0.5 * erfc(sqrt(EsN0_lin_vec/2)); % Sadece referans için hesaplandı

%% Grafik 1: QPSK LEO (Teorik referans ile)
figure('Position',[50 100 900 580]);
semilogy(EbN0_qpsk_dB, ber_th_qpsk, 'k--','LineWidth',2,'DisplayName','Teorik QPSK (Referans)');
hold on; grid on;
for si=1:N_speeds
    semilogy(EbN0_qpsk_dB, ber_qpsk_leo(si,:), markers{si}, 'Color',colors{si},'LineWidth',1.8,'MarkerSize',7,'MarkerFaceColor',colors{si}, 'DisplayName',sprintf('Sim. OTFS LEO v=%d km/h',speed_list(si)));
end
ylim([1e-5 1]); xlim([-2 22]); xlabel('E_b/N_0 (dB)'); ylabel('BER');
title('Grafik 1: OTFS QPSK BER — LEO Kanalı (MP Alıcı)'); legend('Location','southwest');

%% Grafik 4: Hıza Göre BER Bar Grafiği (QPSK)
target_snrs = [10 14 18]; bar_data_qpsk = zeros(N_speeds, length(target_snrs));
for ti = 1:length(target_snrs)
    [~, snr_i] = min(abs(snr_db_vec - target_snrs(ti)));
    bar_data_qpsk(:,ti) = ber_qpsk_leo(:, snr_i);
end
figure('Position',[200 50 600 500]);
bar(categorical({'0 km/h','150 km/h','300 km/h'}), bar_data_qpsk);
set(gca,'YScale','log'); grid on; ylim([1e-5 1]);
legend(arrayfun(@(x) sprintf('%d dB',x), target_snrs,'UniformOutput',false));
title('Grafik 4: OTFS QPSK LEO: Hız vs BER'); ylabel('BER'); xlabel('İHA Hızı');

%% Grafik 5 & 6: SC LEO
figure('Position',[250 100 900 520]); hold on; grid on;
for si = 1:N_speeds
    plot(EbN0_qpsk_dB, sc_qpsk_leo(si,:), markers{si}(1:2), 'Color', colors{si}, 'LineWidth', 1.8, 'DisplayName', sprintf('OTFS LEO %d km/h', speed_list(si)));
end
xlabel('E_b/N_0 [dB]'); ylabel('Secrecy Capacity [bit/s/Hz]');
title('Grafik 5&6: OTFS LEO Gizlilik Kapasitesi (Wyner 1975)'); legend('Location', 'northwest');

%% Grafik 8: JSR — BER Etkisi (LEO, QPSK, 300 km/h)
figure('Position',[400 100 900 520]); hold on; grid on;
si_300 = 3; jsr_colors = {'b','g','r','m','k'};
valid_snrs = find(~isnan(ber_qpsk_leo_jsr(si_300,1,:)));
for j = 1:n_JSR
    semilogy(EbN0_qpsk_dB(valid_snrs), squeeze(ber_qpsk_leo_jsr(si_300,j,valid_snrs)), 'Color', jsr_colors{j}, 'LineWidth', 1.8, 'Marker','x', 'DisplayName', sprintf('JSR = %d dB', JSR_dB_vec(j)));
end
xlabel('E_b/N_0 [dB]'); ylabel('BER'); ylim([1e-3 1]); set(gca, 'YScale', 'log');
title('Grafik 8: OTFS JSR Etkisi — BER (300 km/h, MP Alıcı)'); legend('Location', 'northeast');

%% Grafik 11: JSR — SC Etkisi (LEO, QPSK, 300 km/h)
figure('Position',[450 100 900 520]); hold on; grid on;
for j = 1:n_JSR
    plot(EbN0_qpsk_dB(valid_snrs), squeeze(sc_qpsk_leo_jsr(si_300,j,valid_snrs)), 'Color', jsr_colors{j}, 'LineWidth', 1.8, 'Marker','x', 'DisplayName', sprintf('JSR = %d dB', JSR_dB_vec(j)));
end
xlabel('E_b/N_0 [dB]'); ylabel('Secrecy Capacity [bit/s/Hz]');
title('Grafik 11: OTFS JSR Etkisi — SC (300 km/h)'); legend('Location', 'northwest');

save('otfs_wiretap_results.mat', 'snr_db_vec', 'ber_qpsk_leo', 'sc_qpsk_leo', 'JSR_dB_vec', 'sc_qpsk_leo_jsr', 'ber_qpsk_leo_jsr', 'speed_list');
fprintf('\n>>> Simulasyon tamamlandi. AWGN haric grafikler cizildi ve "otfs_wiretap_results.mat" kaydedildi.\n');

%% --- LOKAL FONKSİYON ---
function [jammer_noise, total_noise_var, P_jammer, SC, C_Bob, C_Eve] = barrage_jammer_model_local(rx_signal, JSR_dB, SNR_Bob_dB, SNR_Eve_dB, thermal_noise_var)
    [rows, cols] = size(rx_signal); P_signal = mean(abs(rx_signal(:)).^2);
    P_jammer = P_signal * 10^(JSR_dB / 10);
    jammer_noise = sqrt(P_jammer / 2) * (randn(rows, cols) + 1j * randn(rows, cols));
    total_noise_var = thermal_noise_var + (P_jammer / 2);
    SNR_Bob_eff_dB = SNR_Bob_dB - JSR_dB;
    [SC, C_Bob, C_Eve] = wiretap_model(SNR_Bob_eff_dB, SNR_Eve_dB);
end