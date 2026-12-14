%% =========================================================
%% TÜBİTAK 2242 — OTFS Sistem Simülasyonu (Nihai LEO Sürümü)
%% Yazarlar: Semih Ruşen Ünüvar & Şule Betül Budak
%% - AWGN testleri ÇIKARILDI (Sadece LEO/EVA Kanalı)
%% - Orijinal barrage_jammer_model dosyasına sadık kalındı
%% - Ana kodda Hedef SINR (Target SINR) optimizasyonu yapıldı
%% - Grafik 1, 2 ve 3 için logaritmik 0 (Sıfır) filtrelemesi eklendi
%% =========================================================
clear; clc; close all;

%% 1. Parametreler
M = 512; N = 128; MN = M * N; delta_f = 15e3; fc = 1.5e9;
delta_Eve_dB = 7; h_sat_km = 600; theta_deg = 30;

% --- QPSK Sembol Takımyıldızı ---
A_QPSK = [1+1j, 1-1j, -1+1j, -1-1j] / sqrt(2);

% --- 16-QAM Sembol Takımyıldızı (Gray Kodlu) ---
pam_vals = [-3, -1, 1, 3] / sqrt(10);
gray_bits = [0 0; 0 1; 1 1; 1 0];
A_16QAM = zeros(1, 16); bit_table_16 = zeros(16, 4); idx = 1;
for i = 1:4
    for q = 1:4
        A_16QAM(idx) = pam_vals(i) + 1j*pam_vals(q);
        bit_table_16(idx,:) = [gray_bits(i,:), gray_bits(q,:)];
        idx = idx + 1;
    end
end

% --- SNR / Eb/N0 eksenleri ---
snr_db_vec    = 0:2:24;   % Es/N0 ekseni [dB]
EbN0_qpsk_dB  = snr_db_vec - 10*log10(2);   % QPSK: 2 bit/sembol
EbN0_16qam_dB = snr_db_vec - 10*log10(4);   % 16-QAM: 4 bit/sembol

% --- Hız / JSR vektörleri ---
speed_list = [0, 150, 300]; N_speeds = length(speed_list);
JSR_dB_vec  = [0, 5, 10, 15, 20]; n_JSR = length(JSR_dB_vec); n_SNR = length(snr_db_vec);

% --- Sonuç dizileri ---
ber_qpsk_leo    = nan(N_speeds, n_SNR); ber_16qam_leo   = nan(N_speeds, n_SNR);
sc_qpsk_leo     = nan(N_speeds, n_SNR); sc_16qam_leo    = nan(N_speeds, n_SNR);

ber_qpsk_leo_jsr  = nan(N_speeds, n_JSR, n_SNR);
ber_16qam_leo_jsr = nan(N_speeds, n_JSR, n_SNR);
sc_qpsk_leo_jsr   = nan(N_speeds, n_JSR, n_SNR);
sc_16qam_leo_jsr  = nan(N_speeds, n_JSR, n_SNR);

%% 2. LEO Simülasyonu
%% 2. LEO Simülasyonu ve Kanal Etkisi Analizi
for si = 1:N_speeds
    v_kmh = speed_list(si);
    
    % --- KANAL ÇAĞRISI VE SONUÇLARIN DÖKÜMÜ ---
    [h_gains, tau_ns, fd_taps] = eva_channel(v_kmh, h_sat_km, theta_deg);
    h_gains = h_gains / norm(h_gains); % Enerji normalizasyonu
    P_paths = length(h_gains);
    
    fprintf('\n=========================================================\n');
    fprintf('=== LEO SİMÜLASYONU | Hız: %d km/h ===\n', v_kmh);
    fprintf('--- EVA KANAL SONUÇLARI (Path-by-Path) ---\n');
    fprintf('%-8s | %-20s | %-12s | %-12s\n','Yol No','Karmaşık Kazanç (h)','Gecikme(ns)','Doppler(Hz)');
    fprintf('%s\n', repmat('-',1,60));
    for p = 1:P_paths
        fprintf('%-8d | %10.4f + %10.4fi | %-12.2f | %-12.2f\n', ...
                p, real(h_gains(p)), imag(h_gains(p)), tau_ns(p), fd_taps(p));
    end
    fprintf('=========================================================\n');

    % --- KANAL MATRİSİ OLUŞTURMA ---
    taps_delay = round(tau_ns * 1e-9 * M * delta_f);
    taps_dopp  = round(fd_taps / (delta_f / N));
    row_idx = zeros(MN * P_paths, 1); col_idx = zeros(MN * P_paths, 1); vals = zeros(MN * P_paths, 1); idx_cnt = 1;
    for p = 1:P_paths
        for n = 0:N-1
            for m = 0:M-1
                m_idx = mod(m + taps_delay(p), M); n_idx = mod(n + taps_dopp(p),  N);
                row_idx(idx_cnt) = n_idx * M + m_idx + 1; col_idx(idx_cnt) = n * M + m + 1;
                vals(idx_cnt) = h_gains(p) * exp(1j * 2*pi * (m - taps_delay(p)) * taps_dopp(p) / MN);
                idx_cnt = idx_cnt + 1;
            end
        end
    end
    H_sparse = sparse(row_idx, col_idx, vals, MN, MN);
    H_power = max(sum(abs(H_sparse).^2, 1).', 1e-10); H_abs2 = abs(H_sparse).^2;

    % --- MODÜLASYON DEĞİŞİM GRAFİKLERİ (Scatter Plot) ---
    % Sadece 300 km/h hızda ve yüksek SNR'da (temiz bozulmayı görmek için) bir örnek alıyoruz
    if v_kmh == 300
        sample_snr = 20; % 20 dB'de gürültüden ziyade kanal bozulmasını görürüz
        noise_var_sample = 1 / (2 * 10^(sample_snr/10));
        
        % QPSK Örneği
        tx_q_sample = A_QPSK(randi([1 4], MN, 1)).';
        rx_q_raw = H_sparse * tx_q_sample + sqrt(noise_var_sample)*(randn(MN,1)+1j*randn(MN,1));
        
        % 16-QAM Örneği
        tx_16_sample = A_16QAM(randi([1 16], MN, 1)).';
        rx_16_raw = H_sparse * tx_16_sample + sqrt(noise_var_sample)*(randn(MN,1)+1j*randn(MN,1));
        
        figure('Name', sprintf('Modülasyon Değişimi (v=%d km/h)', v_kmh), 'Position', [100 100 1000 450]);
        subplot(1,2,1); plot(rx_q_raw, '.', 'Color', [0.8 0 0]); grid on; axis square;
        hold on; plot(A_QPSK, 'ko', 'MarkerFaceColor', 'y', 'MarkerSize', 8);
        title('QPSK: EVA Kanalı Sonrası Bozulma'); xlabel('In-Phase'); ylabel('Quadrature');
        
        subplot(1,2,2); plot(rx_16_raw, '.', 'Color', [0 0 0.8]); grid on; axis square;
        hold on; plot(A_16QAM, 'ko', 'MarkerFaceColor', 'y', 'MarkerSize', 6);
        title('16-QAM: EVA Kanalı Sonrası Bozulma'); xlabel('In-Phase'); ylabel('Quadrature');
        sgtitle(sprintf('İHA Hızı %d km/h: Doppler ve Multipath Etkisi', v_kmh));
    end

    % --- ANA SNR DÖNGÜSÜ (BER/SC HESAPLARI) ---
    for ki = 1:n_SNR
        snr_db = snr_db_vec(ki);
        thermal_noise_var = 1 / (2 * 10^(snr_db/10));

        % Es/N0 = snr_db_vec(ki) her iki modülasyon için (log dönüşümü sadeleşti)
        EsN0_dB = snr_db_vec(ki);  % = EbN0_qpsk_dB(ki)+log10(2) = EbN0_16qam_dB(ki)+log10(4)

        % --- Termal gürültü ---
        noise_t = sqrt(thermal_noise_var) * (randn(MN,1) + 1j*randn(MN,1));

        %% ── TEMİZ KANAL İLETİMİ ──────────────────────────────────────────

        % ── QPSK ──
        bits_qpsk = randi([0 1], MN, 2);
        x_qpsk    = A_QPSK(bits_qpsk(:,1)*2 + bits_qpsk(:,2) + 1).';
        y_qpsk_clean = H_sparse * x_qpsk;
        rx_qpsk   = y_qpsk_clean + noise_t;

        P_prob = ones(MN, 4) / 4;
        for iter = 1:10
            E_x   = sum(P_prob .* A_QPSK, 2);
            Var_x = max(sum(P_prob .* abs(A_QPSK).^2, 2) - abs(E_x).^2, 1e-10);
            z     = E_x + (H_sparse' * (rx_qpsk - H_sparse * E_x)) ./ H_power;
            % DÜZELTİLMİŞ: H_abs2 * Var_x  (tek seyrek matvec, hız + bellek iyileşmesi)
            var_eff = max((thermal_noise_var + H_abs2 * Var_x) ./ H_power.^2, 1e-4);
            P_new = zeros(MN, 4);
            for j_idx = 1:4
                P_new(:,j_idx) = exp(max(-abs(z - A_QPSK(j_idx)).^2 ./ var_eff, -50));
            end
            P_prob = 0.4 * (P_new ./ sum(P_new,2)) + 0.6 * P_prob;
        end
        [~, max_idx] = max(P_prob, [], 2); x_hat = A_QPSK(max_idx).';
        b_hat = zeros(MN, 2);
        b_hat(real(x_hat)<0,1) = 1; b_hat(imag(x_hat)<0,2) = 1;
        ber_qpsk_leo(si, ki) = sum(bits_qpsk(:) ~= b_hat(:)) / (MN*2);

        % ── 16-QAM ──
        sym_idx_16 = randi([1 16], MN, 1);
        bits_16    = bit_table_16(sym_idx_16, :);
        x_16qam    = A_16QAM(sym_idx_16).';
        y_16qam_clean = H_sparse * x_16qam;
        rx_16qam   = y_16qam_clean + noise_t;

        P_prob_16 = ones(MN, 16) / 16;
        for iter = 1:15
            E_x   = sum(P_prob_16 .* A_16QAM, 2);
            Var_x = max(sum(P_prob_16 .* abs(A_16QAM).^2, 2) - abs(E_x).^2, 1e-10);
            z     = E_x + (H_sparse' * (rx_16qam - H_sparse * E_x)) ./ H_power;
            % DÜZELTİLMİŞ: H_abs2 * Var_x
            var_eff = max((thermal_noise_var + H_abs2 * Var_x) ./ H_power.^2, 1e-5);
            P_new = zeros(MN, 16);
            for j_idx = 1:16
                P_new(:,j_idx) = exp(max(-abs(z - A_16QAM(j_idx)).^2 ./ var_eff, -50));
            end
            P_prob_16 = 0.5 * (P_new ./ sum(P_new,2)) + 0.5 * P_prob_16;
        end
        [~, max_idx_16] = max(P_prob_16, [], 2);
        b_hat_16 = bit_table_16(max_idx_16, :);
        ber_16qam_leo(si, ki) = sum(bits_16(:) ~= b_hat_16(:)) / (MN*4);

        % ── SC (temiz kanal): wiretap_model yalnızca SNR/delta_Eve alır ──
        % NOT: SC hıza bağlı değildir; tüm hızlar için aynı değer üretilir.
        % Grafik 5'te eğriler birbiriyle örtüşeceğinden modülasyon bazlı
        % iki grup (QPSK / 16-QAM) çizilmekte, hız efsanesi bilgi amaçlıdır.
        [sc_qpsk_leo(si,ki),  ~, ~] = wiretap_model(EsN0_dB, EsN0_dB - delta_Eve_dB);
        [sc_16qam_leo(si,ki), ~, ~] = wiretap_model(EsN0_dB, EsN0_dB - delta_Eve_dB);

        %% ── JAMMER EKLENTİSİ ─────────────────────────────────────────────
        for jsr_idx = 1:n_JSR

            % SC değerlerini barrage_jammer_model'den çek (orijinal fonksiyon değişmedi)
            [~,~,~, sc_val_q,  ~,~] = barrage_jammer_model(y_qpsk_clean,   JSR_dB_vec(jsr_idx), EsN0_dB, EsN0_dB - delta_Eve_dB, thermal_noise_var);
            [~,~,~, sc_val_16, ~,~] = barrage_jammer_model(y_16qam_clean,  JSR_dB_vec(jsr_idx), EsN0_dB, EsN0_dB - delta_Eve_dB, thermal_noise_var);

            % Hedef SINR → ek jammer gürültüsü varyansı (Şule'nin teorik modeli)
            target_SINR_lin_q  = 10^((EsN0_dB - JSR_dB_vec(jsr_idx)) / 10);
            total_var_q  = 1 / (2 * target_SINR_lin_q);
            noise_j_q    = sqrt(max(0, total_var_q - thermal_noise_var)) * ...
                           (randn(MN,1) + 1j*randn(MN,1));
            rx_j_q = y_qpsk_clean + noise_t + noise_j_q;

            target_SINR_lin_16 = 10^((EsN0_dB - JSR_dB_vec(jsr_idx)) / 10);
            total_var_16 = 1 / (2 * target_SINR_lin_16);
            noise_j_16   = sqrt(max(0, total_var_16 - thermal_noise_var)) * ...
                           (randn(MN,1) + 1j*randn(MN,1));
            rx_j_16 = y_16qam_clean + noise_t + noise_j_16;

            % ── QPSK Jammer Alıcısı ──
            P_prob_jq = ones(MN, 4) / 4;
            for iter = 1:5
                E_x   = sum(P_prob_jq .* A_QPSK, 2);
                Var_x = max(sum(P_prob_jq .* abs(A_QPSK).^2, 2) - abs(E_x).^2, 1e-10);
                z     = E_x + (H_sparse' * (rx_j_q - H_sparse * E_x)) ./ H_power;
                % DÜZELTİLMİŞ: H_abs2 * Var_x
                var_eff = max((total_var_q + H_abs2 * Var_x) ./ H_power.^2, 1e-4);
                P_new = zeros(MN, 4);
                for j_idx = 1:4
                    P_new(:,j_idx) = exp(max(-abs(z - A_QPSK(j_idx)).^2 ./ var_eff, -50));
                end
                P_prob_jq = 0.4 * (P_new ./ sum(P_new,2)) + 0.6 * P_prob_jq;
            end
            [~, max_idx] = max(P_prob_jq, [], 2); x_hat = A_QPSK(max_idx).';
            b_hat_jq = zeros(MN, 2);
            b_hat_jq(real(x_hat)<0,1) = 1; b_hat_jq(imag(x_hat)<0,2) = 1;
            ber_qpsk_leo_jsr(si, jsr_idx, ki)  = sum(bits_qpsk(:) ~= b_hat_jq(:)) / (MN*2);
            sc_qpsk_leo_jsr(si, jsr_idx, ki)   = sc_val_q;

            % ── 16-QAM Jammer Alıcısı ──
            P_prob_j16 = ones(MN, 16) / 16;
            for iter = 1:5
                E_x   = sum(P_prob_j16 .* A_16QAM, 2);
                Var_x = max(sum(P_prob_j16 .* abs(A_16QAM).^2, 2) - abs(E_x).^2, 1e-10);
                z     = E_x + (H_sparse' * (rx_j_16 - H_sparse * E_x)) ./ H_power;
                % DÜZELTİLMİŞ: H_abs2 * Var_x
                var_eff = max((total_var_16 + H_abs2 * Var_x) ./ H_power.^2, 1e-5);
                P_new = zeros(MN, 16);
                for j_idx = 1:16
                    P_new(:,j_idx) = exp(max(-abs(z - A_16QAM(j_idx)).^2 ./ var_eff, -50));
                end
                P_prob_j16 = 0.5 * (P_new ./ sum(P_new,2)) + 0.5 * P_prob_j16;
            end
            [~, max_idx] = max(P_prob_j16, [], 2);
            b_hat_j16 = bit_table_16(max_idx, :);
            ber_16qam_leo_jsr(si, jsr_idx, ki)  = sum(bits_16(:) ~= b_hat_j16(:)) / (MN*4);
            sc_16qam_leo_jsr(si, jsr_idx, ki)   = sc_val_16;
        end

        fprintf('SNR: %2d dB | QPSK BER: %.3e | 16QAM BER: %.3e\n', ...
                snr_db, ber_qpsk_leo(si,ki), ber_16qam_leo(si,ki));
    end  % ki (SNR döngüsü)
end  % si (hız döngüsü)

%% 3. GRAFİK ÇİZİMLERİ (LEO/EVA Odaklı Başlıklar)
colors  = {'r', 'm', [0.8 0.4 0]};
markers = {'s-', 'o-', '^-'};
jsr_colors  = {'b','g','r','m','k'};
jsr_markers = {'-o', '-s', '-^', '-d', '-p'};

% Teorik BER referansları
ber_th_qpsk  = 0.5  * erfc(sqrt(10.^(EbN0_qpsk_dB/10)));
ber_th_16qam = (3/8)* erfc(sqrt(2/5 * 10.^(EbN0_16qam_dB/10)));

%% ── Grafik 1: QPSK BER ──────────────────────────────────────────────────
figure('Position',[50 100 900 580]);
semilogy(EbN0_qpsk_dB, ber_th_qpsk, 'k--','LineWidth',2,'DisplayName','Teorik QPSK (Referans)');
hold on; grid on;
for si = 1:N_speeds
    v = ber_qpsk_leo(si,:) > 0;
    semilogy(EbN0_qpsk_dB(v), ber_qpsk_leo(si,v), markers{si}, ...
        'Color', colors{si}, 'LineWidth', 1.8, ...
        'DisplayName', sprintf('Sim. OTFS LEO/EVA %d km/h', speed_list(si)));
end
ylim([1e-5 1]); xlabel('E_b/N_0 (dB)'); ylabel('BER');
title('Grafik 1: OTFS QPSK BER — LEO/EVA Kanalı Performansı'); legend('Location','southwest');

%% ── Grafik 2: 16-QAM BER ────────────────────────────────────────────────
figure('Position',[100 100 900 580]);
semilogy(EbN0_16qam_dB, ber_th_16qam, 'k--','LineWidth',2,'DisplayName','Teorik 16-QAM (Referans)');
hold on; grid on;
for si = 1:N_speeds
    v = ber_16qam_leo(si,:) > 0;
    semilogy(EbN0_16qam_dB(v), ber_16qam_leo(si,v), markers{si}, ...
        'Color', colors{si}, 'LineWidth', 1.8, ...
        'DisplayName', sprintf('Sim. OTFS LEO/EVA %d km/h', speed_list(si)));
end
ylim([1e-5 1]); xlabel('E_b/N_0 (dB)'); ylabel('BER');
title('Grafik 2: OTFS 16-QAM BER — LEO/EVA Kanalı Performansı'); legend('Location','southwest');

%% ── Grafik 3: QPSK + 16-QAM Birleşik ───────────────────────────────────
figure('Position',[150 100 1000 620]);
semilogy(EbN0_qpsk_dB,  ber_th_qpsk,  'k--','LineWidth',2,'DisplayName','Teorik QPSK');
hold on; grid on;
semilogy(EbN0_16qam_dB, ber_th_16qam, 'k:' ,'LineWidth',2,'DisplayName','Teorik 16-QAM');
for si = 1:N_speeds
    vq  = ber_qpsk_leo(si,:)  > 0;
    v16 = ber_16qam_leo(si,:) > 0;
    semilogy(EbN0_qpsk_dB(vq),   ber_qpsk_leo(si,vq),  's-', ...
        'Color', colors{si}, 'LineWidth', 1.5, ...
        'DisplayName', sprintf('QPSK LEO/EVA %d km/h',  speed_list(si)));
    semilogy(EbN0_16qam_dB(v16), ber_16qam_leo(si,v16), '^-', ...
        'Color', colors{si}, 'LineWidth', 1.5, ...
        'DisplayName', sprintf('16QAM LEO/EVA %d km/h', speed_list(si)));
end
ylim([1e-5 1]); xlabel('E_b/N_0 (dB)'); ylabel('BER');
title('Grafik 3: OTFS BER Özeti — QPSK ve 16-QAM (LEO/EVA Senaryoları)');
legend('Location','southwest','NumColumns',2);

%% ── Grafik 4: Bar — Hız vs BER ──────────────────────────────────────────
targets = [10 14 18];
bar_q  = zeros(N_speeds, 3);
bar_16 = zeros(N_speeds, 3);
for ti = 1:3
    [~,idx_t] = min(abs(snr_db_vec - targets(ti)));
    for si = 1:N_speeds
        bar_q(si,ti)  = max(ber_qpsk_leo(si,idx_t),  eps);
        bar_16(si,ti) = max(ber_16qam_leo(si,idx_t), eps);
    end
end
speed_labels = categorical({'0 km/h','150 km/h','300 km/h'});
figure('Position',[200 50 900 520]);
subplot(1,2,1); bar(speed_labels, bar_q); set(gca,'YScale','log'); grid on;
legend({'10 dB','14 dB','18 dB'},'Location','northeast');
title('QPSK (LEO/EVA)'); ylabel('BER'); ylim([1e-5 1]);
subplot(1,2,2); bar(speed_labels, bar_16); set(gca,'YScale','log'); grid on;
legend({'10 dB','14 dB','18 dB'},'Location','northeast');
title('16-QAM (LEO/EVA)'); ylabel('BER'); ylim([1e-5 1]);
sgtitle('Grafik 4: Mobilite Analizi — Hız vs BER Karşılaştırması (LEO/EVA)');

%% ── Grafik 5: Gizlilik Kapasitesi ───────────────────────────────────────
figure('Position',[300 100 950 540]);
hold on; grid on;
for si = 1:N_speeds
    plot(EbN0_qpsk_dB,  sc_qpsk_leo(si,:),  '--', 'Color', colors{si}, 'LineWidth', 1.8, ...
        'DisplayName', sprintf('QPSK LEO/EVA %d km/h', speed_list(si)));
    plot(EbN0_16qam_dB, sc_16qam_leo(si,:), '-',  'Color', colors{si}, 'LineWidth', 1.8, ...
        'DisplayName', sprintf('16-QAM LEO/EVA %d km/h', speed_list(si)));
end
xlabel('E_b/N_0 [dB]'); ylabel('Gizlilik Kapasitesi (bit/s/Hz)');
title('Grafik 5: Fiziksel Katman Güvenliği — LEO/EVA Gizlilik Kapasitesi (Wyner 1975)');
legend('Location','northwest','NumColumns',2);

%% ── Grafik 6: JSR Etkisi — QPSK BER (300 km/h) ──────────────────────────
si_300 = 3;
figure('Position',[400 100 950 540]);
hold on; grid on;
for jsr_idx = 1:n_JSR
    v_j = squeeze(ber_qpsk_leo_jsr(si_300, jsr_idx, :)) > 0;
    semilogy(EbN0_qpsk_dB(v_j), squeeze(ber_qpsk_leo_jsr(si_300, jsr_idx, v_j)), ...
        jsr_markers{jsr_idx}, 'Color', jsr_colors{jsr_idx}, 'LineWidth', 1.8, ...
        'MarkerSize', 6, 'DisplayName', sprintf('JSR = %d dB', JSR_dB_vec(jsr_idx)));
end
xlabel('E_b/N_0 [dB]'); ylabel('BER');
ylim([1e-4 1]); set(gca,'YScale','log');
title('Grafik 6: Elektronik Harp Analizi — QPSK BER vs JSR (LEO/EVA 300 km/h)');
legend('Location','northeast');

%% ── Grafik 7: JSR Etkisi — 16-QAM BER (300 km/h) ────────────────────────
figure('Position',[450 100 950 540]);
hold on; grid on;
for jsr_idx = 1:n_JSR
    v_j = squeeze(ber_16qam_leo_jsr(si_300, jsr_idx, :)) > 0;
    semilogy(EbN0_16qam_dB(v_j), squeeze(ber_16qam_leo_jsr(si_300, jsr_idx, v_j)), ...
        jsr_markers{jsr_idx}, 'Color', jsr_colors{jsr_idx}, 'LineWidth', 1.8, ...
        'MarkerSize', 6, 'DisplayName', sprintf('JSR = %d dB', JSR_dB_vec(jsr_idx)));
end
xlabel('E_b/N_0 [dB]'); ylabel('BER');
ylim([1e-4 1]); set(gca,'YScale','log');
title('Grafik 7: Elektronik Harp Analizi — 16-QAM BER vs JSR (LEO/EVA 300 km/h)');
legend('Location','northeast');

%% ── Grafik 8: JSR Etkisi — QPSK SC (300 km/h) ───────────────────────────
figure('Position',[500 100 950 540]);
hold on; grid on;
for jsr_idx = 1:n_JSR
    plot(EbN0_qpsk_dB, squeeze(sc_qpsk_leo_jsr(si_300, jsr_idx, :)), ...
        jsr_markers{jsr_idx}, 'Color', jsr_colors{jsr_idx}, 'LineWidth', 1.8, ...
        'MarkerSize', 6, 'DisplayName', sprintf('JSR = %d dB', JSR_dB_vec(jsr_idx)));
end
xlabel('E_b/N_0 [dB]'); ylabel('SC [bit/s/Hz]');
title('Grafik 8: Karıştırma Altında Güvenlik — QPSK Gizlilik Kapasitesi (LEO/EVA 300 km/h)');
legend('Location','northwest');

%% ── Grafik 9: JSR Etkisi — 16-QAM SC (300 km/h) ─────────────────────────
figure('Position',[550 100 950 540]);
hold on; grid on;
for jsr_idx = 1:n_JSR
    plot(EbN0_16qam_dB, squeeze(sc_16qam_leo_jsr(si_300, jsr_idx, :)), ...
        jsr_markers{jsr_idx}, 'Color', jsr_colors{jsr_idx}, 'LineWidth', 1.8, ...
        'MarkerSize', 6, 'DisplayName', sprintf('JSR = %d dB', JSR_dB_vec(jsr_idx)));
end
xlabel('E_b/N_0 [dB]'); ylabel('SC [bit/s/Hz]');
title('Grafik 9: Karıştırma Altında Güvenlik — 16-QAM Gizlilik Kapasitesi (LEO/EVA 300 km/h)');
legend('Location','northwest');
%% 4. Kaydet
save('otfs_wiretap_results.mat', ...
    'snr_db_vec','ber_qpsk_leo','ber_16qam_leo', ...
    'sc_qpsk_leo','sc_16qam_leo', ...
    'JSR_dB_vec','sc_qpsk_leo_jsr','sc_16qam_leo_jsr', ...
    'ber_qpsk_leo_jsr','ber_16qam_leo_jsr','speed_list');
disp('>>> Simülasyon tamamlandı.');