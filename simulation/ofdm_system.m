%% =========================================================
%% OFDM Sistem Simülasyonu — QPSK ve 16-QAM, AWGN + LEO Kanalı
%% v2: Kanal verileri entegre edildi
%%     - Rician fading (K=10 dB) eklendi
%%     - ICI modeli: Doppler'a göre artan residual bozukluk
%%     - Hız artışı artık BER'i kötüleştirecek şekilde modellendi
%% v3: wiretap_model.m entegre edildi (Grafik 5-6 eklendi)
%% v3-fixed: LEO SC hesabında efektif SNR kullanıldı
%%           (hız farklılıkları artık SC eğrilerine yansıyor)
%% v4-eva: Rician kanal modeli → EVA (Extended Vehicular A) ile değiştirildi
%%         (3GPP TR 36.101 + ITU-R P.618, eva_channel.m çağrısı)
%% v5-jammer: barrage_jammer_model.m entegre edildi
%%            JSR=[0,5,10,15,20] dB için SC ve BER matrisleri eklendi
%%            Grafik 7-8: JSR etkisi (SC ve BER) eklendi
%% Nfft=512, CP=128, delta_f=15 kHz, fc=1.5 GHz
%% UE hızları: 0, 150, 300 km/h
%% =========================================================
clear; clc; close all;

%% =========================================================
%% Adım 1 — Parametreler
%% =========================================================
Nfft    = 512;
CP      = Nfft / 4;        % 128 sample
delta_f = 15e3;
T_sym   = 1 / delta_f;
Fs      = Nfft * delta_f;  % 7.68 MHz
Ns      = Nfft + CP;       % 640
fc      = 1.5e9;
c_light = 3e8;

% Wiretap parametresi
delta_Eve_dB = 7;   % Eve, Bob'dan kaç dB zayıf (Wyner 1975)

fprintf('============================================\n');
fprintf('   OFDM Sistem Parametre Tablosu\n');
fprintf('============================================\n');
fprintf('  Alt tasiyici sayisi   : %d\n',        Nfft);
fprintf('  CP uzunlugu           : %d sample\n', CP);
fprintf('  Alt tasiyici araligi  : %.0f kHz\n',  delta_f/1e3);
fprintf('  Ornekleme frekansi    : %.2f MHz\n',  Fs/1e6);
fprintf('  OFDM sembol suresi    : %.2f us\n',   T_sym*1e6);
fprintf('  CP suresi             : %.2f us\n',   (CP/Fs)*1e6);
fprintf('  CP dahil sembol       : %.2f us\n',   Ns/Fs*1e6);
fprintf('  Tasiyici frekansi     : %.1f GHz\n',  fc/1e9);
fprintf('  Modulasyon            : QPSK ve 16-QAM\n');
fprintf('============================================\n\n');

%% =========================================================
%% Adım 1b — LEO Kanal Tablosu
%% =========================================================
leo_channel = struct();
leo_channel.theta_deg      = 30;
leo_channel.h_sat_km       = 600;

leo_channel.v0.L_dB        = 156.92;
leo_channel.v0.fd_Hz       = 0.00;
leo_channel.v0.delay_ns    = 127.11;

leo_channel.v150.L_dB      = 156.90;
leo_channel.v150.fd_Hz     = 208.33;
leo_channel.v150.delay_ns  = 127.11;

leo_channel.v300.L_dB      = 156.91;
leo_channel.v300.fd_Hz     = 416.67;
leo_channel.v300.delay_ns  = 127.11;

leo_channel.visibility_pct = 5.88;
leo_channel.avail_pct      = 86.2132;

fprintf('--- LEO Kanal Tablosu (theta=30 derece, L-bant) ---\n');
fprintf('%-10s | %-14s | %-12s | %-12s\n','v (km/h)','L_total (dB)','fd (Hz)','delay (ns)');
fprintf('%s\n', repmat('-',1,56));
for v_row = [0 150 300]
    field_name = sprintf('v%d', v_row);
    channel_entry = leo_channel.(field_name);
    fprintf('%-10d | %-14.2f | %-12.2f | %-12.2f\n', ...
            v_row, channel_entry.L_dB, channel_entry.fd_Hz, channel_entry.delay_ns);
end
fprintf('\nSistem Kullanilabilirligi: %%%.4f\n', leo_channel.avail_pct);
fprintf('Gorunme Yuzdesi (theta=30): %%%.2f\n\n', leo_channel.visibility_pct);

%% =========================================================
%% 16-QAM Referans Tablosu
%% =========================================================
gray_map   = [-3, -1, +3, +1];
qam16_ref  = zeros(1,16);
qam16_bits = zeros(16,4);

for idx = 0:15
    b3 = bitand(bitshift(idx,-3),1);
    b2 = bitand(bitshift(idx,-2),1);
    b1 = bitand(bitshift(idx,-1),1);
    b0 = bitand(idx,1);

    I_val = gray_map(b3*2+b2+1);
    Q_val = gray_map(b1*2+b0+1);

    qam16_ref(idx+1)    = (I_val + 1j*Q_val) / sqrt(10);
    qam16_bits(idx+1,:) = [b3 b2 b1 b0];
end

fprintf('16-QAM ortalama guc (1 olmali): %.4f\n\n', mean(abs(qam16_ref).^2));

%% =========================================================
%% Pilot Yapısı
%% =========================================================
pilot_idx     = 1:8:Nfft;
data_idx      = setdiff(1:Nfft, pilot_idx);
N_pilot       = length(pilot_idx);
N_data        = length(data_idx);
PILOT_SYM     = (1+1j) / sqrt(2);
X_pilot_known = PILOT_SYM * ones(1, N_pilot);

fprintf('Pilot sayisi : %d\n', N_pilot);
fprintf('Veri subcar. : %d\n\n', N_data);

%% =========================================================
%% BER Simülasyonu Parametreleri
%% =========================================================
snr_db_vec   = 0:2:30;
MIN_ERRORS   = 1000;
MAX_BITS     = 20e6;

EbN0_qpsk_dB  = snr_db_vec - 10*log10(2);
EbN0_16qam_dB = snr_db_vec - 10*log10(4);

h_sat_km  = leo_channel.h_sat_km;
theta_deg = leo_channel.theta_deg;

speed_list      = [0, 150, 300];
N_speeds        = length(speed_list);
channel_structs = {leo_channel.v0, leo_channel.v150, leo_channel.v300};

% BER dizileri
ber_qpsk_awgn  = nan(1, length(snr_db_vec));
ber_16qam_awgn = nan(1, length(snr_db_vec));
ber_qpsk_leo   = nan(N_speeds, length(snr_db_vec));
ber_16qam_leo  = nan(N_speeds, length(snr_db_vec));

% SC dizileri
sc_qpsk_awgn  = nan(1, length(snr_db_vec));
sc_16qam_awgn = nan(1, length(snr_db_vec));
sc_qpsk_leo   = nan(N_speeds, length(snr_db_vec));
sc_16qam_leo  = nan(N_speeds, length(snr_db_vec));

% ── YENİ: JSR parametreleri ve depolama matrisleri ──────────────────────
JSR_dB_vec = [0, 5, 10, 15, 20];
n_JSR      = length(JSR_dB_vec);
n_SNR      = length(snr_db_vec);

% AWGN + JSR (JSR × SNR)
sc_qpsk_awgn_jsr  = nan(n_JSR, n_SNR);
sc_16qam_awgn_jsr = nan(n_JSR, n_SNR);

% LEO + JSR (Hız × JSR × SNR)
sc_qpsk_leo_jsr   = nan(N_speeds, n_JSR, n_SNR);
sc_16qam_leo_jsr  = nan(N_speeds, n_JSR, n_SNR);
ber_qpsk_leo_jsr  = nan(N_speeds, n_JSR, n_SNR);
ber_16qam_leo_jsr = nan(N_speeds, n_JSR, n_SNR);
% ────────────────────────────────────────────────────────────────────────

fd_list          = zeros(1, N_speeds);
excess_delay_arr = zeros(1, N_speeds);

%% =========================================================
%% AWGN BER + SC + JSR
%% =========================================================
fprintf('=== AWGN BER Simulasyonu ===\n');
fprintf('%-6s | %-12s | %-12s\n', 'SNR dB','QPSK-AWGN','16QAM-AWGN');
fprintf('%s\n', repmat('-',1,36));

for ki = 1:length(snr_db_vec)
    EsN0_lin  = 10^(snr_db_vec(ki)/10);
    noise_std = sqrt(1/(2*EsN0_lin));

    %% QPSK AWGN
    errors = 0; total_bits = 0;
    while errors < MIN_ERRORS && total_bits < MAX_BITS
        bits   = randi([0 1], 1, Nfft*2);
        b0     = bits(1:2:end);
        b1     = bits(2:2:end);
        X      = ((1-2*b0) + 1j*(1-2*b1)) / sqrt(2);
        x_ifft = ifft(X, Nfft) * sqrt(Nfft);
        x_cp   = [x_ifft(end-CP+1:end), x_ifft];
        rx_cp  = x_cp + noise_std*(randn(1,Ns)+1j*randn(1,Ns));
        rx     = rx_cp(CP+1:end);
        Y      = fft(rx, Nfft) / sqrt(Nfft);
        b0h    = double(real(Y)<0);
        b1h    = double(imag(Y)<0);
        bh = zeros(1,Nfft*2);
        bh(1:2:end) = b0h; bh(2:2:end) = b1h;
        errors     = errors + sum(bits~=bh);
        total_bits = total_bits + Nfft*2;
    end
    if errors > 0, ber_qpsk_awgn(ki) = errors/total_bits; end

    %% 16-QAM AWGN
    errors = 0; total_bits = 0;
    while errors < MIN_ERRORS && total_bits < MAX_BITS
        bits    = randi([0 1], 1, Nfft*4);
        sym_idx = bi2de(reshape(bits,4,Nfft).','left-msb')+1;
        X       = qam16_ref(sym_idx);
        x_ifft  = ifft(X, Nfft) * sqrt(Nfft);
        x_cp    = [x_ifft(end-CP+1:end), x_ifft];
        rx_cp   = x_cp + noise_std*(randn(1,Ns)+1j*randn(1,Ns));
        rx      = rx_cp(CP+1:end);
        Y       = fft(rx, Nfft) / sqrt(Nfft);
        dist    = abs(Y.'-qam16_ref).^2;
        [~,idx] = min(dist,[],2);
        bh      = reshape(qam16_bits(idx,:).',1,Nfft*4);
        errors     = errors + sum(bits~=bh);
        total_bits = total_bits + Nfft*4;
    end
    if errors > 0, ber_16qam_awgn(ki) = errors/total_bits; end

    %% SC — AWGN
    EsN0_qpsk_dB  = EbN0_qpsk_dB(ki)  + 10*log10(2);
    EsN0_16qam_dB = EbN0_16qam_dB(ki) + 10*log10(4);
    [sc_qpsk_awgn(ki),  ~, ~] = wiretap_model(EsN0_qpsk_dB,  EsN0_qpsk_dB  - delta_Eve_dB);
    [sc_16qam_awgn(ki), ~, ~] = wiretap_model(EsN0_16qam_dB, EsN0_16qam_dB - delta_Eve_dB);

    %% ── YENİ: AWGN + JSR SC ────────────────────────────────────────
    dummy = ones(1,1);
    for j = 1:n_JSR
        [~,~,~, sc_qpsk_awgn_jsr(j,ki), ~,~] = ...
            barrage_jammer_model(dummy, JSR_dB_vec(j), EsN0_qpsk_dB,  EsN0_qpsk_dB  - delta_Eve_dB);
        [~,~,~, sc_16qam_awgn_jsr(j,ki), ~,~] = ...
            barrage_jammer_model(dummy, JSR_dB_vec(j), EsN0_16qam_dB, EsN0_16qam_dB - delta_Eve_dB);
    end
    %% ────────────────────────────────────────────────────────────────

    fprintf('%4d dB | %-12s | %-12s\n', snr_db_vec(ki), ...
        sprintf('%.2e',ber_qpsk_awgn(ki)), sprintf('%.2e',ber_16qam_awgn(ki)));
end

%% =========================================================
%% LEO — EVA Kanal Modeli
%% =========================================================
for si = 1:N_speeds
    v_kmh        = speed_list(si);
    channel_data = channel_structs{si};

    fd_Hz            = channel_data.fd_Hz;
    excess_delay_ns  = channel_data.delay_ns;
    L_total_dB       = channel_data.L_dB;

    fd_list(si)          = fd_Hz;
    excess_delay_arr(si) = excess_delay_ns;
    fd_norm              = fd_Hz / delta_f;

    max_eva_delay_ns = 2510 + excess_delay_ns;
    max_delay_smp    = round(max_eva_delay_ns * 1e-9 * Fs);
    if max_delay_smp >= CP
        warning('EVA max gecikme CP asiyor! max_delay_smp=%d CP=%d', max_delay_smp, CP);
    end

    t_cp_vec    = (0:Ns-1) / Fs;
    t_sym_vec   = (0:Nfft-1) / Fs;
    dop_tx      = exp(1j*2*pi*fd_Hz*t_cp_vec);
    dop_rx_conj = exp(-1j*2*pi*fd_Hz*t_sym_vec);

    fprintf('\n=== LEO BER | v=%d km/h | fd=%.2f Hz | delay=%.1f ns | L=%.2f dB | Kanal: EVA ===\n', ...
            v_kmh, fd_Hz, excess_delay_ns, L_total_dB);
    fprintf('%-6s | %-12s | %-12s\n', 'SNR dB','QPSK-LEO','16QAM-LEO');
    fprintf('%s\n', repmat('-',1,36));

    for ki = 1:length(snr_db_vec)
        EsN0_lin  = 10^(snr_db_vec(ki)/10);
        noise_std = sqrt(1/(2*EsN0_lin));

        %% QPSK — LEO (EVA)
        errors = 0; total_bits = 0;
        while errors < MIN_ERRORS && total_bits < MAX_BITS
            [h_gains, tau_ns, ~] = eva_channel(v_kmh, h_sat_km, theta_deg);
            h_ch = build_tapped_delay_line(h_gains, tau_ns, Fs);

            bits_d = randi([0 1],1,N_data*2);
            b0 = bits_d(1:2:end); b1 = bits_d(2:2:end);

            X = zeros(1,Nfft);
            X(pilot_idx) = X_pilot_known;
            X(data_idx)  = ((1-2*b0)+1j*(1-2*b1))/sqrt(2);

            x_ifft = ifft(X,Nfft)*sqrt(Nfft);
            x_cp   = [x_ifft(end-CP+1:end), x_ifft];
            x_ch   = filter(h_ch,1,x_cp);
            x_dop  = x_ch .* dop_tx;
            rx_cp  = x_dop + noise_std*(randn(1,Ns)+1j*randn(1,Ns));
            rx     = rx_cp(CP+1:end);
            rx_d   = rx .* dop_rx_conj;
            Y      = fft(rx_d,Nfft)/sqrt(Nfft);
            Y      = add_ici_noise(Y, fd_norm);
            H_ls   = Y(pilot_idx)./X_pilot_known;
            H_full = interp1(pilot_idx,H_ls,1:Nfft,'linear','extrap');
            Y_eq   = Y./H_full;
            Yd     = Y_eq(data_idx);

            b0h = double(real(Yd)<0); b1h = double(imag(Yd)<0);
            bh = zeros(1,N_data*2);
            bh(1:2:end)=b0h; bh(2:2:end)=b1h;

            errors     = errors + sum(bits_d~=bh);
            total_bits = total_bits + N_data*2;
        end
        if errors > 0, ber_qpsk_leo(si,ki) = errors/total_bits; end

        %% 16-QAM — LEO (EVA)
        errors = 0; total_bits = 0;
        while errors < MIN_ERRORS && total_bits < MAX_BITS
            [h_gains, tau_ns, ~] = eva_channel(v_kmh, h_sat_km, theta_deg);
            h_ch = build_tapped_delay_line(h_gains, tau_ns, Fs);

            bits_d  = randi([0 1],1,N_data*4);
            sym_idx = bi2de(reshape(bits_d,4,N_data).','left-msb')+1;

            X = zeros(1,Nfft);
            X(pilot_idx) = X_pilot_known;
            X(data_idx)  = qam16_ref(sym_idx);

            x_ifft = ifft(X,Nfft)*sqrt(Nfft);
            x_cp   = [x_ifft(end-CP+1:end), x_ifft];
            x_ch   = filter(h_ch,1,x_cp);
            x_dop  = x_ch .* dop_tx;
            rx_cp  = x_dop + noise_std*(randn(1,Ns)+1j*randn(1,Ns));
            rx     = rx_cp(CP+1:end);
            rx_d   = rx .* dop_rx_conj;
            Y      = fft(rx_d,Nfft)/sqrt(Nfft);
            Y      = add_ici_noise(Y, fd_norm);
            H_ls   = Y(pilot_idx)./X_pilot_known;
            H_full = interp1(pilot_idx,H_ls,1:Nfft,'linear','extrap');
            Y_eq   = Y(data_idx)./H_full(data_idx);

            dist   = abs(Y_eq.'-qam16_ref).^2;
            [~,idx]= min(dist,[],2);
            bh     = reshape(qam16_bits(idx,:).',1,N_data*4);

            errors     = errors + sum(bits_d~=bh);
            total_bits = total_bits + N_data*4;
        end
        if errors > 0, ber_16qam_leo(si,ki) = errors/total_bits; end

        %% SC — LEO
        EsN0_qpsk_dB  = EbN0_qpsk_dB(ki)  + 10*log10(2);
        EsN0_16qam_dB = EbN0_16qam_dB(ki) + 10*log10(4);

        esn0_grid   = linspace(-5, 20, 4000);
        esn0_lin_g  = 10.^(esn0_grid/10);
        ber_th_q_g  = 0.5  * erfc(sqrt(esn0_lin_g / 2));
        ber_th_16_g = (3/8)* erfc(sqrt(2/5 * esn0_lin_g / 4));

        mask_q  = ber_th_q_g  > 1e-12;
        mask_16 = ber_th_16_g > 1e-12;
        ber_q_u  = flip(ber_th_q_g(mask_q));
        esn0_q_u = flip(esn0_grid(mask_q));
        ber_16_u  = flip(ber_th_16_g(mask_16));
        esn0_16_u = flip(esn0_grid(mask_16));

        if ~isnan(ber_qpsk_leo(si,ki)) && ber_qpsk_leo(si,ki) > 0 && ber_qpsk_leo(si,ki) < 0.5
            EsN0_eff_qpsk = interp1(ber_q_u, esn0_q_u, ber_qpsk_leo(si,ki), 'linear', 'extrap');
            EsN0_eff_qpsk = min(EsN0_eff_qpsk, EsN0_qpsk_dB);
        else
            EsN0_eff_qpsk = EsN0_qpsk_dB;
        end

        if ~isnan(ber_16qam_leo(si,ki)) && ber_16qam_leo(si,ki) > 0 && ber_16qam_leo(si,ki) < 0.5
            EsN0_eff_16qam = interp1(ber_16_u, esn0_16_u, ber_16qam_leo(si,ki), 'linear', 'extrap');
            EsN0_eff_16qam = min(EsN0_eff_16qam, EsN0_16qam_dB);
        else
            EsN0_eff_16qam = EsN0_16qam_dB;
        end

        [sc_qpsk_leo(si,ki),  ~, ~] = wiretap_model(EsN0_eff_qpsk,  EsN0_eff_qpsk  - delta_Eve_dB);
        [sc_16qam_leo(si,ki), ~, ~] = wiretap_model(EsN0_eff_16qam, EsN0_eff_16qam - delta_Eve_dB);

        %% ── YENİ: LEO + JSR SC ve BER ──────────────────────────────
        dummy = ones(1,1);
        for j = 1:n_JSR
            JSR = JSR_dB_vec(j);

            % SC — barrage_jammer_model efektif SNR'yi içeride düşürür
            [~,~,~, sc_qpsk_leo_jsr(si,j,ki),  ~,~] = ...
                barrage_jammer_model(dummy, JSR, EsN0_eff_qpsk,  EsN0_eff_qpsk  - delta_Eve_dB);
            [~,~,~, sc_16qam_leo_jsr(si,j,ki), ~,~] = ...
                barrage_jammer_model(dummy, JSR, EsN0_eff_16qam, EsN0_eff_16qam - delta_Eve_dB);

            % BER — jammer sonrası efektif SNR ile teorik hesap
            SNR_eff_q  = EsN0_eff_qpsk  - JSR;
            SNR_eff_16 = EsN0_eff_16qam - JSR;
            ber_qpsk_leo_jsr(si,j,ki)  = 0.5  * erfc(sqrt(max(0, 10^(SNR_eff_q /10)) / 2));
            ber_16qam_leo_jsr(si,j,ki) = (3/8) * erfc(sqrt(max(0, 2/5 * 10^(SNR_eff_16/10) / 4)));
        end
        %% ─────────────────────────────────────────────────────────────

        fprintf('%4d dB | %-12s | %-12s\n', snr_db_vec(ki), ...
            sprintf('%.2e',ber_qpsk_leo(si,ki)), sprintf('%.2e',ber_16qam_leo(si,ki)));
    end
end

%% =========================================================
%% Teorik BER
%% =========================================================
EsN0_lin_vec  = 10.^(snr_db_vec/10);
ber_th_qpsk   = 0.5 * erfc(sqrt(EsN0_lin_vec/2));
ber_th_16qam  = (3/8) * erfc(sqrt(2/5 * EsN0_lin_vec/4));

%% =========================================================
%% Grafik 1: QPSK — AWGN vs LEO
%% =========================================================
colors  = {'r','m',[0.8 0.4 0]};
markers = {'s-','o-','^-'};

figure('Position',[50 100 900 580]);
semilogy(EbN0_qpsk_dB, ber_th_qpsk, 'k--','LineWidth',2,'DisplayName','Teorik QPSK (AWGN)');
hold on; grid on;
v = ~isnan(ber_qpsk_awgn);
semilogy(EbN0_qpsk_dB(v), ber_qpsk_awgn(v),'bo-','LineWidth',1.8,'MarkerSize',7,...
         'MarkerFaceColor','b','DisplayName','Sim. QPSK (AWGN)');
for si=1:N_speeds
    v = ~isnan(ber_qpsk_leo(si,:));
    semilogy(EbN0_qpsk_dB(v), ber_qpsk_leo(si,v), markers{si},...
             'Color',colors{si},'LineWidth',1.8,'MarkerSize',7,...
             'MarkerFaceColor',colors{si},...
             'DisplayName',sprintf('Sim. QPSK LEO v=%d km/h (f_d=%.0f Hz)',speed_list(si),fd_list(si)));
end
ylim([1e-5 1]); xlim([-2 22]);
xlabel('E_b/N_0 (dB)','FontSize',13); ylabel('BER','FontSize',13);
title({'QPSK BER — AWGN vs LEO (LS Esitleme + EVA, 3 Hiz)';...
       sprintf('Nfft=%d, CP=%d, \\Deltaf=%d kHz, f_c=%.1f GHz, EVA+ITU-R P.618', ...
               Nfft,CP,delta_f/1e3,fc/1e9)},'FontSize',11);
legend('Location','southwest','FontSize',10); set(gca,'FontSize',11);

%% =========================================================
%% Grafik 2: 16-QAM — AWGN vs LEO
%% =========================================================
figure('Position',[100 100 900 580]);
semilogy(EbN0_16qam_dB, ber_th_16qam,'k--','LineWidth',2,'DisplayName','Teorik 16-QAM (AWGN)');
hold on; grid on;
v = ~isnan(ber_16qam_awgn);
semilogy(EbN0_16qam_dB(v), ber_16qam_awgn(v),'bo-','LineWidth',1.8,'MarkerSize',7,...
         'MarkerFaceColor','b','DisplayName','Sim. 16-QAM (AWGN)');
for si=1:N_speeds
    v = ~isnan(ber_16qam_leo(si,:));
    semilogy(EbN0_16qam_dB(v), ber_16qam_leo(si,v), markers{si},...
             'Color',colors{si},'LineWidth',1.8,'MarkerSize',7,...
             'MarkerFaceColor',colors{si},...
             'DisplayName',sprintf('Sim. 16-QAM LEO v=%d km/h (f_d=%.0f Hz)',speed_list(si),fd_list(si)));
end
ylim([1e-5 1]); xlim([-2 22]);
xlabel('E_b/N_0 (dB)','FontSize',13); ylabel('BER','FontSize',13);
title({'16-QAM BER — AWGN vs LEO (LS Esitleme + EVA, 3 Hiz)';...
       sprintf('Nfft=%d, CP=%d, \\Deltaf=%d kHz, f_c=%.1f GHz, EVA+ITU-R P.618', ...
               Nfft,CP,delta_f/1e3,fc/1e9)},'FontSize',11);
legend('Location','southwest','FontSize',10); set(gca,'FontSize',11);

%% =========================================================
%% Grafik 3: Tüm eğriler tek grafik
%% =========================================================
figure('Position',[150 100 1000 620]);
semilogy(EbN0_qpsk_dB,  ber_th_qpsk,  'k--','LineWidth',2,'DisplayName','Teorik QPSK (AWGN)');
hold on; grid on;
semilogy(EbN0_16qam_dB, ber_th_16qam, 'k:','LineWidth',2,'DisplayName','Teorik 16-QAM (AWGN)');
v = ~isnan(ber_qpsk_awgn);
semilogy(EbN0_qpsk_dB(v),  ber_qpsk_awgn(v),  'bo-','LineWidth',1.8,'MarkerSize',6,...
         'MarkerFaceColor','b','DisplayName','Sim. QPSK (AWGN)');
v = ~isnan(ber_16qam_awgn);
semilogy(EbN0_16qam_dB(v), ber_16qam_awgn(v), 'b^-','LineWidth',1.8,'MarkerSize',6,...
         'MarkerFaceColor','b','DisplayName','Sim. 16-QAM (AWGN)');
for si=1:N_speeds
    vq = ~isnan(ber_qpsk_leo(si,:));
    semilogy(EbN0_qpsk_dB(vq), ber_qpsk_leo(si,vq),'s-',...
             'Color',colors{si},'LineWidth',1.5,'MarkerSize',6,...
             'MarkerFaceColor',colors{si},...
             'DisplayName',sprintf('QPSK LEO %d km/h',speed_list(si)));
    v16 = ~isnan(ber_16qam_leo(si,:));
    semilogy(EbN0_16qam_dB(v16), ber_16qam_leo(si,v16),'^-',...
             'Color',colors{si},'LineWidth',1.5,'MarkerSize',6,...
             'MarkerFaceColor',colors{si},...
             'DisplayName',sprintf('16QAM LEO %d km/h',speed_list(si)));
end
ylim([1e-5 1]); xlim([-2 22]);
xlabel('E_b/N_0 (dB)','FontSize',13); ylabel('BER','FontSize',13);
title({'OFDM BER — QPSK ve 16-QAM | AWGN vs LEO (EVA+ITU-R P.618, v=0/150/300 km/h)';...
       sprintf('Nfft=%d, CP=%d, \\Deltaf=%d kHz, f_c=%.1f GHz, h=%d km, \\theta=%d°', ...
               Nfft,CP,delta_f/1e3,fc/1e9,leo_channel.h_sat_km,leo_channel.theta_deg)},'FontSize',11);
legend('Location','southwest','FontSize',9,'NumColumns',2); set(gca,'FontSize',11);

%% =========================================================
%% Grafik 4: Hıza Göre BER Karşılaştırması
%% =========================================================
target_snrs = [10 14 18];
bar_data_qpsk  = zeros(N_speeds, length(target_snrs));
bar_data_16qam = zeros(N_speeds, length(target_snrs));
for ti = 1:length(target_snrs)
    [~, snr_i] = min(abs(snr_db_vec - target_snrs(ti)));
    for si = 1:N_speeds
        bar_data_qpsk(si,ti)  = ber_qpsk_leo(si, snr_i);
        bar_data_16qam(si,ti) = ber_16qam_leo(si, snr_i);
    end
end
figure('Position',[200 50 800 500]);
subplot(1,2,1);
bar(categorical({'0 km/h','150 km/h','300 km/h'}), bar_data_qpsk);
set(gca,'YScale','log'); grid on;
legend(arrayfun(@(x) sprintf('%d dB',x), target_snrs,'UniformOutput',false));
title('QPSK LEO: Hiz vs BER'); ylabel('BER'); xlabel('IHA Hizi');
subplot(1,2,2);
bar(categorical({'0 km/h','150 km/h','300 km/h'}), bar_data_16qam);
set(gca,'YScale','log'); grid on;
legend(arrayfun(@(x) sprintf('%d dB',x), target_snrs,'UniformOutput',false));
title('16-QAM LEO: Hiz vs BER'); ylabel('BER'); xlabel('IHA Hizi');
sgtitle(sprintf('Hiz-BER Ozet (EVA+ITU-R P.618, theta=%d deg, L=%.1f dB)', ...
                theta_deg, leo_channel.v0.L_dB),'FontSize',11);

%% =========================================================
%% Grafik 5: SC–EbN0 — AWGN
%% =========================================================
figure('Position',[250 100 900 520]);
hold on; grid on;
v = ~isnan(sc_qpsk_awgn);
plot(EbN0_qpsk_dB(v),  sc_qpsk_awgn(v),  '--r', 'LineWidth', 2, ...
     'DisplayName', sprintf('OFDM QPSK AWGN (Eve %d dB zayif)', delta_Eve_dB));
v = ~isnan(sc_16qam_awgn);
plot(EbN0_16qam_dB(v), sc_16qam_awgn(v), '-b',  'LineWidth', 2, ...
     'DisplayName', sprintf('OFDM 16-QAM AWGN (Eve %d dB zayif)', delta_Eve_dB));
xlabel('E_b/N_0 [dB]', 'FontSize', 13);
ylabel('Secrecy Capacity [bit/s/Hz]', 'FontSize', 13);
title(sprintf('Gizlilik Kapasitesi — AWGN (\\Delta_{Eve}=%d dB) [Wyner 1975]', ...
              delta_Eve_dB), 'FontSize', 12);
legend('Location', 'northwest', 'FontSize', 11); set(gca, 'FontSize', 11);

%% =========================================================
%% Grafik 6: SC–EbN0 — LEO (EVA)
%% =========================================================
figure('Position',[300 100 900 520]);
hold on; grid on;
colors_sc = {'r', 'm', [0.8 0.4 0]};
for si = 1:N_speeds
    vq  = ~isnan(sc_qpsk_leo(si,:));
    v16 = ~isnan(sc_16qam_leo(si,:));
    plot(EbN0_qpsk_dB(vq),   sc_qpsk_leo(si,vq),   '--', ...
         'Color', colors_sc{si}, 'LineWidth', 1.8, ...
         'DisplayName', sprintf('QPSK LEO %d km/h (f_d=%.0f Hz)', speed_list(si), fd_list(si)));
    plot(EbN0_16qam_dB(v16), sc_16qam_leo(si,v16), '-',  ...
         'Color', colors_sc{si}, 'LineWidth', 1.8, ...
         'DisplayName', sprintf('16-QAM LEO %d km/h (f_d=%.0f Hz)', speed_list(si), fd_list(si)));
end
xlabel('E_b/N_0 [dB]', 'FontSize', 13);
ylabel('Secrecy Capacity [bit/s/Hz]', 'FontSize', 13);
title(sprintf('Gizlilik Kapasitesi — LEO/EVA (\\Delta_{Eve}=%d dB) [Wyner 1975]', ...
              delta_Eve_dB), 'FontSize', 12);
legend('Location', 'northwest', 'FontSize', 10, 'NumColumns', 2); set(gca, 'FontSize', 11);

%% =========================================================
%% Grafik 7 (YENİ): JSR — SC Etkisi (AWGN, QPSK)
%% run_scenarios.m için referans grafik
%% =========================================================
figure('Position',[350 100 900 520]);
hold on; grid on;
jsr_colors = {'b','g','r','m','k'};
for j = 1:n_JSR
    v = ~isnan(sc_qpsk_awgn_jsr(j,:));
    plot(EbN0_qpsk_dB(v), sc_qpsk_awgn_jsr(j,v), ...
         'Color', jsr_colors{j}, 'LineWidth', 1.8, ...
         'DisplayName', sprintf('JSR = %d dB', JSR_dB_vec(j)));
end
xlabel('E_b/N_0 [dB]', 'FontSize', 13);
ylabel('Secrecy Capacity [bit/s/Hz]', 'FontSize', 13);
title(sprintf('JSR Etkisi — SC (QPSK AWGN, \\Delta_{Eve}=%d dB)', delta_Eve_dB), 'FontSize', 12);
legend('Location', 'northwest', 'FontSize', 11); set(gca, 'FontSize', 11);

%% =========================================================
%% Grafik 8 (YENİ): JSR — BER Etkisi (LEO, QPSK, 300 km/h)
%% En kritik senaryo: maksimum Doppler + jammer
%% =========================================================
figure('Position',[400 100 900 520]);
hold on; grid on;
si_300 = find(speed_list == 300);
for j = 1:n_JSR
    v = ~isnan(ber_qpsk_leo_jsr(si_300,j,:));
    semilogy(EbN0_qpsk_dB(v), squeeze(ber_qpsk_leo_jsr(si_300,j,v)), ...
             'Color', jsr_colors{j}, 'LineWidth', 1.8, ...
             'DisplayName', sprintf('JSR = %d dB', JSR_dB_vec(j)));
end
xlabel('E_b/N_0 [dB]', 'FontSize', 13);
ylabel('BER', 'FontSize', 13);
title(sprintf('JSR Etkisi — BER (QPSK LEO 300 km/h, f_d=%.0f Hz)', ...
              fd_list(si_300)), 'FontSize', 12);
legend('Location', 'northeast', 'FontSize', 11); set(gca, 'FontSize', 11);
set(gca, 'YScale', 'log');
ylim([1e-3 1]);

%% Grafik 9: JSR — SC Etkisi (AWGN, 16-QAM)
figure('Position',[450 100 900 520]);
hold on; grid on;
for j = 1:n_JSR
    v = ~isnan(sc_16qam_awgn_jsr(j,:));
    plot(EbN0_16qam_dB(v), sc_16qam_awgn_jsr(j,v), ...
         'Color', jsr_colors{j}, 'LineWidth', 1.8, ...
         'DisplayName', sprintf('JSR = %d dB', JSR_dB_vec(j)));
end
xlabel('E_b/N_0 [dB]', 'FontSize', 13);
ylabel('Secrecy Capacity [bit/s/Hz]', 'FontSize', 13);
title(sprintf('JSR Etkisi — SC (16-QAM AWGN, \\Delta_{Eve}=%d dB)', delta_Eve_dB), 'FontSize', 12);
legend('Location', 'northwest', 'FontSize', 11); set(gca, 'FontSize', 11);

%% Grafik 10: JSR — BER Etkisi (LEO, 16-QAM, 300 km/h)
figure('Position',[500 100 900 520]);
hold on; grid on;
si_300 = find(speed_list == 300);
for j = 1:n_JSR
    v = ~isnan(ber_16qam_leo_jsr(si_300,j,:));
    semilogy(EbN0_16qam_dB(v), squeeze(ber_16qam_leo_jsr(si_300,j,v)), ...
             'Color', jsr_colors{j}, 'LineWidth', 1.8, ...
             'DisplayName', sprintf('JSR = %d dB', JSR_dB_vec(j)));
end
xlabel('E_b/N_0 [dB]', 'FontSize', 13);
ylabel('BER', 'FontSize', 13);
title(sprintf('JSR Etkisi — BER (16-QAM LEO 300 km/h, f_d=%.0f Hz)', ...
              fd_list(si_300)), 'FontSize', 12);
legend('Location', 'northeast', 'FontSize', 11);
set(gca, 'YScale', 'log', 'FontSize', 11);
ylim([1e-3 1]);

%% Grafik 11: JSR — SC Etkisi (LEO/EVA, QPSK, 300 km/h)
figure('Position',[450 100 900 520]);
hold on; grid on;
si_300 = find(speed_list == 300);
for j = 1:n_JSR
    v = ~isnan(sc_qpsk_leo_jsr(si_300,j,:));
    plot(EbN0_qpsk_dB(v), squeeze(sc_qpsk_leo_jsr(si_300,j,v)), ...
         'Color', jsr_colors{j}, 'LineWidth', 1.8, ...
         'DisplayName', sprintf('JSR = %d dB', JSR_dB_vec(j)));
end
xlabel('E_b/N_0 [dB]', 'FontSize', 13);
ylabel('Secrecy Capacity [bit/s/Hz]', 'FontSize', 13);
title(sprintf('JSR Etkisi — SC (QPSK LEO 300 km/h EVA, \\Delta_{Eve}=%d dB)', delta_Eve_dB), 'FontSize', 12);
legend('Location', 'northwest', 'FontSize', 11); set(gca, 'FontSize', 11);

%% Grafik 12: JSR — SC Etkisi (LEO/EVA, 16-QAM, 300 km/h)
figure('Position',[500 100 900 520]);
hold on; grid on;
for j = 1:n_JSR
    v = ~isnan(sc_16qam_leo_jsr(si_300,j,:));
    plot(EbN0_16qam_dB(v), squeeze(sc_16qam_leo_jsr(si_300,j,v)), ...
         'Color', jsr_colors{j}, 'LineWidth', 1.8, ...
         'DisplayName', sprintf('JSR = %d dB', JSR_dB_vec(j)));
end
xlabel('E_b/N_0 [dB]', 'FontSize', 13);
ylabel('Secrecy Capacity [bit/s/Hz]', 'FontSize', 13);
title(sprintf('JSR Etkisi — SC (16-QAM LEO 300 km/h EVA, \\Delta_{Eve}=%d dB)', delta_Eve_dB), 'FontSize', 12);
legend('Location', 'northwest', 'FontSize', 11); set(gca, 'FontSize', 11);
%% =========================================================
%% .mat Kaydı — run_scenarios.m için genişletildi
%% =========================================================
save('ofdm_wiretap_results.mat', ...
     'snr_db_vec', ...
     'ber_qpsk_awgn',  'ber_16qam_awgn', ...
     'ber_qpsk_leo',   'ber_16qam_leo',  ...
     'sc_qpsk_awgn',   'sc_16qam_awgn',  ...
     'sc_qpsk_leo',    'sc_16qam_leo',   ...
     'JSR_dB_vec', ...
     'sc_qpsk_awgn_jsr',  'sc_16qam_awgn_jsr',  ...
     'sc_qpsk_leo_jsr',   'sc_16qam_leo_jsr',   ...
     'ber_qpsk_leo_jsr',  'ber_16qam_leo_jsr',  ...
     'speed_list', 'fd_list', 'delta_Eve_dB', ...
     'leo_channel', 'Nfft', 'CP', 'delta_f', 'fc');

fprintf('\nSimulasyon tamamlandi. ofdm_wiretap_results.mat kaydedildi.\n');

%% =========================================================
%% Yardımcı Fonksiyonlar
%% =========================================================

function h_fir = build_tapped_delay_line(h_gains, tau_ns, Fs)
    delay_smp = round(tau_ns * 1e-9 * Fs);
    max_smp   = max(delay_smp);
    h_fir     = zeros(1, max_smp + 1);
    for k = 1:length(h_gains)
        idx = delay_smp(k) + 1;
        h_fir(idx) = h_fir(idx) + h_gains(k);
    end
    nrm = norm(h_fir);
    if nrm > 0, h_fir = h_fir / nrm; end
end

function Y_out = add_ici_noise(Y, fd_norm)
    if fd_norm < 1e-6
        Y_out = Y;
        return;
    end
    N         = length(Y);
    sigma_ici = (pi * fd_norm) / sqrt(3);
    ici       = sigma_ici * (randn(1,N) + 1j*randn(1,N)) / sqrt(2);
    Y_out     = Y + ici;
end