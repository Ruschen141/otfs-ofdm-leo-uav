function [SC, C_Bob, C_Eve] = wiretap_model(SNR_Bob_dB, SNR_Eve_dB)
% WIRETAP_MODEL  Wyner (1975) Wire-Tap Channel — Gizlilik Kapasitesi
%
%   Teori (Wyner, 1975, Bell System Technical Journal, s.1355):
%   ─────────────────────────────────────────────────────────────
%   İki kanallı model (Wyner Fig.2):
%     • Ana kanal  Q_M : Verici → Bob  (meşru alıcı, daha güçlü)
%     • Wiretap    Q_W : Verici → Eve  (pasif dinleyici, daha zayıf)
%
%   Secrecy Capacity (Theorem 3, denklem 15-16, s.1363):
%     C_s = Γ(C_s)  →  AWGN özel durumunda:
%     C_s = max(0, C_M - C_MW) = max(0, C_Bob - C_Eve)
%
%   Shannon kapasitesi (AWGN, Wyner denklem 5-6 özel durumu):
%     C_M  = log2(1 + SNR_Bob)   [bit/s/Hz]
%     C_MW = log2(1 + SNR_Eve)   [bit/s/Hz]
%
%   Wyner Theorem 3 garantisi:
%     C_M > C_MW  ⟹  C_s > 0  (güvenli iletim mümkün)
%     C_M ≤ C_MW  ⟹  C_s = 0  (Eve dinleyebilir, gizlilik yok)
%
%   ─────────────────────────────────────────────────────────────
%   FONKSİYON İMZASI  (Semih'in jammer_model.m arayüzü):
%   ─────────────────────────────────────────────────────────────
%   [SC, C_Bob, C_Eve] = wiretap_model(SNR_Bob_dB, SNR_Eve_dB)
%
%   GİRİŞLER:
%     SNR_Bob_dB — Bob'un alım SNR'si [dB] (vektör veya skaler)
%     SNR_Eve_dB — Eve'in alım SNR'si [dB] (aynı boyut)
%                  Tipik: SNR_Eve_dB = SNR_Bob_dB - delta_dB
%                  delta_dB = 3…10 dB (projeye göre ayarlanabilir)
%
%   ÇIKIŞLAR:
%     SC     — Secrecy Capacity  [bit/s/Hz]   SC = max(0, C_Bob - C_Eve)
%     C_Bob  — Bob Shannon kapasitesi  C_M    [bit/s/Hz]
%     C_Eve  — Eve Shannon kapasitesi  C_MW   [bit/s/Hz]
%
%   ─────────────────────────────────────────────────────────────
%   KULLANIM ÖRNEKLERİ:
%   ─────────────────────────────────────────────────────────────
%     % 1) ofdm_system.m / otfs_system.m içinden:
%     delta  = 7;                              % Eve, Bob'dan 7 dB zayıf
%     SNR_dB = -5:1:30;
%     [SC, C_Bob, C_Eve] = wiretap_model(SNR_dB, SNR_dB - delta);
%
%     % 2) jammer_model.m içinden (Semih):
%     %    JSR arttıkça efektif Bob SNR düşer, Eve SNR sabit kalır
%     %    → SC Wyner Theorem 3 gereği otomatik düşer
%     SNR_Bob_eff = SNR_Bob_dB - JSR_dB;       % barrage jammer etkisi
%     [SC, ~, ~]  = wiretap_model(SNR_Bob_eff, SNR_Eve_dB);
%
%   ─────────────────────────────────────────────────────────────
%   REFERANS:
%     Wyner, A.D. (1975). The wire-tap channel.
%     Bell System Technical Journal, 54(8), 1355-1387.
%     Theorem 3, Fig.2, denklem (15)-(16)
%
%   Proje: TÜBİTAK 2242 — IHA-Uydu Haberleşmesinde OTFS ve OFDM
%   Parametreler (Parametre.docx / Proje Raporu Tablo I):
%     fc = 1.5 GHz (L bandı),  Nfft = 512,  CP = 128
%     Modülasyon: QPSK / 16-QAM
%     Senaryolar: 0 / 150 / 300 km/h
%   Yazar: Şule Betül BUDAK
%   Tarih: Nisan 2026
% =========================================================================

%% ── Girdi Doğrulama ──────────────────────────────────────────────────────
if nargin < 2
    error('wiretap_model: SNR_Bob_dB ve SNR_Eve_dB gereklidir.');
end
if ~isequal(size(SNR_Bob_dB), size(SNR_Eve_dB))
    error('wiretap_model: SNR_Bob_dB ve SNR_Eve_dB ayni boyutta olmali.');
end

%% ── dB → Doğrusal ───────────────────────────────────────────────────────
SNR_Bob_lin = 10.^(SNR_Bob_dB / 10);
SNR_Eve_lin = 10.^(SNR_Eve_dB / 10);

%% ── Shannon Kapasiteleri ─────────────────────────────────────────────────
%   Wyner (1975) denklem (5)-(6) AWGN özel durumu:
%     C_M  = log2(1 + SNR_Bob)   → Ana kanal kapasitesi
%     C_MW = log2(1 + SNR_Eve)   → Wiretap kanalı kapasitesi
C_Bob = log2(1 + SNR_Bob_lin);   % C_M   [bit/s/Hz]
C_Eve = log2(1 + SNR_Eve_lin);   % C_MW  [bit/s/Hz]

%% ── Secrecy Capacity — Wyner Theorem 3, denklem (15) ────────────────────
%   C_s = max(0, C_M - C_MW)
%   Fiziksel yorum: Bob'un kanal avantajı Eve'den büyüdükçe
%   gizlilik kapasitesi artar; Eve daha güçlüyse C_s = 0.
SC = max(0, C_Bob - C_Eve);

end  % wiretap_model


% =========================================================================
%  BAĞIMSIZ TEST & DOĞRULAMA BLOĞU
%  Çalıştırmak için: %{ ve %} satırlarını silin veya Script olarak kaydedin.
%  Wyner (1975) Fig.2 topolojisine dayalı SC eğrileri üretir.
% =========================================================================
%{
clc; clear; close all;

%% ── Proje Parametreleri (Parametre.docx) ─────────────────────────────────
fc      = 1.5e9;            % Taşıyıcı frekans [Hz]  — L bandı
c_light = 3e8;              % Işık hızı [m/s]
speeds  = [0, 150, 300];    % İHA hızları [km/h]
delta   = 7;                % Eve zayıflaması [dB]  (3–10 dB ayarlanabilir)
SNR_dB  = -5:0.5:30;       % Bob SNR ekseni [dB]

% Wyner (1975) Fig.2: iki kanallı wiretap topolojisi
%   Q_M  : Verici → Bob   (ana kanal,  daha iyi)
%   Q_W  : Verici → Eve   (wiretap,    Eve'e gelen Q_MW = Q_M ∘ Q_W)
% Bu projede: SNR_Eve = SNR_Bob - delta  (parametrik zayıflama modeli)

%% ── Grafik 1: SC–SNR — Wyner Theorem 3 senaryoları ──────────────────────
styles = {'-b', '--r', ':g'};
figure('Name','Secrecy Capacity – SNR (Wyner 1975, Theorem 3)','NumberTitle','off');
hold on; grid on;
for k = 1:length(speeds)
    v_ms = speeds(k) / 3.6;
    fd   = (v_ms * fc) / c_light;   % Doppler kayması [Hz]
    % Not: fd değeri run_scenarios.m'de EVA kanal parametresine dönüşür.
    % Burada yalnızca etiket için hesaplanmaktadır.
    SNR_Eve = SNR_dB - delta;
    [SC, ~, ~] = wiretap_model(SNR_dB, SNR_Eve);
    plot(SNR_dB, SC, styles{k}, 'LineWidth', 1.8, ...
         'DisplayName', sprintf('%d km/h  (f_d ≈ %.0f Hz)', speeds(k), fd));
end
xlabel('SNR_{Bob} [dB]', 'FontSize', 12);
ylabel('Secrecy Capacity C_s [bit/s/Hz]', 'FontSize', 12);
title(sprintf('Wyner (1975) Wire-Tap — Gizlilik Kapasitesi (\\Delta_{Eve} = %d dB)', delta), ...
      'FontSize', 13);
legend('Location', 'northwest', 'FontSize', 10);
set(gca, 'FontSize', 11);

%% ── Grafik 2: C_Bob / C_Eve / SC — Wyner Fig.3 karşılığı ────────────────
figure('Name','C_M, C_MW, C_s — Wyner Fig.3 karşılığı','NumberTitle','off');
[SC_ref, C_Bob_ref, C_Eve_ref] = wiretap_model(SNR_dB, SNR_dB - delta);
plot(SNR_dB, C_Bob_ref, '-b',  'LineWidth', 2.0, ...
     'DisplayName', 'C_M  (Bob — ana kanal)');
hold on; grid on;
plot(SNR_dB, C_Eve_ref, '--r', 'LineWidth', 1.8, ...
     'DisplayName', 'C_{MW} (Eve — wiretap kanalı)');
plot(SNR_dB, SC_ref,    '-k',  'LineWidth', 2.2, ...
     'DisplayName', 'C_s = max(0, C_M - C_{MW})  [Wyner Thm.3]');

% Wyner Theorem 3: C_s > 0 başladığı SNR eşiği
idx_cs = find(SC_ref > 1e-6, 1, 'first');
if ~isempty(idx_cs)
    xline(SNR_dB(idx_cs), '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2, ...
          'Label', sprintf('C_s > 0 (%.1f dB)', SNR_dB(idx_cs)), ...
          'LabelVerticalAlignment', 'top');
end
xlabel('SNR [dB]', 'FontSize', 12);
ylabel('Kapasite [bit/s/Hz]', 'FontSize', 12);
title('Wyner Wire-Tap Kanalı: C_M / C_{MW} / C_s', 'FontSize', 13);
legend('Location', 'northwest', 'FontSize', 10);
set(gca, 'FontSize', 11);

%% ── Konsol Doğrulaması — Wyner Theorem 3 ────────────────────────────────
fprintf('\n=== wiretap_model — Wyner (1975) Theorem 3 Doğrulama ===\n');
fprintf('Eve zayıflaması: %d dB\n\n', delta);
fprintf('%-14s %-12s %-10s %-10s %-12s\n', ...
        'SNR_Bob[dB]','SNR_Eve[dB]','C_M','C_MW','C_s');
fprintf('%s\n', repmat('-',1,60));
for snr = [5, 10, 15, 20, 25, 30]
    [sc, cb, ce] = wiretap_model(snr, snr - delta);
    fprintf('%-14.1f %-12.1f %-10.4f %-10.4f %-12.4f\n', ...
            snr, snr-delta, cb, ce, sc);
end
fprintf('\nWyner Theorem 3: C_M > C_MW  ⟹  C_s > 0 ✓\n');
fprintf('Jammer etkisi: JSR artarsa SNR_Bob_eff = SNR_Bob - JSR\n');
fprintf('  → C_M düşer, C_MW sabit → C_s azalır (jammer_model.m tarafından çağrılır)\n\n');
%}

