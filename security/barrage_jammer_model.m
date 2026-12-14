function [jammer_noise, total_noise_var, P_jammer, SC, C_Bob, C_Eve] = ...
         barrage_jammer_model(rx_signal, JSR_dB, SNR_Bob_dB, SNR_Eve_dB, thermal_noise_var)
% BARRAGE_JAMMER_MODEL  Fiziksel katman simülasyonları için Evrensel Geniş Bant Karıştırıcı
%                       + Wyner (1975) Gizlilik Kapasitesi entegrasyonu
%
% KULLANIM:
%   [j, tv, Pj, SC, CB, CE] = barrage_jammer_model(signal, 10, 20, 13);
%   [j, tv, Pj, SC, CB, CE] = barrage_jammer_model(signal, 10, 20, 13, 0.01);
%
% GİRİŞLER:
%   rx_signal      — Alıcı sinyali (matris veya vektör, karmaşık olabilir)
%   JSR_dB         — Jammer-to-Signal Ratio [dB]
%   SNR_Bob_dB     — Bob'un nominal SNR'si [dB] (jammer öncesi)
%   SNR_Eve_dB     — Eve'in SNR'si [dB] (jammer etkilemiyor, sabit)
%   thermal_noise_var — Termal gürültü varyansı (opsiyonel, varsayılan: 0)
%
% ÇIKIŞLAR:
%   jammer_noise   — Karıştırıcı gürültü sinyali (rx_signal ile aynı boyut)
%   total_noise_var— Toplam gürültü varyansı (termal + jammer)
%   P_jammer       — Jammer gücü [W]
%   SC             — Secrecy Capacity [bit/s/Hz]  — Wyner (1975) Theorem 3
%   C_Bob          — Bob Shannon kapasitesi [bit/s/Hz]
%   C_Eve          — Eve Shannon kapasitesi [bit/s/Hz]

%% 1. Esnek Girdi Kontrolü
if nargin < 5
    thermal_noise_var = 0;
end
if nargin < 4
    error('barrage_jammer_model: SNR_Bob_dB ve SNR_Eve_dB gereklidir.');
end

%% 2. Şekil Koruması
[rows, cols] = size(rx_signal);

%% 3. Sinyal Gücü
P_signal = mean(abs(rx_signal(:)).^2);

%% 4. Jammer Gücü
P_jammer = P_signal * 10^(JSR_dB / 10);

%% 5. Barrage Gürültü Üretimi
jammer_noise = sqrt(P_jammer / 2) * (randn(rows, cols) + 1j * randn(rows, cols));

%% 6. Toplam Varyans
total_noise_var = thermal_noise_var + (P_jammer / 2);

%% 7. Efektif Bob SNR — Wyner (1975) / wiretap_model.m arayüzü
%   Barrage jammer tam bant gürültüsü eklediğinden Bob'un efektif SNR'si
%   tam olarak JSR_dB kadar düşer. Eve kanalı jammeri etkilemiyor.
%
%   wiretap_model.m kullanım notu (Şule, satır 47-49):
%     SNR_Bob_eff = SNR_Bob_dB - JSR_dB
%     [SC, ~, ~]  = wiretap_model(SNR_Bob_eff, SNR_Eve_dB)
SNR_Bob_eff_dB = SNR_Bob_dB - JSR_dB;

[SC, C_Bob, C_Eve] = wiretap_model(SNR_Bob_eff_dB, SNR_Eve_dB);

end


