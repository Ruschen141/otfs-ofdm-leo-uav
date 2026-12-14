%% LEO-İHA Birleşik Doppler ve OFDM Eşik Analizi
clear; clc; close all;

% 1. Sistem Parametreleri
fc = 1.5e9;       % L-band Merkez Frekansı (1.5 GHz)
delta_f = 15e3;   % OFDM Alt Taşıyıcı Aralığı (15 kHz)
c = 3e8;          % Işık Hızı (m/s)

v_uav_kmh = [0, 150, 300]; % İHA Hızları (km/h)
v_sat_ms = 7500;           % LEO Uydu Hızı (7.5 km/s)

% 2. Doppler Hesaplamaları
fd_sat = (v_sat_ms * fc / c);                % Sabit Uydu Doppler'ı
fd_uav = (v_uav_kmh / 3.6) * fc / c;         % İHA Ek Doppler Katkısı
fd_total = fd_sat + fd_uav;                  % Toplam Doppler Kayması
violation_ratio = (fd_total / delta_f);      % OFDM Sınır İhlal Katsayısı

% 3. GÖRSELLEŞTİRME (Logaritmik Grafik)
figure(1); set(gcf, 'Color', 'w', 'Position', [100, 400, 800, 550]);

% Grafik için 0 değerini sembolik olarak 0.1 yapıyoruz
fd_uav_plot = fd_uav; fd_uav_plot(fd_uav_plot == 0) = 1e-1;

% Sütun Grafiği
b = bar(v_uav_kmh, [repmat(fd_sat, 3, 1), fd_uav_plot'], 'grouped', 'EdgeColor', 'k');
b(1).FaceColor = [0.1 0.2 0.5]; % Uydu (Koyu Mavi)
b(2).FaceColor = [0.4 0.6 0.9]; % İHA (Açık Mavi)
set(gca, 'YScale', 'log'); hold on;

% İHA Ek Doppler İşaretçileri
line([-30 170], [fd_uav(2) fd_uav(2)], 'Color', [0 0.4 0.8], 'LineStyle', '--', 'LineWidth', 1.5);
text(155, fd_uav(2)*1.2, sprintf('150 km/h Ek: %.1f Hz', fd_uav(2)), 'Color', [0 0.4 0.8], 'FontWeight', 'bold');

line([-30 320], [fd_uav(3) fd_uav(3)], 'Color', [0 0.2 0.6], 'LineStyle', '--', 'LineWidth', 1.5);
text(305, fd_uav(3)*1.2, sprintf('300 km/h Ek: %.1f Hz', fd_uav(3)), 'Color', [0 0.2 0.6], 'FontWeight', 'bold');

% OFDM Ortogonallik Sınırı (Kırmızı Referans)
yline(delta_f, '--r', 'OFDM Sınırı (15 kHz)', 'LineWidth', 2.5);

grid on; xlabel('İHA Hızı (km/h)'); ylabel('Doppler Kayması (Hz) - Log Ölçeği');
title('LEO-İHA Birleşik Doppler ve OFDM Eşik Analizi');
legend('Uydu Doppler (Yıkıcı Etki)', 'İHA Doppler (Değişken Ek)');
ylim([1e-1 2e5]);

% 4. SAYISAL ANALİZ TABLOSU
figure(2); set(gcf, 'Color', 'w', 'Name', 'Veri Analiz Tablosu', 'Position', [920, 400, 650, 200]);

tableData = [v_uav_kmh', round(fd_uav', 1), repmat(round(fd_sat), 3, 1), round(fd_total'), round(violation_ratio', 2)];
columnNames = {'Hız (km/h)', 'UAV Doppler (Hz)', 'Uydu Doppler (Hz)', 'Toplam Doppler (Hz)', 'İhlal Katsayısı'};

uitable('Data', tableData, 'ColumnName', columnNames, 'Units', 'Normalized', 'Position', [0 0 1 1], 'FontSize', 12);

% Command Window Tablo Çıktısı
fprintf('\n============================================================\n');
fprintf('   SENARYO 1: LEO-İHA BİRLEŞİK DOPPLER ANALİZ TABLOSU\n');
fprintf('============================================================\n');

% Tablo değişkenlerini oluştur
Hiz_kmh = v_uav_kmh';
fd_UAV_Hz = round(fd_uav', 1);
fd_Uydu_Hz = repmat(round(fd_sat), 3, 1);
fd_Toplam_Hz = round(fd_total');
Ihlal_Katsayisi = round(violation_ratio', 2);

% MATLAB Table objesi ile ekrana yazdır
AnalizTablosu = table(Hiz_kmh, fd_UAV_Hz, fd_Uydu_Hz, fd_Toplam_Hz, Ihlal_Katsayisi);
disp(AnalizTablosu);

fprintf('Not: OFDM Alt Taşıyıcı Aralığı (Delta f) = %d Hz\n', delta_f);
fprintf('============================================================\n');