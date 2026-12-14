%% Hafta 1: LEO-İHA Geometrisi ve Doppler Kanal İskeleti
clear; clc;

% --- 1. Sabitler ve Senaryo Parametreleri ---
c = 3e8;                % Işık hızı (m/s)
fc = 1.5e9;             % L-band merkez frekansı (Hz)
lambda = c / fc;        % Dalga boyu (m)

% Proje takvimindeki hız senaryoları (km/h -> m/s çevrimi)
v_uav_kmh = [0, 150, 300]; 
v_uav = v_uav_kmh ./ 3.6; % m/s

% LEO Uydu Parametreleri
v_sat = 7500;           % Yaklaşık LEO hızı (m/s)
h_sat = 600e3;          % Uydu yüksekliği (600 km)

% --- 2. Maksimum Doppler Kayması Hesabı ---
% En kötü senaryo: Uydu ve İHA birbirine doğru hareket ediyor (Bağıl hız)
v_relative_max = v_sat + v_uav; 
doppler_max = (v_relative_max .* fc) ./ c; % Hz

fprintf('--- Senaryo Sonuçları ---\n');
for i = 1:length(v_uav_kmh)
    fprintf('%d km/h hızdaki İHA için Max Doppler: %.2f Hz\n', ...
            v_uav_kmh(i), doppler_max(i));
end

% --- 3. OTFS Izgara (Grid) Parametreleri ---
% Makaledeki (Raviteja 2018) parametreler ile uyumlu
M = 512;                % Alt taşıyıcı sayısı (Gecikme ekseni)
N = 128;                % OTFS sembol sayısı (Doppler ekseni)
delta_f = 15e3;         % Alt taşıyıcı aralığı (Hz)
T = 1 / delta_f;        % Sembol süresi (s)
T_frame = N * T;        % Toplam frame süresi

% --- 4. Gecikme-Doppler Kanal İskeleti (Sparse Model) ---
% Makalede belirtilen seyreklik (sparsity) ilkesine göre
P = 4;                  % Yayılım yolu sayısı (Path number)
channel.h = (randn(1,P) + 1j*randn(1,P)) ./ sqrt(2); % Yol kazançları
channel.tau_indices = randi([0, 10], 1, P);          % Gecikme tapleri (l_tau)
channel.doppler_indices = randi([-5, 5], 1, P);      % Doppler tapleri (k_nu)

% Görselleştirme: Kanalın Gecikme-Doppler Düzlemindeki İzleri
figure;
stem3(channel.tau_indices, channel.doppler_indices, abs(channel.h), 'filled');
xlabel('Gecikme İndeksi (l)'); ylabel('Doppler İndeksi (k)'); zlabel('Kazanç |h|');
title('Gecikme-Doppler Düzleminde Kanal Seyrekliği (Sparsity)');
grid on;

%% Hafta 2: Modülasyon ve Kanal Uygulaması

% --- 1. Veri Üretimi ve QAM Eşleme ---
M_qam = 4; % 4-QAM (QPSK)
data_bits = randi([0 1], N*M*log2(M_qam), 1);
x_symbols = qammod(data_bits, M_qam, 'InputType', 'bit', 'UnitAveragePower', true);

% Sembolleri Gecikme-Doppler Izgarasına (Grid) Yerleştir
x_dd = reshape(x_symbols, N, M); % x[k,l]

% --- 2. OTFS Modülasyonu (ISFFT) ---
% Gecikme-Doppler -> Zaman-Frekans (X[n,m])
X_tf = fft(ifft(x_dd, M, 2), N, 1) * sqrt(N/M); 

% --- 3. Heisenberg Transform (Zaman Domenine Geçiş) ---
% X[n,m] -> s(t)
s_t = ifft(X_tf.', M).'; % Basitleştirilmiş Heisenberg (Her sütun için IFFT)
s_vec = s_t(:);          % Seri iletim için vektörleştir

% --- 4. Kanal Etkisinin Uygulanması (Time-Varying Channel) ---
% Bu kısım en kritik "EE" kısmıdır: Sinyal hem gecikmeli hem kaymış gelecek.
r_vec = zeros(size(s_vec));
for p = 1:P
    % Her yol (path) için: Kazanç * Gecikmiş Sinyal * Doppler Kayması
    path_gain = channel.h(p);
    delay = channel.tau_indices(p);
    doppler_shift = channel.doppler_indices(p);
    
    % Zaman düzleminde kaydırma ve faz döndürme
    shifted_s = circshift(s_vec, delay);
    phase_rot = exp(1j * 2 * pi * doppler_shift * (0:length(s_vec)-1)' / (N*M));
    
    r_vec = r_vec + path_gain * (shifted_s .* phase_rot);
end

% Gürültü Ekle (AWGN)
SNR_dB = 20; 
r_vec = awgn(r_vec, SNR_dB, 'measured');

% --- 5. Görselleştirme: Alınan Sinyal (Zaman Domeni) ---
figure;
subplot(2,1,1); plot(real(s_vec)); title('Gönderilen Sinyal s(t)');
subplot(2,1,2); plot(real(r_vec)); title('Kanaldan Geçen Sinyal r(t) (Gecikme+Doppler+Gürültü)');
%% Hafta 3: Alıcı Tarafı (Demodülasyon)

% --- 1. Wigner Transform (Zaman -> Zaman-Frekans) ---
% r_vec sinyalini tekrar matris formuna sokuyoruz
r_t = reshape(r_vec, M, N).'; 
Y_tf = fft(r_t.', M).'; % Zaman-Frekans düzlemine dönüş (Y[n,m])

% --- 2. SFFT (Zaman-Frekans -> Gecikme-Doppler) ---
% nolu denklem: y[k,l] elde ediliyor
y_dd = ifft(fft(Y_tf, N, 1), M, 2) * sqrt(M/N);

% --- 3. Basit Algılama (Zero-Forcing / Hard Decision) ---
% Şimdilik karmaşık MP algoritmasına girmeden önce veriyi direkt çözüyoruz
x_hat_dd = qamdemod(y_dd(:), M_qam, 'OutputType', 'bit', 'UnitAveragePower', true);

% --- 4. Hata Oranı (BER) Hesaplama ---
[~, ber] = biterr(data_bits, x_hat_dd);
fprintf('Simülasyon Sonucu -> SNR: %d dB, Mevcut BER: %.4f\n', SNR_dB, ber);

% --- 5. Görselleştirme: Alınan Semboller (D-D Grid) ---
figure;
subplot(1,2,1); scatter(real(x_symbols), imag(x_symbols), 'r*'); title('Gönderilen Takımyıldız');
subplot(1,2,2); scatter(real(y_dd(:)), imag(y_dd(:)), 'b.'); title('Alınan Kirli Semboller');
% --- Özetle Yapılacaklar Listesi ---
SNR_range = 0:5:30; % Test edilecek aralık
for i = 1:length(SNR_range)
    % 1. OTFS işlemlerini burada yap (Elinizdeki kod)
    % 2. AYNI veriyi OFDM ile gönder (FFT/IFFT kullanarak)
    % 3. Her ikisi için BER hesapla ve kaydet
end
% 4. SONUÇ: semilogy(SNR_range, BER_OTFS, 'b', SNR_range, BER_OFDM, 'r')
%% TÜBİTAK 2242 Projesi: OTFS ve OFDM Karşılaştırmalı Analiz

% --- 1. Fiziksel ve Sistem Parametreleri ---
M = 64;           % Alt taşıyıcı sayısı (Gecikme ekseni)
N = 16;           % OTFS sembol sayısı (Doppler ekseni)
M_qam = 4;        % 4-QAM (QPSK) modülasyonu
SNR_dB = 0:5:30;  % Test edilecek SNR (Gürültü) aralığı
v_uav_kmh = 300;  % İHA hızı (km/h)

% Kanal: 4 Yollu Seyrek (Sparse) Model
P = 4; 
h_gain = (randn(1,P) + 1j*randn(1,P))/sqrt(2); % Yol kazançları
tau_taps = [0, 1, 2, 3];        % Gecikme (Delay) tapleri
doppler_taps = [0, 2, 4, 5];    % Doppler (Hız) tapleri

ber_otfs = zeros(size(SNR_dB));
ber_ofdm = zeros(size(SNR_dB));

fprintf('Simülasyon başlıyor (İHA Hızı: %d km/h)...\n', v_uav_kmh);

% --- 2. Performans Döngüsü (SNR Loop) ---
for s = 1:length(SNR_dB)
    current_snr = SNR_dB(s);
    
    % Rastgele Veri Üretimi
    data = randi([0 1], N*M*log2(M_qam), 1);
    x_symbols = qammod(data, M_qam, 'InputType', 'bit', 'UnitAveragePower', true);
    X_dd = reshape(x_symbols, N, M); % Gecikme-Doppler Izgarası

    % --- A. OTFS Modülasyon (ISFFT) ---
    s_otfs_tf = fft(ifft(X_dd, M, 2), N, 1); 
    s_otfs = reshape(s_otfs_tf.', [], 1); 

    % --- B. OFDM Modülasyon (IFFT) ---
    s_ofdm_tf = ifft(X_dd.', M).'; 
    s_ofdm = reshape(s_ofdm_tf.', [], 1);

    % --- C. Kanal Uygulaması (Gecikme + Doppler) ---
    r_otfs = zeros(size(s_otfs));
    r_ofdm = zeros(size(s_ofdm));
    for p = 1:P
        % OTFS Kanalı
        r_otfs = r_otfs + h_gain(p) * circshift(s_otfs, tau_taps(p)) .* ...
                 exp(1j*2*pi*doppler_taps(p)*(0:length(s_otfs)-1)'/(N*M));
        % OFDM Kanalı (Aynı şartlar)
        r_ofdm = r_ofdm + h_gain(p) * circshift(s_ofdm, tau_taps(p)) .* ...
                 exp(1j*2*pi*doppler_taps(p)*(0:length(s_ofdm)-1)'/(N*M));
    end

    % Gürültü Ekleme (AWGN)
    r_otfs = awgn(r_otfs, current_snr, 'measured');
    r_ofdm = awgn(r_ofdm, current_snr, 'measured');

    % --- D. Alıcı Tarafı (Demodülasyon) ---
    % OTFS Alıcı (SFFT)
    y_otfs_tf = reshape(r_otfs, M, N).';
    Y_dd_rec = ifft(fft(y_otfs_tf, N, 1), M, 2);
    
    % OFDM Alıcı (FFT)
    Y_ofdm_tf = fft(reshape(r_ofdm, M, N).', M, 2);
    
    % Karar ve BER Hesaplama
    res_otfs = qamdemod(Y_dd_rec(:), M_qam, 'OutputType', 'bit', 'UnitAveragePower', true);
    res_ofdm = qamdemod(Y_ofdm_tf(:), M_qam, 'OutputType', 'bit', 'UnitAveragePower', true);
    
    [~, ber_otfs(s)] = biterr(data, res_otfs);
    [~, ber_ofdm(s)] = biterr(data, res_ofdm);
end

% --- 3. GÖRSELLEŞTİRME (Final Grafiği) ---
figure('Color', 'w');
semilogy(SNR_dB, ber_ofdm, 'r--s', 'LineWidth', 2, 'MarkerSize', 8); hold on;
semilogy(SNR_dB, ber_otfs, 'b-o', 'LineWidth', 2, 'MarkerSize', 8);
grid on;
xlabel('SNR (Sinyal-Gürültü Oranı) [dB]');
ylabel('BER (Bit Hata Oranı)');
title(['İHA-Uydu Haberleşmesi: OTFS vs OFDM (Hız: ' num2str(v_uav_kmh) ' km/h)']);
legend('Geleneksel OFDM', 'Önerilen OTFS');
fprintf('Simülasyon tamamlandı. Grafiği inceleyebilirsin.\n');