function [L_total_dB, fd_Hz, excess_delay_ns] = leo_channel(v_uav_kmh, h_sat_km, theta_deg)
   % leo_channel: İHA-LEO Uydu Kanal Modeli
   % ITU-R P.618-14 Bölüm 2.2 (Yağmur) ve Bölüm 2.4 (Sintilasyon) standartlarına uygundur.
  
   %% --- 1. Sabitler ve Temel Geometri ---
   f = 1.5e9;       % 1.5 GHz L-bandı
   f_GHz = 1.5;    
   c = 3e8;         % Işık hızı (m/s)
   R_E_geo = 6371;  % Fiziksel Dünya yarıçapı (km) (Geometri için)
   theta_rad = deg2rad(theta_deg);
  
   % Uydu-İHA eğik mesafesi (d)
   d_km = R_E_geo * (sqrt((h_sat_km/R_E_geo + 1)^2 - cos(theta_rad)^2) - sin(theta_rad));
  
   %% --- 2. Serbest Uzay Yol Kaybı (FSPL) ---
   FSPL = 20 * log10((4 * pi * (d_km * 1000) * f) / c);
  
   %% --- 3. BÖLÜM 2.2: YAĞIŞ SÖNÜMLEMESİ (ITU-R P.618-14 Sec 2.2.1.1) ---
   % Girdiler 
   R_001 = 42;     % Türkiye için %0.01 yağış hızı (mm/h)
   h_s = 0.5;      % İHA yüksekliği (km)
   lat = 41;       % İstasyon enlemi (derece)
   R_e_eff = 8500; % Efektif Dünya yarıçapı (km)
  
   k_rain = 0.000038; alpha_rain = 0.87; % L-bandı (1.5 GHz) katsayıları
  
   % Step 1: Yağmur yüksekliği
   h_R = 4.0; % km
  
   if h_s < h_R
       % Step 2: Eğik yol uzunluğu (L_s)
       if theta_deg >= 5
           L_s = (h_R - h_s) / sin(theta_rad);
       else
           L_s = 2 * (h_R - h_s) / (sqrt(sin(theta_rad)^2 + 2*(h_R - h_s)/R_e_eff) + sin(theta_rad));
       end
      
       % Step 3: Yatay izdüşüm (L_G)
       L_G = L_s * cos(theta_rad);
      
       % Step 4 & 5: Özgül sönümleme (gamma_R)
       gamma_R = k_rain * (R_001 ^ alpha_rain);
      
       % Step 6: Yatay indirgeme faktörü (r_001)
       r_001 = 1 / (1 + 0.78 * sqrt(L_G * gamma_R / f_GHz) - 0.38 * (1 - exp(-2 * L_G)));
      
       % Step 7: Dikey ayar faktörü (v_001)
       zeta = atand((h_R - h_s) / (L_G * r_001));
      
       if zeta > theta_deg
           L_R = (L_G * r_001) / cos(theta_rad);
       else
           L_R = (h_R - h_s) / sin(theta_rad);
       end
      
       if abs(lat) < 36
           chi = 36 - abs(lat);
       else
           chi = 0;
       end
      
       v_001 = 1 / (1 + sqrt(sin(theta_rad)) * (31 * (1 - exp(-(theta_deg / (1 + chi)))) * sqrt(L_R * gamma_R) / (f_GHz^2) - 0.45));
      
       % Step 8: Etkili yol uzunluğu (L_E)
       L_E = L_R * v_001;
      
       % Step 9: %0.01 için öngörülen zayıflama (A_001)
       L_rain = gamma_R * L_E;
   else
       L_rain = 0; % İHA bulutların/yağmurun üzerinde uçuyorsa kayıp sıfırdır.
   end
                                      
                                    
  
   %% --- BÖLÜM 2.4: SİNTİLASYON VE HIZLI DALGALANMA (ITU-R P.618-14 Sec 2.4.1) ---
% Bu bloğun çalışması için f_GHz ve theta_rad değişkenlerinin daha önce tanımlanmış olması gerekir.
% Ekstra gereken parametreler:
D = 1.0;            % İHA anteninin fiziksel çapı (metre)
eta = 0.5;          % Anten verimliliği (Belirsiz ise korumacı tahmin olarak 0.5 alınır)
% Adım 1 & 2: Islak Refraktivite (N_wet)
% ITU-R P.453 haritalarından Türkiye için temsili bir değer
N_wet = 40;
% Adım 3: Referans sinyal genliği standart sapması
sigma_ref = 3.6e-3 + 1e-4 * N_wet;
% Adım 4: Etkili yol uzunluğu (L) hesabı
h_L = 1000; % Türbülans katmanı yüksekliği (1000 m sabittir)
L_scint = (2 * h_L) / (sqrt(sin(theta_rad)^2 + 2.35e-4) + sin(theta_rad));
% Adım 5: Efektif anten çapı (D_eff)
D_eff = sqrt(eta) * D;
% Adım 6: Anten ortalama faktörü (g_x)
x = 1.22 * (D_eff^2) * (f_GHz / L_scint);
g_x = sqrt(3.86 * (x^2 + 1)^(11/12) * sin((11/6)*atan(1/x)) - 7.08 * x^(5/6));
% Adım 7: Sinyalin standart sapması (sigma)
sigma_s = sigma_ref * (f_GHz^(7/12)) * (g_x / (sin(theta_rad)^1.2));
% -------------------------------------------------------------------------
% ÇIKTI SEÇENEKLERİ
% -------------------------------------------------------------------------
% SEÇENEK A: Simülasyonda her sembolde değişen anlık rastgele dalgalanma (Fading)
L_scintillation_random = sigma_s * randn();
% SEÇENEK B: Analiz tabloları için belirli bir zaman yüzdesinde aşılan statik kayıp (Adım 8 ve 9)
% p_percent = 1; % Örnek: Zamanın %1'inde aşılan kayıp aranıyorsa
% a_p = -0.061 * (log10(p_percent))^3 + 0.072 * (log10(p_percent))^2 - 1.71 * log10(p_percent) + 3.0; %
% A_scint_static_dB = a_p * sigma_s; % dB cinsinden sabit sintilasyon kaybı
   %% --- 5. TOPLAM KAYIP VE DOPPLER ---
   L_gas = 0.1;  
   L_cloud = 0.2;
  
   % dB cinsinden toplam kayıp
   L_total_dB = FSPL + L_rain + L_cloud + L_gas + abs(L_scintillation_random);
  
   % İHA kaynaklı Doppler kayması
   v_uav_ms = v_uav_kmh / 3.6;
   fd_Hz = v_uav_ms / (c / f);
  
                                
   %% --- BÖLÜM 5: YAYILIM GECİKMELERİ (ITU-R P.618-14 Sec 5) ---
   % OTFS modülasyonunun Gecikme-Doppler (Delay-Doppler) ızgarası için
   % gerçekçi gecikme parametrelerini hesaplar.
   % (Gereksinimler: c, f_GHz, theta_rad değişkenlerinin tanımlı olması)
  
   % 1. İyonosferik Gecikme
   % ITU-R P.618-14 Tablo 1 uyarınca L-bandı (1.5 GHz) için tahmini gecikme
   % 1 GHz'de 0.25 mikrosaniye (250 ns), frekansın karesiyle ters orantılıdır (1/f^2)
   delay_iono_1GHz_ns = 250;
   delay_iono_ns = delay_iono_1GHz_ns * (1 / (f_GHz^2));
  
   % 2. Troposferik Gecikme (Aşırı Menzil Gecikmesi)
   % Doküman, standart bir atmosfer için Zenith'te (tepede) yaklaşık 2.3 metre kuru (dry)
   % ve 0.1 metre su buharı (wet) kaynaklı aşırı menzil gecikmesi öngörür (Toplam ~2.4 m).
   % Yükseliş açısı (theta) düştükçe sinyalin atmosferde kat ettiği yol artar.
   excess_range_zenith_m = 2.4;
  
   % Düşük açılarda sinyalin kat ettiği atmosferik yolun uzamasını hesaplamak için
   % cosecant kuralı uygulanır: 1 / sin(theta)
   % Not: Çok düşük açılarda (< 5 derece) Dünya'nın eğriliği hesaba katılmalıdır,
   % ancak LEO senaryosunda 10 derecenin üzerini varsayıyoruz.
   excess_range_m = excess_range_zenith_m / sin(theta_rad);
  
   % Ekstra menzilin saniye cinsinden gecikmesi (ns'ye çevrilerek)
   delay_tropo_ns = (excess_range_m / c) * 1e9;
  
   % 3. Serbest Uzay Gecikmesi
   % Sinyalin uydudan İHA'ya boşlukta seyahat süresi
   % delay_fs_ns = (d_km * 1000 / c) * 1e9;
  
   % 4. Toplam Yayılım Gecikmesi Çıktıları
   excess_delay_ns = delay_iono_ns + delay_tropo_ns;
  
   % Opsiyonel: Tam mutlak varış süresi (Serbest Uzay + Aşırı Gecikme)
   % absolute_delay_ns = delay_fs_ns + excess_delay_ns;
end

