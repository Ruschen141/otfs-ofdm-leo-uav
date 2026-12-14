function [h_gains, tau_ns, fd_taps] = eva_channel(v_uav_kmh, h_sat_km, theta_deg)
   % eva_channel: LEO-İHA Birleşik Kanal Modeli (EVA + ITU-R P.618-14)
 
   % Girdiler (Input Parameters):
   %   v_uav_kmh : İHA Hızı (km/h). Sistemdeki maksimum Doppler kaymasını
   %               (frekans sapmasını) doğrudan belirleyen fiziksel parametredir.
   %
   %   h_sat_km  : Uydu İrtifası (km). Sinyalin kat edeceği toplam mesafeyi ve
   %               dolayısıyla Serbest Uzay Yol Kaybını (FSPL) belirler.
   %
   %   theta_deg : Yükseliş Açısı (Derece). Uydunun ufuk çizgisine olan açısıdır.
   %               Açı düştükçe sinyal atmosferde daha uzun yol kat eder; bu da
   %               yağmur kaybını, sintilasyonu ve yayılım gecikmesini ciddi oranda artırır.
  
   % Çıktılar:
   %   h_gains : Her bir yolun karmaşık (complex) kazanç matrisi
   %   tau_ns  : Her bir yolun gecikmesi (nanosaniye)
   %   fd_taps : Her bir yola düşen Doppler kayması (Hz)
  
   %% 1. Fiziksel LEO Kanalını Çağır (leo_channel.m'den)
   % Atmosferik kaybı, maksimum Doppler'i ve aşırı gecikmeyi alıyoruz
   [L_total_dB, fd_max_Hz, excess_delay_ns] = leo_channel(v_uav_kmh, h_sat_km, theta_deg);
  
   %% 2. 3GPP TR 36.101 EVA (Extended Vehicular A) Gecikme Profili
   eva_delays_ns = [0, 30, 150, 310, 370, 710, 1090, 1730, 2510];
   eva_power_dB  = [0, -1.5, -1.4, -3.6, -0.6, -9.1, -7.0, -12.0, -16.9];
  
   % leo_channel'dan gelen atmosferik 'Aşırı Gecikme'yi tüm yollara ekliyoruz
   tau_ns = eva_delays_ns + excess_delay_ns;
  
   %% 3. Güç Dönüşümleri (dB -> Lineer)
   eva_power_lin = 10.^(eva_power_dB / 10);
   eva_amplitudes = sqrt(eva_power_lin);
  
   % Atmosferik Kaybı (L_total_dB) lineer voltaj düşüşüne çeviriyoruz
   % Sinyal zayıfladığı için eksi (-) alıyoruz. Voltaj olduğu için 20'ye bölüyoruz.
   atmos_loss_lin = 10^(-L_total_dB / 20);
  
   %% 4. Her Tap İçin Rassal Doppler ve Rayleigh Sönümlenmesi (Fading)
   num_taps = length(eva_delays_ns);
   h_gains = zeros(1, num_taps);
   fd_taps = zeros(1, num_taps);
  
   for k = 1:num_taps
       % Rassal geliş açısı (Scattering Angle)
       theta_k = 2 * pi * rand();
      
       % Her yol (tap) için o açıya düşen Doppler izdüşümü
       fd_taps(k) = fd_max_Hz * cos(theta_k);
      
       % Bağımsız Rayleigh Fading (Rassal faz ve genlik)
       tap_fading = (randn() + 1j*randn()) / sqrt(2);
      
       % Toplam Kanal Kazancı: (EVA Profili) * (Atmosfer Kaybı) * (Rayleigh)
       h_gains(k) = eva_amplitudes(k) * atmos_loss_lin * tap_fading;
   end
end