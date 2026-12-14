% test_nongso.m
% ITU-R P.618 Bölüm 8: non-GSO yolları için çoklu açı testi
h_sat = 600;            % Uydu İrtifası (km)
hizlar = [0, 150, 300]; % İHA Hızları (km/h)
acilar = [10, 30, 60];  % Yükseliş Açıları (Derece)
fprintf('=======================================================================\n');
fprintf('       ITU-R P.618-14 NON-GSO KANAL İSTATİSTİKLERİ (L-BANDI)\n');
fprintf('=======================================================================\n');
for theta = acilar
   fprintf('\n>>> UYDU YÜKSELİŞ AÇISI: %d Derece <<<\n', theta);
   fprintf('-----------------------------------------------------------------------\n');
   fprintf('İHA Hızı (km/h) | Toplam Kayıp (dB) | Doppler (Hz) | Gecikme (ns)\n');
   fprintf('-----------------------------------------------------------------------\n');
  
   for v = hizlar
       % leo_channel fonksiyonunu çağırıyoruz
       [L_total, fd, delay] = leo_channel(v, h_sat, theta);
      
       % Sonuçları tablo formatında yazdır
       fprintf('      %3d       |       %6.2f      |    %6.2f    |   %6.2f\n', v, L_total, fd, delay);
   end
end
fprintf('=======================================================================\n');

