% nongso_istatistik.m
% ITU-R P.618-14 Bölüm 8: non-GSO yolları için uzun vadeli istatistiklerin hesaplanması
clc; clear;
% Hedef: Sistemimizin örneğin 20 dB'lik bir kayba (impairment level) ne kadar dayanabildiğini bulmak.
target_impairment_dB = 160;
fprintf('--- ITU-R P.618-14 BÖLÜM 8: NON-GSO İSTATİSTİK ANALİZİ ---\n\n');
%% a) Minimum ve maksimum yükseliş açılarını belirleyin
theta_min = 10; % Ufka yakın en düşük operasyonel açı (derece)
theta_max = 90; % Tam tepe noktası (derece)
%% b) Operasyonel aralığı küçük artışlara (dilimlere) bölün (örneğin 5 derece)
theta_step = 5;
theta_array = theta_min : theta_step : theta_max;
num_bins = length(theta_array);
%% c) Her dilimde uydunun görünme zaman yüzdesini hesaplayın
% Not: Gerçek bir sistemde bu veri yörünge mekaniği simülasyonundan gelir.
% Burada LEO uydusunun gökyüzündeki görünürlüğünü basit bir modelle (örneğin ufukta
% daha çok zaman geçirdiği, tepede hızlı geçtiği bir dağılım) simüle ediyoruz.
P_visible = ones(1, num_bins); % Şimdilik eşit dağılım kabul edelim
P_visible = (P_visible / sum(P_visible)) * 100; % Toplamı %100 olacak şekilde normalize ettik.
total_system_time_exceeded = 0;
fprintf('Hedef Zayıflama (Impairment Level): %.1f dB\n', target_impairment_dB);
fprintf('Açı (Der) | Görünme Yüzdesi(%%) | Dilim Aşılma(%%) | Ortak Aşılma(%%)\n');
fprintf('-------------------------------------------------------------------\n');
for k = 1:num_bins
   current_theta = theta_array(k);
  
   %% d) Verilen zayıflama (impairment) seviyesinin, o dilim için yüzde kaç aşıldığını bulun
   % leo_channel.m normalde belli bir yüzde (%0.01) için dB verir.
   % Burada tersten giderek (veya farklı p değerleri için deneyerek) o dB'in yüzde kaç
   % ihtimalle aşıldığını (P_exceed_at_theta) bulmamız gerekir.
  
   % Ali Osman'ın Kanal Modelini (leo_channel) Çağırma:
   % (Simülasyon için temsili bir P_exceed_at_theta hesaplıyoruz)
   % Açı düştükçe, hedef kayba (20 dB) ulaşma ve aşma ihtimali ARTAR.
   [L_total, ~, ~] = leo_channel(300, 600, current_theta);
  
   % Eğer bu açıdaki temel kayıp hedeften büyükse, bu açıda sinyal hep kesiktir (%100).
   % Değilse, hava koşullarına (yağmur vb.) bağlı bir olasılık atarız.
   if L_total > target_impairment_dB
       P_exceed_at_theta = 100;
   else
       % Açının düşüklüğüne göre artan ampirik bir aşılma ihtimali (Örnek)
       P_exceed_at_theta = 100 * exp(-0.1 * current_theta);
   end
  
   %% e) c ve d sonuçlarını çarpıp 100'e bölün
   % Bu, bu belirli açı dilimindeyken sistemin kesilme olasılığıdır.
   joint_probability = (P_visible(k) * P_exceed_at_theta) / 100;
  
   %% f) Toplam sistem süresi yüzdesine ulaşmak için değerleri toplayın
   total_system_time_exceeded = total_system_time_exceeded + joint_probability;
  
   fprintf('  %3d     |      %6.2f       |     %6.2f      |     %6.4f\n', ...
       current_theta, P_visible(k), P_exceed_at_theta, joint_probability);
end
fprintf('-------------------------------------------------------------------\n');
fprintf('TOPLAM SİSTEM KESİNTİ YÜZDESİ (Bölüm 8 Sonucu): %%%.4f\n', total_system_time_exceeded);
fprintf('Sistem Kullanılabilirliği (Availability)      : %%%.4f\n', 100 - total_system_time_exceeded);
fprintf('===================================================================\n');

