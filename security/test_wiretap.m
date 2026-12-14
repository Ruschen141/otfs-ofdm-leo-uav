clc; clear; close all;

fprintf('=== wiretap_model mantik testi ===\n\n');

cases = [
    20 10
    10 10
    5  12
];

for i = 1:size(cases,1)
    snrBob = cases(i,1);
    snrEve = cases(i,2);

    [SC, C_Bob, C_Eve] = wiretap_model(snrBob, snrEve);

    fprintf('Test %d:\n', i);
    fprintf('  SNR_Bob = %.1f dB, SNR_Eve = %.1f dB\n', snrBob, snrEve);
    fprintf('  C_Bob   = %.4f\n', C_Bob);
    fprintf('  C_Eve   = %.4f\n', C_Eve);
    fprintf('  SC      = %.4f\n\n', SC);
end

SNR_Bob_dB = -5:1:30;
SNR_Eve_dB = SNR_Bob_dB - 7;

[SC, C_Bob, C_Eve] = wiretap_model(SNR_Bob_dB, SNR_Eve_dB);

figure;
plot(SNR_Bob_dB, C_Bob, 'LineWidth', 2); hold on;
plot(SNR_Bob_dB, C_Eve, 'LineWidth', 2);
plot(SNR_Bob_dB, SC, 'LineWidth', 2);
grid on;
legend('C_Bob','C_Eve','SC');
xlabel('SNR Bob (dB)');
ylabel('bit/s/Hz');
title('wiretap\_model Bagimsiz Dogrulama');
