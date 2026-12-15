clc;
clear;
close all;

%% System Parameters
K  = 2;      % Channel rank
NR = 2;      % Number of receive antennas
Ld = 2;      % Degrees of freedom

%% SNR Range
SNR_dB = -20:0.1:40;
rho = 10.^(SNR_dB/10);

%% Analytical Capacity Variance
A = K^2 / (Ld * log(2)^2);
B = 2 * NR / K;

variance = A .* (B .* rho ./ (1 + B .* rho)).^2;

%% High-SNR Variance Limit
variance_limit = A;

%% Plot
figure('Color', 'w');

plot(SNR_dB, variance, 'b-', 'LineWidth', 2);
hold on;

yline(variance_limit, 'g--', 'LineWidth', 2);

grid on;
box on;

xlabel('SNR (dB)', 'FontSize', 12);
ylabel('Capacity Variance (bits/s/Hz)^2', 'FontSize', 12);

title('Analytical Capacity Variance vs. SNR');

legend('Analytical Capacity Variance', ...
       'High-SNR Variance Limit', ...
       'Location', 'southeast');

xlim([-20 40]);
ylim([0 5]);

set(gca, 'FontSize', 12);

%% Display Saturation Value
fprintf('High-SNR Variance Limit = %.4f\n', variance_limit);