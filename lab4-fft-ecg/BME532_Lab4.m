%% Prep
clear; clc; close all;
folder = 'Lab4_Figures';
if ~exist(folder,'dir'), mkdir(folder); end
x = [ones(1,10), zeros(1,90)];
n = 0:99;
N = length(x);
w = (-N/2:N/2-1)*2*pi/N;
X = fft(x);
figure; stairs(n,x,'b','LineWidth',2); grid on;
xlabel('Time index'); ylabel('Amplitude'); title('Original Box Signal'); legend('x(t)');
savefigpng(folder,'Preparation_1');
spectra(w,X,'Original Box Signal','Angular frequency (rad/sample)');
savefigpng(folder,'Preparation_2');
figure; plot(n,real(ifft(X)),'b','LineWidth',2); hold on;
plot(n,x,'r--','LineWidth',1.2); grid on;
xlabel('Time index'); ylabel('Amplitude'); title('Signal Reconstruction'); legend('Reconstructed','Original');
savefigpng(folder,'Preparation_3');

%% A1 
z = conv(x,x);
nz = 0:length(z)-1;
figure; subplot(2,1,1); plot(n,x,'b','LineWidth',2); grid on;
xlabel('Time index'); ylabel('Amplitude'); title('Original Signal');
subplot(2,1,2); plot(nz,z,'r','LineWidth',2); grid on;
xlabel('Time index'); ylabel('Amplitude'); title('Convolution of x with itself');
savefigpng(folder,'A1');

%% A2
Z = X.*X;
spectra(w,Z,'Product of Fourier Spectra','Angular frequency (rad/sample)');
savefigpng(folder,'A2');

%% A3 
z_hat = real(ifft(Z));
figure; subplot(2,1,1);
plot(nz,z,'b','LineWidth',2); grid on;
xlabel('Time index'); ylabel('Amplitude'); title('A1: Linear Convolution');
legend('Original z(t)'); xlim([0 198]);
subplot(2,1,2);
plot(nz,[z_hat, zeros(1,length(z)-length(z_hat))],'r','LineWidth',1.5); grid on;
xlabel('Time index'); ylabel('Amplitude'); title('A3: Inverse Fourier Transform');
legend('Reconstructed z(t)'); xlim([0 198]);
savefigpng(folder,'A3');

%% A4 
x5 = [ones(1,5),zeros(1,95)];
x25 = [ones(1,25),zeros(1,75)];
X5 = fft(x5); X25 = fft(x25);
phase5 = fftshift(angle(X5)); phase25 = fftshift(angle(X25));
figure; subplot(2,1,1); plot(w,fftshift(abs(X5)),'r','LineWidth',1.5); hold on;
plot(w,fftshift(abs(X)),'b','LineWidth',2);
plot(w,fftshift(abs(X25)),'k','LineWidth',1.2); grid on;
xlabel('Angular frequency (rad/sample)'); ylabel('Magnitude'); title('Effect of Pulse Width');
legend('Width 5','Width 10','Width 25');
subplot(2,1,2); plot(w,phase5,'r','LineWidth',1.5); hold on;
plot(w,fftshift(angle(X)),'b','LineWidth',2);
plot(w,phase25,'k','LineWidth',1.2); grid on;
xlabel('Angular frequency (rad/sample)'); ylabel('Phase (rad)');
title('Phase Spectra for Different Pulse Widths');
legend('Width 5','Width 10','Width 25');
savefigpng(folder,'A4');

%% A5 
wp = x.*exp(1j*pi*n/3);
wm = x.*exp(-1j*pi*n/3);
wc = x.*cos(pi*n/3);
W = [X;fft(wp);fft(wm);fft(wc)];
styles = {'b-','r--','g-.','k:'}; widths = [2,1.6,1.4,1.2];
labels = {'Original','Positive shift','Negative shift','Cosine modulation'};
figure;
for k = 1:2
    subplot(2,1,k); hold on;
    for i = 1:4
        if k == 1, v = abs(W(i,:)); else, v = angle(W(i,:)); end
        plot(w,fftshift(v),styles{i},'LineWidth',widths(i));
    end
    grid on; xlabel('Angular frequency (rad/sample)'); legend(labels);
    if k == 1, ylabel('Magnitude'); title('Magnitude Spectra');
    else, ylabel('Phase (rad)'); title('Phase Spectra'); end
end
savefigpng(folder,'A5');

%% B1
dataFile = fullfile(fileparts(mfilename('fullpath')), 'lab1D_variables.mat');
if isfile(dataFile)
    data = load(dataFile,'mhb','t','ts');
    ecg = data.mhb(:).'; t = data.t(:).';
    ts = data.ts;
    dataLabel = 'Local ECG dataset';
else
    % Synthetic periodic pulse train for a reproducible public demonstration.
    % Not physiological measurements; no supplied ECG data is redistributed.
    ts = 0.00025;
    t = (0:29999)*ts;
    fDemo = 11/(length(t)*ts);
    phase = mod(t*fDemo,1);
    ecg = 0.15*exp(-((phase-0.16)/0.035).^2) ...
          -0.12*exp(-((phase-0.36)/0.018).^2) ...
          +1.00*exp(-((phase-0.40)/0.022).^2) ...
          -0.20*exp(-((phase-0.44)/0.020).^2) ...
          +0.28*exp(-((phase-0.69)/0.065).^2);
    dataLabel = 'Synthetic ECG-like demonstration';
end
fprintf('Input: %s\n',dataLabel);
N = length(ecg);
f = (-floor(N/2):ceil(N/2)-1)/(ts*N);
E = fft(ecg);
spectra(f,E,dataLabel,'Frequency (Hz)');
subplot(2,1,1); xlim([-100 100]);
subplot(2,1,2); xlim([-100 100]);
savefigpng(folder,'B1');
a = abs(fftshift(E)); idx = find(f >= 1 & f <= 2);
[~,k] = max(a(idx)); f0 = f(idx(k)); T0 = 1/f0;
fprintf('ECG fundamental frequency: %.4f Hz\nECG period: %.4f s\n',f0,T0);

%% B2
M = min(N, max(1, round(T0/ts)));
x_ecg = [zeros(1,M),ecg(1:M),zeros(1,M)];
L = length(x_ecg); te = (0:L-1)*ts;
f = (-floor(L/2):ceil(L/2)-1)/(ts*L);
XE = fft(x_ecg);
spectra(f,XE,'Single ECG Period with Zero Padding','Frequency (Hz)');
subplot(2,1,1); xlim([-100 100]);
subplot(2,1,2); xlim([-100 100]);
savefigpng(folder,'B2');

%% B3 
wm = 2*pi*700;
y = x_ecg.*cos(wm*te);
figure; plot(te,y,'b','LineWidth',1); grid on;
xlabel('Time (s)'); ylabel('Amplitude'); title(['Modulated: ' dataLabel]);
savefigpng(folder,'B3_Time');
Y = fft(y);
spectra(f,Y,'Modulated ECG','Frequency (Hz)');
subplot(2,1,1); xlim([-2000 2000]);
subplot(2,1,2); xlim([-2000 2000]);
savefigpng(folder,'B3_Spectra');

%% B4 
z_ecg = y.*cos(wm*te);
figure; plot(te,z_ecg,'r','LineWidth',1); grid on;
xlabel('Time (s)'); ylabel('Amplitude'); title(['Demodulated before filtering: ' dataLabel]);
savefigpng(folder,'B4_Time');
ZE = fft(z_ecg);
spectra(f,ZE,'Demodulated ECG Before Filtering','Frequency (Hz)');
subplot(2,1,1); xlim([-2000 2000]);
subplot(2,1,2); xlim([-2000 2000]);
savefigpng(folder,'B4_Spectra');

%% functions
function spectra(axisValues,F,name,axisLabel)
    figure; subplot(2,1,1); plot(axisValues,fftshift(abs(F)),'b','LineWidth',1.5); grid on;
    xlabel(axisLabel); ylabel('Magnitude'); title([name ' - Magnitude']);
    subplot(2,1,2); plot(axisValues,fftshift(angle(F)),'r','LineWidth',1); grid on;
    xlabel(axisLabel); ylabel('Phase (rad)'); title([name ' - Phase']);
end
function savefigpng(folder,name)
    exportgraphics(gcf,fullfile(folder,[name '.png']),'Resolution',300);
end
