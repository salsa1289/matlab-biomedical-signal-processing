%% BME 532 LAB 3 - Fourier Series in MATLAB
clear; clc; close all;
Nvalues = [5 20 50 500];

%% A.1 - Fundamental frequencies and Fourier coefficients
disp('A.1: Fundamental frequencies: x1=pi/10, x2=pi/10, x3=pi/20 rad/unit');

%% A.2 - Magnitude and phase spectra of x1, x2, x3 (12 figures)
for signal = 1:3
    for N = Nvalues
        plotSpectrum(sprintf('x%d',signal), -N:N);
        saveFigurePNG(gcf, sprintf('A2_x%d_N%d.png',signal,N));
    end
end

%% A.3 - Compare four magnitude spectra of x2 in one figure
figure('Name','A.3 - x2 magnitude comparison');
colors = lines(4);
for k = 1:4
    N = Nvalues(k);
    n = -N:N;
    [D,w0] = coefficients('x2',n);
    subplot(2,2,k);
    h = stem(n*w0,abs(D),'Color',colors(k,:),'LineWidth',0.7+0.3*k);
    h.MarkerSize = 3;
    xlabel('Frequency (rad/unit)'); ylabel('|D_n|');
    title(sprintf('x2: -%d <= n <= %d',N,N));
    legend(sprintf('N = %d',N),'Location','best'); grid on;
end
saveFigurePNG(gcf, 'A3_x2_Magnitude_Comparison.png');

%% A.4 - Reconstruct x1, x2 and x3 (3 figures, four subplots each)
for signal = 1:3
    figure('Name',sprintf('A.4 - x%d reconstructions',signal));
    for k = 1:4
        N = Nvalues(k);
        [t,y] = reconstructSignal(sprintf('s%d',signal),-N:N);
        subplot(2,2,k);
        plot(t,y,'LineWidth',1.1); grid on;
        xlabel('Time'); ylabel('Amplitude');
        title(sprintf('x%d reconstruction, N = %d',signal,N));
    end
    saveFigurePNG(gcf, sprintf('A4_x%d_Reconstruction.png',signal));
end

%% B.1 - Shift x2(t) right by 4 units
tB = -60:0.01:60;
w02 = pi/10;
x2fun = @(t) (square(w02*t)+1)/2;
xDfun = @(t) x2fun(t-4);
figure('Name','B.1 - Shifted x2');
plot(tB,xDfun(tB),'LineWidth',1.2); grid on;
xlabel('Time'); ylabel('x_D(t)'); title('B.1: x_D(t) = x_2(t-4)');
axis([-60 60 -0.2 1.2]);
saveFigurePNG(gcf, 'B1_Shifted_x2.png');

%% B.3 - Fourier coefficients and spectra of xD and x4 (8 figures)
for signalID = {'xd','x4'}
    for N = Nvalues
        plotSpectrum(signalID{1},-N:N);
        saveFigurePNG(gcf, sprintf('B3_%s_N%d.png',signalID{1},N));
    end
end

%% LOCAL
function [D,w0] = coefficients(signalID,n)
    n = double(n);
    D = zeros(size(n));
    switch lower(signalID)
        case {'x1','s1'}
            w0 = pi/10;
            D(n==3) = 1/2;
            D(n==-3) = 1/2;
            D(n==1) = 1/(4*1j);
            D(n==-1) = -1/(4*1j);
        case {'x2','s2'}
            w0 = pi/10;
            D = 0.5*sinc(n/2);
        case {'x3','s3'}
            w0 = pi/20;
            D = 0.25*sinc(n/4);
        case 'xd'
            w0 = pi/10;
            D = 0.5*sinc(n/2).*exp(-1j*n*w0*4);
        case 'x4'
            w0 = pi/10;
            D = 0.5*sinc(n/2);
            D(n==0) = 0;
        otherwise
            error('Unknown signal ID: %s',signalID);
    end
end

function plotSpectrum(signalID,n)
    [D,w0] = coefficients(signalID,n);
    frequency = n*w0;
    figure('Name',sprintf('Spectrum %s, N=%d',signalID,max(abs(n))));
    subplot(2,1,1);
    stem(frequency,abs(D),'filled','MarkerSize',2);
    xlabel('Frequency (rad/unit)'); ylabel('|D_n|');
    title(sprintf('%s magnitude spectrum, N=%d',signalID,max(abs(n))));
    grid on;
    subplot(2,1,2);
    phase = angle(D);
    phase(abs(D)<1e-10) = NaN; % Phase undefined for zero coefficients
    stem(frequency,phase,'filled','MarkerSize',2);
    xlabel('Frequency (rad/unit)'); ylabel('Phase (rad)');
    title(sprintf('%s phase spectrum, N=%d',signalID,max(abs(n))));
    ylim([-pi-0.2 pi+0.2]); grid on;
end

function [t,y] = reconstructSignal(spectrumID,n)
    t = -300:1:300;
    [D,w0] = coefficients(spectrumID,n);
    y = zeros(size(t));
    for k = 1:length(n)
        y = y + D(k)*exp(1j*n(k)*w0*t);
    end
    y = real(y);
end

function saveFigurePNG(fig, filename)
    % Save a high-resolution PNG in a dedicated folder.
    scriptPath = mfilename('fullpath');
    if isempty(scriptPath)
        baseFolder = pwd;
    else
        baseFolder = fileparts(scriptPath);
    end
    outputFolder = fullfile(baseFolder, 'BME532_Lab3_Figures');
    if ~exist(outputFolder, 'dir')
        mkdir(outputFolder);
    end
    exportgraphics(fig, fullfile(outputFolder, filename), 'Resolution', 300);
end
