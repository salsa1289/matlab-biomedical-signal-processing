  %% BME 532 Lab 2
% Standalone portfolio version: characteristic roots calculated locally.
clear; clc; close all;
u = @(t) double(t>=0);
outdir = fullfile(pwd,'Lab2_Figures');
if ~exist(outdir,'dir'), mkdir(outdir); end

%% A.1 
R = [1e4 1e4 1e4]; C = [1e-6 1e-6];
lambda = characteristicRoots(R,C);
disp('A.1 Characteristic roots (1/s):');
disp(table((1:numel(lambda))',lambda,'VariableNames',{'Root_Number','Lambda_per_second'}));

%% A.2 
R = [1e4 1e4 1e4]; C = [1e-6 1e-6];
coef = [1 (1/R(1)+1/R(2)+1/R(3))/C(2) 1/(R(1)*R(2)*C(1)*C(2))];
lam = roots(coef); b = -1/(R(1)*R(3)*C(1)*C(2));
C1 = b/(lam(1)-lam(2)); C2 = -C1;
t = 0:0.0005:0.1;
hA = C1*exp(lam(1)*t)+C2*exp(lam(2)*t);
fprintf('A.2: lambda1=%g, lambda2=%g; C1=%g, C2=%g\n',lam(1),lam(2),C1,C2);
figure('Name','A2'); plot(t,hA,'LineWidth',1.7); grid on;
xlabel('Time (s)'); ylabel('h(t)'); title('A.2 Op-amp impulse response');
saveas(gcf,fullfile(outdir,'A2_Impulse_Response.png'));

%% A.3
lambda_function = characteristicRoots(R,C);
disp('A.3 Function output:'); disp(lambda_function);

%% B.1
xB1 = @(t) 1.5*sin(pi*t).*(u(t)-u(t-1));
hB1 = @(t) 1.5*(u(t)-u(t-1.5))-u(t-2)+u(t-2.5);
tau = -1:0.005:4; tvec = -0.25:0.1:3.75;
frames = [1 7 12 17 22 27 33 41];
runConvolutionFrames(xB1,hB1,tau,tvec,frames,outdir,'B1',true);

%% B.2
t = -1:0.005:4;
x = @(t) u(t)-u(t-2);
w = @(t) u(t)-2*u(t-1)+u(t-2);
h = @(t) t.*(u(t)-u(t-1));
figure('Name','B2');
plot(t,x(t),'b','LineWidth',1.8); hold on;
plot(t,w(t),'r','LineWidth',1.6);
plot(t,h(t),'g','LineWidth',2); grid on;
xlabel('Time (s)'); ylabel('Amplitude'); title('B.2 Signals x(t), w(t), h(t)');
legend('x(t)','w(t)','h(t)','Location','best');
saveas(gcf,fullfile(outdir,'B2_Three_Signals.png'));

%% B.3
tau = -1:0.005:4; tvec = -0.25:0.1:3.75;
frames = [1 7 12 17 22 27 33 41];
yxw = runConvolutionFrames(x,w,tau,tvec,frames,outdir,'B3_xw',true);
yxh = runConvolutionFrames(x,h,tau,tvec,frames,outdir,'B3_xh',true);

yexact = zeros(size(tvec));
yexact(tvec>=0 & tvec<1) = tvec(tvec>=0 & tvec<1);
yexact(tvec>=1 & tvec<2) = 2-tvec(tvec>=1 & tvec<2);
yexact(tvec>=2 & tvec<3) = 2-tvec(tvec>=2 & tvec<3);
yexact(tvec>=3 & tvec<4) = tvec(tvec>=3 & tvec<4)-4;
figure('Name','B3 comparison');
plot(tvec,yxw,'b-','LineWidth',2); hold on;
plot(tvec,yexact,'r--','LineWidth',1.5); grid on;
xlabel('Time (s)'); ylabel('(x*w)(t)');
title('B.3 Numerical vs analytical convolution');
legend('MATLAB numerical','Analytical (hand solution)','Location','best');
saveas(gcf,fullfile(outdir,'B3_Side_by_Side_Comparison.png'));
fprintf('B.3 maximum absolute discrepancy = %.5g\n',max(abs(yxw-yexact)));

%% B.4
disp('B.4: B1 x duration 1, h duration 2.5 => up to 3.5 s.');
disp('B.4: B3 x duration 2, w duration 2 => 4 s; h duration 1 => 3 s.');

%% C.1 
u = @(t) double(t>=0);
t = -1:0.001:5;
h1 = @(t) exp(t/5).*u(t);
h2 = @(t) 4*exp(-t/5).*u(t);
h3 = @(t) 4*exp(-t).*u(t);
h4 = @(t) (4*exp(-t/5)-4*exp(-t)).*u(t);
figure('Name','C1');
plot(t,h1(t),'b','LineWidth',1.5); hold on;
plot(t,h2(t),'r','LineWidth',1.7);
plot(t,h3(t),'g','LineWidth',1.9);
plot(t,h4(t),'m','LineWidth',2.1); grid on;
xlabel('Time (s)'); ylabel('Impulse response');
title('C.1 Four systems'); legend('S1','S2','S3','S4','Location','best');
saveas(gcf,fullfile(outdir,'C1_Four_Impulse_Responses.png'));

%% C.2
System = {'S1';'S2';'S3';'S4'};
Characteristic_Roots = {'+1/5';'-1/5';'-1';'-1/5, -1'};
rootsTable = table(System,Characteristic_Roots);
disp('C.2 Characteristic roots:'); disp(rootsTable);

%% C.3 
dtau = 0.005; tau = 0:dtau:20; tvec = 0:0.1:20;
window = @(t) double(t>0 & t<20);
xC = @(t) (u(t)-u(t-3)).*sin(5*t);
H = {@(t) h1(t).*window(t), @(t) h2(t).*window(t), ...
     @(t) h3(t).*window(t), @(t) h4(t).*window(t)};
Y = zeros(4,numel(tvec));
for k = 1:4
    for j = 1:numel(tvec)
        Y(k,j) = sum(H{k}(tau).*xC(tvec(j)-tau))*dtau;
    end
    figure('Name',sprintf('C3 S%d',k));
    plot(tvec,Y(k,:),'LineWidth',1.7); grid on;
    xlabel('Time (s)'); ylabel(sprintf('y_%d(t)',k));
    title(sprintf('C.3 Final convolution output, system S%d',k));
    saveas(gcf,fullfile(outdir,sprintf('C3_System_%d_Output.png',k)));
end
figure('Name','C3 linearity check');
plot(tvec,Y(4,:),'k-','LineWidth',2); hold on;
plot(tvec,Y(2,:)-Y(3,:),'r--','LineWidth',1.5); grid on;
xlabel('Time (s)'); ylabel('Output'); title('C.3 Superposition: y4 = y2 - y3');
legend('y4','y2-y3','Location','best');
saveas(gcf,fullfile(outdir,'C3_Linearity_Comparison.png'));
fprintf('C.3 max |y4-(y2-y3)| = %.5g\n',max(abs(Y(4,:)-(Y(2,:)-Y(3,:)))));

%% C.4 BIBO stability of ORIGINAL unwindowed systems

disp('C.4 S1 UNSTABLE; S2 STABLE; S3 STABLE; S4 STABLE.');
disp('C.4 Integrals of |h(t)|: S1=Inf, S2=20, S3=4, S4=16.');

%% 
function y = runConvolutionFrames(x,h,tau,tvec,frames,outdir,prefix,interactive)
    dtau = tau(2)-tau(1);
    y = NaN(size(tvec));
    f = figure('Name',prefix);
    for j = 1:numel(tvec)
        t = tvec(j);
        product = h(tau).*x(t-tau);
        y(j) = sum(product)*dtau;
        if ~ismember(j,frames), continue; end
        figure(f);
        subplot(2,1,1); cla;
        plot(tau,h(tau),'k-','LineWidth',1.5); hold on;
        plot(tau,x(t-tau),'b--','LineWidth',1.5);
        area(tau,product,'FaceColor',[.7 .7 .7],'FaceAlpha',.55);
        grid on; xlim([tau(1) tau(end)]);
        xlabel('\tau'); ylabel('Amplitude');
        title(sprintf('%s: t = %.2f s',prefix,t));
        legend('Second signal','Shifted first signal','Product','Location','best');
        subplot(2,1,2); cla;
        plot(tvec(1:j),y(1:j),'LineWidth',1.8); grid on;
        xlim([tvec(1) tvec(end)]);
        xlabel('t'); ylabel('Convolution output');
        title('Accumulated convolution');
        saveas(f,fullfile(outdir,sprintf('%s_Frame_%02d.png',prefix,j)));
        if interactive && usejava('desktop')
            fprintf('%s frame %d: press a key in the MATLAB Command Window to advance.\n',prefix,j);
            % drawnow; % replaced with pause per lab instructions
            pause;
        end
    end
end

function lambda = characteristicRoots(R,C)
    a1 = (sum(1./R))/C(2);
    a0 = 1/(R(1)*R(2)*C(1)*C(2));
    lambda = roots([1, a1, a0]);
end
