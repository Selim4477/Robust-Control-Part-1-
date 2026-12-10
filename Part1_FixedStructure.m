%% The basics
clear; close all; clc;
load('Assignment_Data_SC42145_2026.mat');
set(groot, 'defaultAxesToolbarVisible', 'off');

s = tf('s');

if ~isfolder('figures')
    mkdir('figures');
end

set(groot, 'defaultAxesFontSize', 10);
set(groot, 'defaultLineLineWidth', 1.2);
set(groot, 'defaultFigureColor', 'w');

G = FWT(:, 1:2);

%% Weights and the full H-infinity controller of the MIMO part
Wp11 = (s/2.6 + 0.3*2*pi)/(s + 0.3*2*pi*1e-4);
Wu22 = (6e-3*s^2 + 7e-4*s + 5e-5)/(s^2 + 14e-4*s + 1e-6);
Wp = blkdiag(Wp11, 0.1);
Wu = blkdiag(0.01, Wu22);

G.InputName  = 'u';
G.OutputName = 'y';
Wp.InputName  = 'v';
Wp.OutputName = 'z1';
Wu.InputName  = 'u';
Wu.OutputName = 'z2';
Sum = sumblk('v = w + y', 2);
P = minreal(connect(G, Wp, Wu, Sum, {'w', 'u'}, {'z1', 'z2', 'v'}));
[K_hinf, ~, gamma_hinf] = hinfsyn(P, 2, 2);
fprintf('Full H-infinity controller: gamma = %.3f, %d states\n\n', gamma_hinf, size(K_hinf.A, 1));

%% Structure of the optimal H-infinity controller
names_K = {'K11 (omega_r -> beta)', 'K12 (z -> beta)'; 'K21 (omega_r -> tau_e)', 'K22 (z -> tau_e)'};
for i = 1:2
    for j = 1:2
        fprintf('Peak gain of %s: %.3g\n', names_K{i,j}, getPeakGain(K_hinf(i,j)));
    end
end
disp(' ')

w_K = [1e-3 1e-2 0.05 0.1 0.2 1 10 100];
fprintf('|K11| at');
fprintf('  %g: %.3g', [w_K; abs(squeeze(freqresp(K_hinf(1,1), w_K)))']);
fprintf('\n|K21| at');
fprintf('  %g: %.3g', [w_K; abs(squeeze(freqresp(K_hinf(2,1), w_K)))']);
fprintf('\n\n');

w_plot = logspace(-4, 2, 2000);
magK11 = squeeze(bode(K_hinf(1,1), w_plot));
magK21 = squeeze(bode(K_hinf(2,1), w_plot));
figure;
semilogx(w_plot, 20*log10(magK11), 'b', w_plot, 20*log10(magK21), 'r'); grid on;
xticks(10.^(-4:2:2));
xlabel('Frequency (rad/s)'); ylabel('Magnitude (dB)');
legend('K_{11} (\omega_r \rightarrow \beta)', 'K_{21} (\omega_r \rightarrow \tau_e)', 'Location', 'southwest');
title('Elements of the H_\infty controller');
save_fig('FS_Khinf_elements', 8, 7);

%% Fixed structure 1: the example structure of the assignment
Kp1 = realp('Kp1', 1);  Ki1 = realp('Ki1', 1);
Kd1 = realp('Kd1', 1);  Tf1 = realp('Tf1', 1);
Kp2 = realp('Kp2', 1);
Kp3 = realp('Kp3', 1);
Kp4 = realp('Kp4', 1);  Ki4 = realp('Ki4', 1);
Tf1.Minimum = 1e-3;

K_struct = [Kp1 + Ki1/s + Kd1*s/(Tf1*s + 1), Kp2;
            Kp3,                             Kp4 + Ki4/s];

Wp_con = Wp;   Wp_con.u = 'v';  Wp_con.y = 'z1';
Wu_con = Wu;   Wu_con.u = 'u';  Wu_con.y = 'z2';
G_con = FWT(:, 1:2);  G_con.u = 'u';  G_con.y = 'y_nom';
K_con = K_struct;     K_con.u = 'v';  K_con.y = 'u';
Sum_con = sumblk('v = y_nom + w', 2);
P_con_ex = connect(G_con, Wp_con, Wu_con, K_con, Sum_con, {'w'}, {'z1', 'z2'});

opt = hinfstructOptions('Display', 'final', 'RandomStart', 20);
rng(0);
[N_ex, gamma_ex] = hinfstruct(P_con_ex, opt);

Kp1_ex = N_ex.Blocks.Kp1.Value;  Ki1_ex = N_ex.Blocks.Ki1.Value;
Kd1_ex = N_ex.Blocks.Kd1.Value;  Tf1_ex = N_ex.Blocks.Tf1.Value;
Kp2_ex = N_ex.Blocks.Kp2.Value;  Kp3_ex = N_ex.Blocks.Kp3.Value;
Kp4_ex = N_ex.Blocks.Kp4.Value;  Ki4_ex = N_ex.Blocks.Ki4.Value;
K_ex = [Kp1_ex + Ki1_ex/s + Kd1_ex*s/(Tf1_ex*s + 1), Kp2_ex;
        Kp3_ex,                                      Kp4_ex + Ki4_ex/s];

fprintf('\nExample structure: peak gain gamma = %.3f\n', gamma_ex);
fprintf('  beta  = (%.3g + %.3g/s + %.3g s/(%.3g s + 1)) omega_r + %.3g z\n', ...
    Kp1_ex, Ki1_ex, Kd1_ex, Tf1_ex, Kp2_ex);
fprintf('  tau_e = %.3g omega_r + (%.3g + %.3g/s) z\n', Kp3_ex, Kp4_ex, Ki4_ex);

fprintf('  ||Wu(0)*inv(G(0))|| = %.3f\n\n', norm(blkdiag(0.01, dcgain(Wu22))*inv(dcgain(G))));

%% Fixed structure 2: own structure based on the H-infinity controller
Kp1 = realp('Kp1', 1);  Ki1 = realp('Ki1', 1);
Kd1 = realp('Kd1', 1);  Tf1 = realp('Tf1', 1);
Kp3 = realp('Kp3', 1);  Tf3 = realp('Tf3', 1);
Tf1.Minimum = 1e-3;
Tf3.Minimum = 1e-3;

K_struct = [Kp1 + Ki1/s + Kd1*s/(Tf1*s + 1), 0;
            Kp3*Tf3*s/(Tf3*s + 1),           0];

K_con = K_struct;  K_con.u = 'v';  K_con.y = 'u';
P_con_own = connect(G_con, Wp_con, Wu_con, K_con, Sum_con, {'w'}, {'z1', 'z2'});

rng(0);
[N_own, gamma_own] = hinfstruct(P_con_own, opt);

Kp1_own = N_own.Blocks.Kp1.Value;  Ki1_own = N_own.Blocks.Ki1.Value;
Kd1_own = N_own.Blocks.Kd1.Value;  Tf1_own = N_own.Blocks.Tf1.Value;
Kp3_own = N_own.Blocks.Kp3.Value;  Tf3_own = N_own.Blocks.Tf3.Value;
K_own = [Kp1_own + Ki1_own/s + Kd1_own*s/(Tf1_own*s + 1), 0;
         Kp3_own*Tf3_own*s/(Tf3_own*s + 1),               0];

fprintf('\nOwn structure: peak gain gamma = %.3f\n', gamma_own);
fprintf('  beta  = (%.3g + %.3g/s + %.3g s/(%.3g s + 1)) omega_r\n', Kp1_own, Ki1_own, Kd1_own, Tf1_own);
fprintf('  tau_e = %.3g * %.3g s/(%.3g s + 1) omega_r (high-pass, corner at %.3g rad/s)\n\n', ...
    Kp3_own, Tf3_own, Tf3_own, 1/Tf3_own);

%% Closed loop: stability, S and T, weighted requirements
K_list = {K_hinf, K_ex, K_own};
names = {'H-infinity', 'Example structure', 'Own structure'};
colors = {'r', 'm', 'g'};
w_test = logspace(-5, 3, 50000);

S_list = cell(1, 3);
T_list = cell(1, 3);
CL_list = cell(1, 3);
for k = 1:3
    Kk = K_list{k};
    L = -G*Kk;
    S_list{k} = feedback(eye(2), L);
    T_list{k} = feedback(L, eye(2));
    S = S_list{k};
    KS = Kk*S;
    CL_list{k} = feedback(FWT, Kk, [1 2], [1 2], +1);

    [pk_S, w_pk_S] = getPeakGain(S);
    [pk_T, w_pk_T] = getPeakGain(T_list{k});
    p_cl = pole(CL_list{k});
    fprintf('%s: %d states, largest real part of the closed-loop poles = %.4f\n', ...
        names{k}, size(minreal(ss(Kk)).A, 1), max(real(p_cl)));
    fprintf('  slow closed-loop poles (real part above -0.02):');
    fprintf('  %.4f%+.4fj', [real(p_cl(real(p_cl) > -0.02)), imag(p_cl(real(p_cl) > -0.02))]');
    fprintf('\n');
    fprintf('  ||N||_inf = %.3f; row peaks: Wp11*S(1,:) = %.3f, 0.1*S(2,:) = %.3f, 0.01*KS(1,:) = %.3f, Wu22*KS(2,:) = %.3f\n', ...
        peak_gain([Wp*S; Wu*KS], w_test), peak_gain(Wp11*S(1,:), w_test), peak_gain(0.1*S(2,:), w_test), ...
        peak_gain(0.01*KS(1,:), w_test), peak_gain(Wu22*KS(2,:), w_test));
    fprintf('  omega_r channel: |S11| at 0.01 rad/s = %.4f, bandwidth of S11 = %.3f rad/s, peak |S11| = %.2f\n', ...
        abs(evalfr(S(1,1), 0.01j)), bandwidth(S(1,1), w_test), getPeakGain(S(1,1)));
    fprintf('  peak sigma(S) = %.2f at %.3f rad/s, peak sigma(T) = %.2f at %.3f rad/s\n\n', ...
        pk_S, w_pk_S, pk_T, w_pk_T);
end

w_plot = logspace(-4, 2, 2000);
figure;
subplot(1,2,1);
for k = 1:3
    sv = sigma(S_list{k}, w_plot);
    semilogx(w_plot, 20*log10(sv(1,:)), colors{k}); hold on;
    semilogx(w_plot, 20*log10(sv(2,:)), [colors{k} '--'], 'HandleVisibility', 'off');
end
hold off; grid on; ylim([-100 20]); xticks(10.^(-4:2:2));
xlabel('Frequency (rad/s)'); ylabel('Singular value (dB)');
legend(names, 'Location', 'southwest');
title('S (solid: \sigma_{max}, dashed: \sigma_{min})');
subplot(1,2,2);
for k = 1:3
    sv = sigma(T_list{k}, w_plot);
    semilogx(w_plot, 20*log10(sv(1,:)), colors{k}); hold on;
end
hold off; grid on; ylim([-100 20]); xticks(10.^(-4:2:2));
xlabel('Frequency (rad/s)'); ylabel('Singular value (dB)');
legend(names, 'Location', 'southwest');
title('T (\sigma_{max})');
save_fig('FS_sigma_S_T', 16, 7);

%% Time-domain simulation: unit step in the wind speed
dt = 0.01;
t = 0:dt:600;
band = 0.01;
y_ol = step(FWT(:, 3), t);

y_all = cell(1, 3);
u_all = cell(1, 3);
dP_all = cell(1, 3);
for k = 1:3
    Kk = K_list{k};
    y = step(minreal(CL_list{k}(:, 3)), t);
    u = step(minreal(Kk*CL_list{k}(:, 3)), t);
    dP = 180*u(:,2) + 1e4*y(:,1);
    y_all{k} = y;  u_all{k} = u;  dP_all{k} = dP;

    [pk, ipk] = max(abs(y(:,1)));
    fprintf('%s:\n', names{k});
    fprintf('  peak omega_r = %.3f rad/s at %.1f s, ts = %.1f s, ts(0.009) = %.1f s, max |omega_r| after 40 s = %.4f\n', ...
        pk, t(ipk), settling_time(t, y(:,1), band), settling_time(t, y(:,1), 0.009), max(abs(y(t > 40, 1))));
    fprintf('  beta: peak %.2f, end %.2f deg, max pitch rate %.2f deg/s\n', ...
        max(u(:,1)), u(end,1), max(abs(diff(u(:,1))))/dt);
    fprintf('  tau_e: max %.2f, min %.2f N m, static part %.4f N m\n', ...
        max(u(:,2)), min(u(:,2)), real(evalfr(Kk(2,:)*CL_list{k}(:, 3), 1e-6j)));
    fprintf('  z: max %.3f, min %.3f, end %.3f m\n', max(y(:,2)), min(y(:,2)), y(end,2));
    fprintf('  power: peak %.0f W, max after 40 s %.0f W, below 100 W after %.1f s\n\n', ...
        max(abs(dP)), max(abs(dP(t > 40))), settling_time(t, dP, 100));
end

figure;
subplot(3,2,1);
plot(t, y_ol(:,1), 'k:'); hold on;
for k = 1:3
    plot(t, y_all{k}(:,1), colors{k});
end
yline(band, 'k--', 'HandleVisibility', 'off');
yline(-band, 'k--', 'HandleVisibility', 'off');
hold off; grid on; xlim([0 100]);
ylabel('\omega_r (rad/s)');
legend(['No control', names], 'Location', 'northeast');
subplot(3,2,2);
for k = 1:3
    plot(t, u_all{k}(:,1), colors{k}); hold on;
end
hold off; grid on; xlim([0 100]);
ylabel('\beta (deg)');
subplot(3,2,3);
plot(t, y_ol(:,2), 'k:'); hold on;
for k = 1:3
    plot(t, y_all{k}(:,2), colors{k});
end
hold off; grid on; xlim([0 100]);
ylabel('z (m)');
subplot(3,2,4);
for k = 1:3
    plot(t, u_all{k}(:,2), colors{k}); hold on;
end
hold off; grid on; xlim([0 100]);
ylabel('\tau_e (N m)');
subplot(3,2,[5 6]);
for k = 1:3
    plot(t, dP_all{k}/1e3, colors{k}); hold on;
end
hold off; grid on; xlim([0 300]);
xlabel('Time (s)'); ylabel('\Delta P_o (kW)');
legend(names, 'Location', 'northeast');
save_fig('FS_step_comparison', 16, 13);

%% Functions
function save_fig(name, width_cm, height_cm)
    fig = gcf;
    set(fig, 'Units', 'centimeters', 'Position', [2 2 width_cm height_cm]);
    drawnow;
    exportgraphics(fig, fullfile('figures', [name '.pdf']), 'ContentType', 'vector');
end

function wB = bandwidth(S, w)
    magS = squeeze(bode(S, w));
    wB = w(find(magS >= 1/sqrt(2), 1));
end

function pk = peak_gain(sys, w)
    sv = sigma(sys, w);
    pk = max(sv(1,:));
end

function ts = settling_time(t, y, band)
    idx = find(abs(y) > band, 1, 'last');
    ts = t(idx + 1);
end
