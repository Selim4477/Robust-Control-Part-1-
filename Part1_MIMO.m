%% The basics
clear; close all; clc;
load('Assignment_Data_SC42145_2026.mat'); 
set(groot, 'defaultAxesToolbarVisible', 'off');

s = tf('s'); 

% Folder for the figures
if ~isfolder('figures')
    mkdir('figures');
end

% Figure settings so that its readable in the report
set(groot, 'defaultAxesFontSize', 10);
set(groot, 'defaultLineLineWidth', 1.2);
set(groot, 'defaultFigureColor', 'w');

G = FWT(:, 1:2);

%% Relative gain array at w = 0 and w = 0.3*2*pi rad/s
w_RGA = [0, 0.3*2*pi];
for k = 1:numel(w_RGA)
    Gw = evalfr(G, 1j*w_RGA(k));    
    RGA = Gw .* inv(Gw).';          
    fprintf('RGA at w = %.3f rad/s (rows: omega_r, z; columns: beta, tau_e):\n', w_RGA(k));
    disp(RGA)
end

%% MIMO poles and zeros
p = pole(G); 
z = tzero(G); 

fprintf('Poles of G:\n');
for i = 1:numel(p)
    fprintf('  %8.4f %+8.4fj   wn = %.4f rad/s, zeta = %.4f\n', ...
        real(p(i)), imag(p(i)), abs(p(i)), -real(p(i))/abs(p(i)));
end
fprintf('Transmission zeros of G:\n');
for i = 1:numel(z)
    fprintf('  %8.4f %+8.4fj   wn = %.4f rad/s, zeta = %.4f\n', ...
        real(z(i)), imag(z(i)), abs(z(i)), -real(z(i))/abs(z(i)));
end

% gain in the strongest and the weakest input directions
w_G = logspace(-3, 2, 5000);
Gw_all = freqresp(G, w_G);
sv_G = zeros(2, numel(w_G));
for k = 1:numel(w_G)
    sv_G(:,k) = svd(Gw_all(:,:,k));
end
cond_G = sv_G(1,:) ./ sv_G(2,:);
[cond_max, i_max] = max(cond_G);
[U0, S0, V0] = svd(dcgain(G));
fprintf('\nAt DC: largest singular value = %.3f, smallest = %.4f, condition number = %.1f\n', ...
    S0(1,1), S0(2,2), S0(1,1)/S0(2,2));
fprintf('Input direction of the smallest singular value at DC: [%.3f; %.3f] ([beta; tau_e])\n', ...
    abs(V0(1,2)), abs(V0(2,2)));
fprintf('Largest condition number = %.0f at %.3f rad/s\n\n', cond_max, w_G(i_max));

figure;
subplot(1,2,1);
loglog(w_G, sv_G(1,:), w_G, sv_G(2,:)); grid on;
xlabel('Frequency (rad/s)'); ylabel('Singular value');
legend('\sigma_{max}(G)', '\sigma_{min}(G)', 'Location', 'southwest');
title('Singular values of G');
subplot(1,2,2);
loglog(w_G, cond_G); grid on;
xlabel('Frequency (rad/s)'); ylabel('\gamma(G)');
title('Condition number of G');
save_fig('MIMO_sv_cond_G', 16, 6.5);

%% Performance weight Wp11
M = 2.6; % H_inf of S
A_wp = 1e-4; %attenuation of low-frequency disturbances
wB = 0.3*2*pi; % cut-off frequency of 0.3 Hz in rad/s
Wp11 = (s/M + wB)/(s + wB*A_wp);
Wp11

w_test = logspace(-5, 3, 50000);
magWp = squeeze(bode(Wp11, w_test));
fprintf('|Wp11| at DC = %.0f, at wB = %.3f, at high frequency = %.3f\n', ...
    dcgain(Wp11), abs(evalfr(Wp11, 1j*wB)), 1/M);
fprintf('The bound 1/|Wp11| crosses 1 at %.3f rad/s\n\n', w_test(find(magWp <= 1, 1)));

%% Weights of Table 2 and the generalized plant
Wp = blkdiag(Wp11, 0.1);
Wu22 = (6e-3*s^2 + 7e-4*s + 5e-5)/(s^2 + 14e-4*s + 1e-6);
Wu = blkdiag(0.01, Wu22);

% generalized plant 
% w = disturbance at the plant output where v = w + y goes to the controller (u = K*v = positive feedback)
% z1 = Wp*v and z2 = Wu*u
G.InputName  = 'u';
G.OutputName = 'y';
Wp.InputName  = 'v';
Wp.OutputName = 'z1';
Wu.InputName  = 'u';
Wu.OutputName = 'z2';
Sum = sumblk('v = w + y', 2);
P = connect(G, Wp, Wu, Sum, {'w', 'u'}, {'z1', 'z2', 'v'});
n_P = size(P.A, 1);
P = minreal(P);
fprintf('States of P: %d, after minreal: %d (G: 5, Wp11: 1, Wu22: 2)\n\n', n_P, size(P.A, 1));

%% Interpretation of the weights
w_plot = logspace(-5, 2, 2000);
magWp11 = squeeze(bode(Wp11, w_plot));
magWu22 = squeeze(bode(Wu22, w_plot));
figure;
subplot(1,2,1);
semilogx(w_plot, -20*log10(magWp11), w_plot, -20*log10(0.1)*ones(size(w_plot))); grid on;
ylim([-90 30]); xticks(10.^(-4:2:2));
xlabel('Frequency (rad/s)'); ylabel('Magnitude (dB)');
legend('1/|W_{p11}|', '1/|W_{p22}|', 'Location', 'southeast');
title('Bound on S');
subplot(1,2,2);
semilogx(w_plot, -20*log10(0.01)*ones(size(w_plot)), w_plot, -20*log10(magWu22)); grid on;
ylim([-40 60]); xticks(10.^(-4:2:2));
xlabel('Frequency (rad/s)'); ylabel('Magnitude (dB)');
legend('1/|W_{u11}|', '1/|W_{u22}|', 'Location', 'southeast');
title('Bound on KS');
save_fig('MIMO_weights', 16, 6.5);

p_wu = pole(Wu22);
z_wu = zero(Wu22);
fprintf('Wu22 poles: wn = %.4f rad/s, zeta = %.2f\n', abs(p_wu(1)), -real(p_wu(1))/abs(p_wu(1)));
fprintf('Wu22 zeros: wn = %.4f rad/s, zeta = %.2f\n', abs(z_wu(1)), -real(z_wu(1))/abs(z_wu(1)));
fprintf('|Wu22| at DC = %.1f, at 0.2 rad/s = %.4f, at high frequency = %.4f\n\n', ...
    dcgain(Wu22), abs(evalfr(Wu22, 0.2j)), 6e-3);

%% Mixed-sensitivity controller
[K, CL, gamma] = hinfsyn(P, 2, 2);   
fprintf('gamma = %.4f, ||N||_inf = %.4f\n', gamma, norm(CL, inf));
fprintf('States of K: %d, states of P: %d\n', size(K.A, 1), size(P.A, 1));

pK = pole(K);
n_RHP = sum(real(pK) > 0);
fprintf('Unstable poles of K: %d\n', n_RHP);
disp(pK(real(pK) > 0))

fprintf('Largest gain of K from omega_r: %.3g, from z: %.3g\n\n', ...
    getPeakGain(K(:,1)), getPeakGain(K(:,2)));

% K only uses omega_r, so the loop only sees the omega_r row of G (beta and tau_e to omega_r)
z_11 = zero(G(1,1));
z_12 = zero(G(1,2));
fprintf('Zeros of G11 (beta -> omega_r):\n');
fprintf('  %8.4f %+8.4fj\n', [real(z_11) imag(z_11)].');
fprintf('Zeros of G12 (tau_e -> omega_r):\n');
fprintf('  %8.4f %+8.4fj\n', [real(z_12) imag(z_12)].');
fprintf('Zeros of the row [G11 G12]: %d\n\n', numel(tzero(G(1,:))));

L = -G*K;
S = feedback(eye(2), L);     
T = feedback(L, eye(2));     


CL_mimo = feedback(FWT, K, [1 2], [1 2], +1);   
p_cl = pole(CL_mimo);
fprintf('Closed loop (generalized plant) stable: %d\n', isstable(CL));
fprintf('Largest real part of the closed-loop poles: %.4f\n', max(real(p_cl)));

w_K = max(abs(pK(real(pK) > 0)));
w = unique([logspace(-6, 3, 50000), linspace(0.9*w_K, 1.1*w_K, 20000)]);
Lw = freqresp(L, w);
detIL = zeros(size(w));
for k = 1:numel(w)
    detIL(k) = det(eye(2) + Lw(:,:,k));
end
phase = unwrap(angle(detIL));
n_enc = (phase(end) - phase(1))/pi;   
fprintf('Counter-clockwise encirclements of the origin by det(I+L): %.2f, RHP poles of L: %d\n', ...
    n_enc, sum(real(pole(L)) > 0));
fprintf('Smallest |det(I+L)| = %.3f\n\n', min(abs(detIL)));

r_zoom = 1.2*max(abs(detIL(w > 1)));
figure;
subplot(1,2,1);
plot(real(detIL), imag(detIL), 'b', real(detIL), -imag(detIL), 'b--'); hold on;
plot(0, 0, 'r+', 'MarkerSize', 10);
hold off; grid on; axis equal;
xlabel('Re'); ylabel('Im');
title('det(I + L(j\omega))');
subplot(1,2,2);
plot(real(detIL), imag(detIL), 'b', real(detIL), -imag(detIL), 'b--'); hold on;
plot(0, 0, 'r+', 'MarkerSize', 10);
hold off; grid on; axis equal;
axis([-r_zoom r_zoom -r_zoom r_zoom]);
xlabel('Re'); ylabel('Im');
title('Zoom near the origin');
legend('\omega > 0', '\omega < 0', 'Origin', 'Location', 'northeast');
save_fig('MIMO_gen_nyquist', 16, 8);

% achieved performance
fprintf('omega_r channel: |S11| at 0.01 rad/s = %.4f, bandwidth of S11 = %.3f rad/s, peak |S11| = %.2f\n', ...
    abs(evalfr(S(1,1), 0.01j)), bandwidth(S(1,1), w_test), getPeakGain(S(1,1)));
fprintf('z channel: |S22| at 0.01 rad/s = %.3f, peak |S22| = %.2f, peak |S21| = %.2f\n', ...
    abs(evalfr(S(2,2), 0.01j)), getPeakGain(S(2,2)), getPeakGain(S(2,1)));
sv_S = sigma(S, w_test);
[pk_S, w_pk_S] = getPeakGain(S);
[pk_T, w_pk_T] = getPeakGain(T);
fprintf('Smallest value of the largest singular value of S: %.3f\n', min(sv_S(1,:)));
fprintf('Peak sigma(S) = %.2f at %.3f rad/s, peak sigma(T) = %.2f at %.3f rad/s\n', ...
    pk_S, w_pk_S, pk_T, w_pk_T);

% weighted requirements element by element 
KS = K*S;
fprintf('Peak |Wp11*S11| = %.3f, |Wu11*(KS)11| = %.3f, |Wu22*(KS)21| = %.3f (gamma = %.3f)\n\n', ...
    getPeakGain(Wp11*S(1,1)), getPeakGain(0.01*KS(1,1)), getPeakGain(Wu22*KS(2,1)), gamma);

% singular values of S and T 
w_plot = logspace(-4, 2, 2000);
svS_plot = sigma(S, w_plot);
svT_plot = sigma(T, w_plot);
figure;
semilogx(w_plot, 20*log10(svS_plot(1,:)), 'b', w_plot, 20*log10(svS_plot(2,:)), 'b--', ...
    w_plot, 20*log10(svT_plot(1,:)), 'r'); grid on;
ylim([-100 20]);
xlabel('Frequency (rad/s)'); ylabel('Singular value (dB)');
legend('\sigma_{max}(S)', '\sigma_{min}(S)', '\sigma_{max}(T)', 'Location', 'southwest');
title('Singular values of S and T');
save_fig('MIMO_sigma_S_T', 8, 7.5);

% closed-loop poles compared with the poles of the plant
disp('Closed-loop poles near the plant poles at 0.2 and 3.29 rad/s:')
disp(p_cl((abs(imag(p_cl)) > 0.15 & abs(imag(p_cl)) < 0.25) | (abs(imag(p_cl)) > 3 & abs(imag(p_cl)) < 3.6)))

%% Time-domain simulation: unit step in the wind speed SISO and MIMO controller
dt = 0.01;
t = 0:dt:600;
band = 0.01;

% SISO controller from part 1
K_siso = (5.5 + 1.0/s + 15*s/(0.1*s + 1)) * 3/(s + 3);
CL_siso = feedback(FWT(:, [1 3]), -K_siso, 1, 1);      
y_siso = step(minreal(CL_siso(:, 2)), t);              
beta_siso = step(minreal(K_siso*CL_siso(1, 2)), t);

% MIMO controller
y_mimo = step(minreal(CL_mimo(:, 3)), t);             
u_mimo = step(minreal(K*CL_mimo(:, 3)), t);           

% without control
y_ol = step(FWT(:, 3), t);

ts_siso = settling_time(t, y_siso(:,1), band);
ts_mimo = settling_time(t, y_mimo(:,1), band);
[pk_siso, i_siso] = max(abs(y_siso(:,1)));
[pk_mimo, i_mimo] = max(abs(y_mimo(:,1)));

fprintf('SISO: peak omega_r = %.3f rad/s at %.1f s, ts = %.1f s, ts(0.009) = %.1f s, max pitch rate = %.2f deg/s\n', ...
    pk_siso, t(i_siso), ts_siso, ...
    settling_time(t, y_siso(:,1), 0.009), max(abs(diff(beta_siso)))/dt);
fprintf('MIMO: peak omega_r = %.3f rad/s at %.1f s, ts = %.1f s, ts(0.009) = %.1f s, max pitch rate = %.2f deg/s\n', ...
    pk_mimo, t(i_mimo), ts_mimo, ...
    settling_time(t, y_mimo(:,1), 0.009), max(abs(diff(u_mimo(:,1))))/dt);
fprintf('Max |omega_r| after 40 s: SISO %.4f, MIMO %.4f rad/s\n', ...
    max(abs(y_siso(t > 40, 1))), max(abs(y_mimo(t > 40, 1))));
fprintf('Pitch: SISO peak %.2f, end %.2f deg; MIMO peak %.2f, end %.2f deg\n', ...
    max(beta_siso), beta_siso(end), max(u_mimo(:,1)), u_mimo(end, 1));
fprintf('MIMO tau_e: max %.2f, min %.2f, at the end %.4f N m\n', max(u_mimo(:,2)), min(u_mimo(:,2)), u_mimo(end, 2));
fprintf('Steady state (DC gain) of V -> tau_e = %.4f N m, V -> omega_r = %.2e rad/s\n', ...
    dcgain(minreal(K(2,:)*CL_mimo(:, 3))), dcgain(minreal(CL_mimo(1, 3))));
fprintf('z: without control max %.3f m; SISO max %.3f, min %.3f m; MIMO max %.3f, min %.3f m; end %.3f m\n', ...
    max(y_ol(:,2)), max(y_siso(:,2)), min(y_siso(:,2)), max(y_mimo(:,2)), min(y_mimo(:,2)), y_mimo(end, 2));

% power deviation, linearized around the operating point 
dP_siso = 1e4*y_siso(:,1);                 
dP_mimo = 180*u_mimo(:,2) + 1e4*y_mimo(:,1);
fprintf('Power deviation: SISO peak %.0f W, after 40 s %.0f W; MIMO peak %.0f W, after 40 s %.0f W\n', ...
    max(abs(dP_siso)), max(abs(dP_siso(t > 40))), max(abs(dP_mimo)), max(abs(dP_mimo(t > 40))));
fprintf('MIMO: peak of the torque part %.0f W, of the speed part %.0f W\n', ...
    max(abs(180*u_mimo(:,2))), max(abs(1e4*y_mimo(:,1))));
fprintf('Time after which |dP| stays below 100 W: SISO %.1f s, MIMO %.1f s\n\n', ...
    settling_time(t, dP_siso, 100), settling_time(t, dP_mimo, 100));

figure;
subplot(3,2,1);
plot(t, y_ol(:,1), 'k:', t, y_siso(:,1), 'b', t, y_mimo(:,1), 'r'); hold on;
yline(band, 'k--');
yline(-band, 'k--');
hold off; grid on; xlim([0 100]);
ylabel('\omega_r (rad/s)');
legend('No control', 'SISO', 'MIMO', 'Location', 'northeast');
subplot(3,2,2);
plot(t, beta_siso, 'b', t, u_mimo(:,1), 'r'); grid on; xlim([0 100]);
ylabel('\beta (deg)');
legend('SISO', 'MIMO', 'Location', 'southeast');
subplot(3,2,3);
plot(t, y_ol(:,2), 'k:', t, y_siso(:,2), 'b', t, y_mimo(:,2), 'r'); grid on; xlim([0 100]);
ylabel('z (m)');
legend('No control', 'SISO', 'MIMO', 'Location', 'northeast');
subplot(3,2,4);
plot(t, u_mimo(:,2), 'r'); grid on; xlim([0 100]);
ylabel('\tau_e (N m)');
legend('MIMO', 'Location', 'northeast');
subplot(3,2,[5 6]);
plot(t, dP_siso/1e3, 'b', t, dP_mimo/1e3, 'r'); grid on; xlim([0 300]);
xlabel('Time (s)'); ylabel('\Delta P_o (kW)');
legend('SISO', 'MIMO', 'Location', 'northeast');
save_fig('MIMO_step_siso_mimo', 16, 13);

% the same simulation with the given function simWind
figure;
simWind(FWT, K, 'step');
save_fig('MIMO_simWind_step', 16, 12);

%% Functions
function save_fig(name, width_cm, height_cm)
    fig = gcf;
    set(fig, 'Units', 'centimeters', 'Position', [2 2 width_cm height_cm]);
    drawnow;   % let MATLAB finish drawing the figure before it is saved
    exportgraphics(fig, fullfile('figures', [name '.pdf']), 'ContentType', 'vector');
end

function wB = bandwidth(S, w)
    magS = squeeze(bode(S, w));
    wB = w(find(magS >= 1/sqrt(2), 1));
end

function ts = settling_time(t, y, band)
    idx = find(abs(y) > band, 1, 'last');  
    ts = t(idx + 1);
end
