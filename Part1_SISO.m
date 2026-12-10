%% The basics
clear; close all; clc;
load('Assignment_Data_SC42145_2026.mat');   % load the model
set(groot, 'defaultAxesToolbarVisible', 'off');

s = tf('s'); %Defining tf

% Folder for the figures
if ~isfolder('figures')
    mkdir('figures');
end

% Figure settings so that its readable in the report
set(groot, 'defaultAxesFontSize', 10);
set(groot, 'defaultLineLineWidth', 1.2);
set(groot, 'defaultFigureColor', 'w');

% Beta to omega_r
G  = -tf(FWT(1,1)); %Thus negative feedback is achieved

% V to omega_r, the disturbance
Gd = tf(FWT(1,3));

G
zpk(G)

fprintf('DC gain of G  : %.4f (rad/s)/deg\n', dcgain(G));
fprintf('DC gain of Gd : %.4f (rad/s)/(m/s)\n\n', dcgain(Gd));

%% Open loop analysis
% Poles and zeros with natural frequency and damping
p = pole(G);
z = zero(G);

fprintf('Poles of G(s):\n');
for i = 1:numel(p)
    fprintf('  %9.4f %+9.4fj   wn = %.4f rad/s (%.4f Hz)   zeta = %7.4f\n', ...
        real(p(i)), imag(p(i)), abs(p(i)), abs(p(i))/(2*pi), -real(p(i))/abs(p(i)));
end
fprintf('Zeros of G(s):\n');
for i = 1:numel(z)
    fprintf('  %9.4f %+9.4fj   wn = %.4f rad/s (%.4f Hz)   zeta = %7.4f\n', ...
        real(z(i)), imag(z(i)), abs(z(i)), abs(z(i))/(2*pi), -real(z(i))/abs(z(i)));
end
disp(' ')

figure;
bode(G); grid on;
title('Bode diagram of G(s) = -G_{\beta\rightarrow\omega_r}(s)');
save_fig('Q1_bode_G', 16, 9);

figure;
subplot(1,2,1);
pzmap(G);
title('Pole-zero map of G(s)');
subplot(1,2,2);
pzmap(G);
xlim([-0.03 0.02]); ylim([0.15 0.25]); % zoom on the pair near 0.2 rad/s
title('Zoom near 0.2 rad/s');
save_fig('Q1_pzmap_G', 16, 6.5);

%% Limitations on the achievable bandwidth
z_rhp = z(real(z) > 0);
z_rhp = z_rhp(1);
fprintf('RHP zero: %.4f %+.4fj, |z| = %.4f rad/s\n', real(z_rhp), imag(z_rhp), abs(z_rhp));
fprintf('Distance from the RHP zero to the nearest pole: %.4f\n', min(abs(p - z_rhp)));

M = 2; % allowed peak S
A = 1e-4;  % allowed ss error
wB_test = linspace(0.001, 1, 10000);
wP_z    = abs((z_rhp/M + wB_test) ./ (z_rhp + wB_test*A));
wB_max  = max(wB_test(wP_z < 1));
fprintf('Bound from |wP(z)| < 1 (M = 2): %.3f rad/s\n', wB_max);

% P controller
[Gm_P, ~, Wcg_P] = margin(G);
fprintf('Proportional control: unstable for k > %.1f (at %.4f rad/s)\n\n', Gm_P, Wcg_P);

%% Controller design
% Initial structure: K = (Kp + Ki/s) * w_lp/(s + w_lp)
w_lp = 3;  

w = logspace(-4, 2, 50000);   
dt = 0.01;
t = 0:dt:600;                
band = 0.01;                  

% Selection rule for all sweeps: GM >= 2 and Ms <= 2 then choose the smallest ts

%% PI controller with low-pass filter
Kp_grid = 1:0.5:8;
Ki_grid = 0.1:0.05:1;
nKp = numel(Kp_grid);
nKi = numel(Ki_grid);

wB_grid  = zeros(nKp, nKi);
GM_grid  = zeros(nKp, nKi);
Ms_grid  = zeros(nKp, nKi);
ts_grid  = zeros(nKp, nKi);
ts9_grid = zeros(nKp, nKi);   

for i = 1:nKp
    for j = 1:nKi
        K_test = (Kp_grid(i) + Ki_grid(j)/s) * w_lp/(s + w_lp);
        S_test = feedback(1, G*K_test);
        y = step(minreal(S_test*Gd), t);
        wB_grid(i,j)  = bandwidth(S_test, w);
        GM_grid(i,j)  = margin(G*K_test);
        Ms_grid(i,j)  = norm(S_test, inf);
        ts_grid(i,j)  = settling_time(t, y, band);
        ts9_grid(i,j) = settling_time(t, y, 0.009);
    end
end
ok_grid = GM_grid >= 2 & Ms_grid <= 2;   % meets the selection rule

disp('PI grid: ts in s (x = violates GM >= 2 or Ms <= 2)')
fprintf('Ki \\ Kp');
fprintf('%7.1f', Kp_grid);
fprintf('\n');
for j = 1:nKi
    fprintf('%7.2f', Ki_grid(j));
    for i = 1:nKp
        if ok_grid(i,j)
            fprintf('%7.1f', ts_grid(i,j));
        else
            fprintf('%6.1fx', ts_grid(i,j));
        end
    end
    fprintf('\n');
end

% selected PI design
ts_allowed = ts_grid;
ts_allowed(~ok_grid) = Inf;
[ts_PI, k] = min(ts_allowed(:));
[i_PI, j_PI] = ind2sub(size(ts_allowed), k);
Kp_PI = Kp_grid(i_PI);
Ki_PI = Ki_grid(j_PI);
K_PI = (Kp_PI + Ki_PI/s) * w_lp/(s + w_lp);
fprintf('\nSelected PI: Kp = %.1f, Ki = %.2f, ts = %.1f s\n\n', Kp_PI, Ki_PI, ts_PI);

fprintf('Kp varied (Ki = %.2f):\n', Ki_PI);
for i = 1:nKp
    fprintf('Kp = %3.1f: wB = %.4f, GM = %.2f, Ms = %.2f, ts = %.1f s, ts(0.009) = %.1f s\n', ...
        Kp_grid(i), wB_grid(i,j_PI), GM_grid(i,j_PI), Ms_grid(i,j_PI), ts_grid(i,j_PI), ts9_grid(i,j_PI));
end
fprintf('Ki varied (Kp = %.1f):\n', Kp_PI);
for j = 1:nKi
    fprintf('Ki = %.2f: wB = %.4f, GM = %.2f, Ms = %.2f, ts = %.1f s, ts(0.009) = %.1f s\n', ...
        Ki_grid(j), wB_grid(i_PI,j), GM_grid(i_PI,j), Ms_grid(i_PI,j), ts_grid(i_PI,j), ts9_grid(i_PI,j));
end
 
% ts jumps between neighbour gains 
% Therefore ts is only called reliable if ts(0.009) - ts < 1 s therefore from now on only reliable ts values are used
ts_reliable = ts_allowed;
ts_reliable(ts9_grid - ts_grid >= 1) = Inf;
[ts_rel, k] = min(ts_reliable(:));
[i_rel, j_rel] = ind2sub(size(ts_reliable), k);
fprintf('\nSelected PI: ts(0.009) = %.1f s\n', ts9_grid(i_PI,j_PI));
fprintf('Best reliable PI: Kp = %.1f, Ki = %.2f, ts = %.1f s, ts(0.009) = %.1f s\n\n', ...
    Kp_grid(i_rel), Ki_grid(j_rel), ts_rel, ts9_grid(i_rel,j_rel));
% the selected PI is kept as the starting point, Kp is swept again in the PID tuning

%% Limitation of the PI design
% GM = 1/(|G(jw180)|*|K(jw180)|), so GM >= 2 means |K(jw180)| <= 1/(2*|G(jw180)|)
K_check = {K_PI, (Kp_PI + 1.0/s)*w_lp/(s + w_lp)};
names_check = {sprintf('PI, Ki = %.2f', Ki_PI), 'PI, Ki = 1.00'};
for i = 1:2
    [GM_i, ~, w180_i] = margin(G*K_check{i});
    G180_i = abs(freqresp(G, w180_i));
    fprintf('%s: w180 = %.4f rad/s, |G| = %.4f, |K| = %.2f, limit |K| <= %.2f, GM = %.2f\n', ...
        names_check{i}, w180_i, G180_i, abs(freqresp(K_check{i}, w180_i)), 1/(2*G180_i), GM_i);
end
disp(' ')

%% Adding D action and tuning of the PID controller
% K = (Kp + Ki/s + Kd*s/(Tf*s + 1)) * w_lp/(s + w_lp)
Tf = 0.1;   % D-filter pole at 10 rad/s, far above w180 and above w_lp

% three gains would need a much larger grid, so the gains are swept one at a time
Kp = Kp_PI;
Ki = 1.0;

% Kd sweep
fprintf('Kd sweep (Kp = %.1f, Ki = %.2f):\n', Kp, Ki);
for Kd_test = 0:5:30
    K_test = (Kp + Ki/s + Kd_test*s/(Tf*s + 1)) * w_lp/(s + w_lp);
    L_test = G*K_test;
    S_test = feedback(1, L_test);
    GM_test = margin(L_test);
    m_test = allmargin(L_test);
    y = step(minreal(S_test*Gd), t);
    b = step(minreal(K_test*S_test*Gd), t);    % pitch angle
    fprintf('Kd = %2.0f: wB = %.4f, GM = %.2f, Ms = %.2f, ts = %.1f s, ts(0.009) = %.1f s, cross-overs = %d, |K(j3.29)| = %.1f, |K(j100)| = %.2f, max pitch rate = %.2f deg/s\n', ...
        Kd_test, bandwidth(S_test, w), GM_test, norm(S_test, inf), settling_time(t, y, band), ...
        settling_time(t, y, 0.009), numel(m_test.PMFrequency), abs(freqresp(K_test, 3.29)), ...
        abs(freqresp(K_test, 100)), max(abs(diff(b)))/dt);
end
disp(' ')
Kd = 15;    % smallest reliable ts

% Ki sweep with the new Kd
fprintf('Ki sweep (Kp = %.1f, Kd = %.0f):\n', Kp, Kd);
for Ki_test = 0.5:0.25:1.5
    K_test = (Kp + Ki_test/s + Kd*s/(Tf*s + 1)) * w_lp/(s + w_lp);
    L_test = G*K_test;
    S_test = feedback(1, L_test);
    GM_test = margin(L_test);
    p_cl = pole(S_test);
    p_cl = p_cl(abs(imag(p_cl)) < 0.15);
    [~, i_slow] = min(abs(real(p_cl)));
    tau_cl = 1/abs(real(p_cl(i_slow)));
    zeta_cl = -real(p_cl(i_slow))/abs(p_cl(i_slow));
    y = step(minreal(S_test*Gd), t);
    fprintf('Ki = %.2f: wB = %.4f, GM = %.2f, Ms = %.2f, tau_cl = %.1f s, zeta = %.2f, ts = %.1f s, ts(0.009) = %.1f s\n', ...
        Ki_test, bandwidth(S_test, w), GM_test, norm(S_test, inf), tau_cl, zeta_cl, ...
        settling_time(t, y, band), settling_time(t, y, 0.009));
end
disp(' ')
Ki = 1.0;   % still the smallest reliable ts therefore Ki does not change

% Kp sweep with the new Kd and same Kp values as in the PI 
fprintf('Kp sweep (Ki = %.2f, Kd = %.0f):\n', Ki, Kd);
for Kp_test = Kp_grid
    K_test = (Kp_test + Ki/s + Kd*s/(Tf*s + 1)) * w_lp/(s + w_lp);
    L_test = G*K_test;
    S_test = feedback(1, L_test);
    [GM_test, ~, w180_test] = margin(L_test);
    y = step(minreal(S_test*Gd), t);
    fprintf('Kp = %3.1f: w180 = %.4f, wB = %.4f, GM = %.2f, Ms = %.2f, ts = %.1f s, ts(0.009) = %.1f s\n', ...
        Kp_test, w180_test, bandwidth(S_test, w), GM_test, norm(S_test, inf), ...
        settling_time(t, y, band), settling_time(t, y, 0.009));
end
disp(' ')
Kp = 5.5;   % the smallest reliable ts, Kp does not change


%% Final controller
K = (Kp + Ki/s + Kd*s/(Tf*s + 1)) * w_lp/(s + w_lp);
[GM_K, ~, w180] = margin(G*K);
G180 = abs(freqresp(G, w180));
fprintf('PID (final): w180 = %.4f rad/s, |G| = %.4f, |K| = %.2f, limit |K| <= %.2f, GM = %.2f\n', ...
    w180, G180, abs(freqresp(K, w180)), 1/(2*G180), GM_K);
fprintf('At w180: Kp = %.2f, Ki/w180 = %.2f, Kd*w180 = %.2f\n', Kp, Ki/w180, Kd*w180);
fprintf('Estimate |K(jw180)| = %.2f with the D term, %.2f without it\n\n', ...
    sqrt(Kp^2 + (Kd*w180 - Ki/w180)^2), sqrt(Kp^2 + (Ki/w180)^2));

%% Check of filter settings
disp('w_lp check (Tf = 0.1):')
for w_lp_test = [1 2 3 5 10]
    K_test = (Kp + Ki/s + Kd*s/(Tf*s + 1)) * w_lp_test/(s + w_lp_test);
    S_test = feedback(1, G*K_test);
    m_test = allmargin(G*K_test);
    y = step(minreal(S_test*Gd), t);
    b = step(minreal(K_test*S_test*Gd), t);
    fprintf('w_lp = %2.0f: GM = %.2f, Ms = %.2f, ts = %.1f s, ts(0.009) = %.1f s, cross-overs = %d, max pitch rate = %.2f deg/s\n', ...
        w_lp_test, margin(G*K_test), norm(S_test, inf), settling_time(t, y, band), ...
        settling_time(t, y, 0.009), numel(m_test.PMFrequency), max(abs(diff(b)))/dt);
end
disp('Tf check (w_lp = 3), 1/Tf = 20, 10, 5, 3 and 2 rad/s:')
for Tf_test = [0.05 0.1 0.2 0.33 0.5]
    K_test = (Kp + Ki/s + Kd*s/(Tf_test*s + 1)) * w_lp/(s + w_lp);
    S_test = feedback(1, G*K_test);
    m_test = allmargin(G*K_test);
    y = step(minreal(S_test*Gd), t);
    b = step(minreal(K_test*S_test*Gd), t);
    fprintf('Tf = %.2f: GM = %.2f, Ms = %.2f, ts = %.1f s, ts(0.009) = %.1f s, cross-overs = %d, max pitch rate = %.2f deg/s\n', ...
        Tf_test, margin(G*K_test), norm(S_test, inf), settling_time(t, y, band), ...
        settling_time(t, y, 0.009), numel(m_test.PMFrequency), max(abs(diff(b)))/dt);
end
disp(' ')

%% Final controller compared with the PI design and with the PID without low-pass
K_pid = Kp + Ki/s + Kd*s/(Tf*s + 1); % final gains without low-pass

K_list = {K_PI, K_pid, K};
names = {'PI+LP (first design)', 'PID without low-pass', 'PID+LP (final)'};

for i = 1:3
    Kc = K_list{i};
    Sc = feedback(1, G*Kc);
    m = allmargin(G*Kc);                 
    y = step(minreal(Sc*Gd), t);       
    b = step(minreal(Kc*Sc*Gd), t);      
    fprintf('%s: GM = %.2f, Ms = %.2f, wB = %.4f, ts = %.1f s, cross-overs = %d, |K(j100)| = %.2f, max pitch rate = %.2f deg/s\n', ...
        names{i}, margin(G*Kc), norm(Sc, inf), bandwidth(Sc, w), settling_time(t, y, band), ...
        numel(m.PMFrequency), abs(freqresp(Kc, 100)), max(abs(diff(b)))/dt);
end
disp(' ')

%% Final design: frequency domain analysis
L = G*K;
S = feedback(1, L);
T = feedback(L, 1);

disp('Final controller:')
K
fprintf('Kp = %.2f, Ki = %.2f, Kd = %.1f, Tf = %.2f s, w_lp = %.1f rad/s\n\n', Kp, Ki, Kd, Tf, w_lp);

m = allmargin(L);
for k = 1:length(m.PMFrequency)
    fprintf('Cross-over %d: wc = %.4f rad/s, PM = %.1f deg\n', k, m.PMFrequency(k), m.PhaseMargin(k));
end
[Gm, ~, Wcg] = margin(L);
fprintf('GM = %.2f (%.1f dB) at %.4f rad/s\n', Gm, 20*log10(Gm), Wcg);

[Ms, wMs] = norm(S, inf);
Mt = norm(T, inf);
fprintf('Ms = %.2f at %.4f rad/s -> guaranteed GM >= %.2f and PM >= %.1f deg\n', ...
    Ms, wMs, Ms/(Ms-1), 2*asin(1/(2*Ms))*180/pi);
fprintf('Mt = %.2f\n', Mt);

[magT, ~] = bode(T, w);
magT = squeeze(magT);
wB = bandwidth(S, w);
wBT = w(find(magT >= 1/sqrt(2), 1, 'last'));
fprintf('wB = %.4f rad/s, wBT = %.4f rad/s\n', wB, wBT);
fprintf('|S| at 0.001 rad/s = %.4f (integral action, S(0) = 0)\n', abs(freqresp(S, 1e-3)));
fprintf('|S| at 0.2 rad/s = %.2f (RHP zeros: S(z) = 1)\n\n', abs(freqresp(S, 0.2)));
fprintf('Poles of L in the RHP: %d\n', sum(real(pole(L)) > 0));
disp('Closed-loop poles:')
damp(S)

figure;
margin(L); grid on;
save_fig('Final_margin_L', 16, 9);

figure;
bodemag(S, T, {1e-3, 1e2}); grid on; hold on;
semilogx([1e-3 1e2], [-3 -3], 'k--');
hold off;
legend('S', 'T', '-3 dB', 'Location', 'southwest');
title('S and T of the final design');
save_fig('Final_S_T', 16, 8);

figure;
nyquist(L); grid on; hold on;
th = linspace(0, 2*pi, 200);
plot(-1 + cos(th)/Ms, sin(th)/Ms, 'g--');  
plot(-1/Gm, 0, 'ko');                     
hold off;
axis([-2 2 -2 2]); 
title('Nyquist plot of L');
save_fig('Final_nyquist_L', 10, 9);

%% Q3 Time-domain simulation: unit step in the wind speed V
% feedback from output 1 to input 1
% -K since G was multiplied by -1
P_cl = feedback(FWT(:, [1 3]), -K, 1, 1);   
T_dist = minreal(P_cl(1,2));   % 
T_beta = K*T_dist;             %

y_check = step(minreal(S*Gd), t);
fprintf('Check: max difference between S*Gd and T_dist = %.2e\n', max(abs(y_check - step(T_dist, t))));

y_ol = step(Gd, t); % without control
y_cl = step(T_dist, t); % with control
beta = step(T_beta, t);

ts = settling_time(t, y_cl, band);
[ypk, ipk] = max(abs(y_cl));

disp('Unit step in V (1 m/s):')
fprintf('Without control: omega_r at the end = %.4f rad/s\n', y_ol(end));
fprintf('With control: peak = %.4f rad/s at t = %.1f s\n', ypk, t(ipk));
fprintf('With control: ts = %.1f s, omega_r at the end = %.5f rad/s\n', ts, y_cl(end));
fprintf('With a +-0.009 rad/s band: ts = %.1f s\n', settling_time(t, y_cl, 0.009));
fprintf('Max |omega_r| after 40 s = %.4f rad/s (slow oscillation at 0.2 rad/s)\n', max(abs(y_cl(t > 40))));
fprintf('Pitch angle: peak = %.3f deg, at the end = %.3f deg (Gd(0)/G(0) = %.3f deg)\n', ...
    max(beta), beta(end), dcgain(Gd)/dcgain(G));
fprintf('Max pitch rate = %.2f deg/s\n', max(abs(diff(beta)))/dt);

disp('Zeros of Gd:')
disp(zero(Gd))

figure;
subplot(2,1,1);
plot(t, y_ol, t, y_cl); hold on;
yline(band, 'k--');
yline(-band, 'k--');
xline(ts, 'k:');
hold off; grid on; xlim([0 300]);
ylabel('\omega_r (rad/s)');
legend('Without control', 'With control', '\pm 0.01 rad/s', 'Location', 'east');
title(['Unit step in wind speed (t_s = ' num2str(ts) ' s)']);
subplot(2,1,2);
plot(t, beta); grid on; xlim([0 300]);
xlabel('Time (s)'); ylabel('\beta (deg)');
title('Blade pitch angle');
save_fig('Q3_step_final', 8, 7.5);

% zoom on the settling band
figure;
plot(t, y_cl); hold on;
yline(band, 'k--');
yline(-band, 'k--');
xline(ts, 'k:');
hold off; grid on; xlim([0 400]); ylim([-0.03 0.05]);
xlabel('Time (s)'); ylabel('\omega_r (rad/s)');
title('\omega_r near the settling band');
save_fig('Q3_step_final_zoom', 8, 7.5);

% simulation with the given simWind
figure;
simWind(FWT, K, 'step');
save_fig('Q3_simWind_step', 16, 12);

%% Transfer from wind speed to the outputs with and without control

Gd_z = tf(FWT(2,3));     
T_z = minreal(P_cl(2,2)); 

fprintf('\nDC gain V -> omega_r: without control %.4f, with control %.4f\n', dcgain(Gd), dcgain(T_dist));
fprintf('DC gain V -> z: without control %.4f, with control %.4f\n', dcgain(Gd_z), dcgain(T_z));
fprintf('DC gain beta -> z = %.4f m/deg (more pitch, less thrust)\n', dcgain(tf(FWT(2,1))));


for w_test = [0.01 0.3 1 2]
    fprintf('|S| at %.2f rad/s = %.3f\n', w_test, abs(freqresp(S, w_test)));
end

[magS, ~] = bode(S, w);
magS = squeeze(magS);
i1 = find(magS > 1, 1);
i2 = i1 - 1 + find(magS(i1:end) <= 1, 1);
fprintf('|S| > 1 between %.3f and %.3f rad/s\n', w(i1), w(i2));

[pk, wpk] = getPeakGain(T_dist);
fprintf('Peak of |S*Gd| = %.3f at %.3f rad/s\n', pk, wpk);
[pk_ol, wpk_ol] = getPeakGain(Gd_z);
[pk_cl, wpk_cl] = getPeakGain(T_z);
fprintf('Peak V -> z: without control %.2f at %.3f rad/s, with control %.2f at %.3f rad/s\n\n', ...
    pk_ol, wpk_ol, pk_cl, wpk_cl);

figure;
bodemag(Gd, T_dist, {1e-3, 1e2}); grid on;
legend('Without control (G_d)', 'With control (S G_d)', 'Location', 'southwest');
title('Wind speed V \rightarrow generator speed \omega_r');
save_fig('Q4_bodemag_V_to_omega', 8, 6.5);

figure;
bodemag(Gd_z, T_z, {1e-3, 1e2}); grid on;
legend('Without control', 'With control', 'Location', 'southwest');
title('Wind speed V \rightarrow tower top displacement z');
save_fig('Q4_bodemag_V_to_z', 8, 6.5);

z_ol = step(Gd_z, t);
z_cl = step(T_z, t);
fprintf('z step: without control max %.3f m, end %.3f m; with control max %.3f m, min %.3f m\n', ...
    max(z_ol), z_ol(end), max(z_cl), min(z_cl));
figure;
plot(t, z_ol, t, z_cl); grid on; xlim([0 400]);
xlabel('Time (s)'); ylabel('z (m)');
legend('Without control', 'With control', 'Location', 'east');
title('Unit step in wind speed: tower top displacement z');
save_fig('Q4_step_z', 8, 6);

%% Functions
function save_fig(name, width_cm, height_cm)
%saving figures in pdf to be used in the report and look proper
    set(gcf, 'Units', 'centimeters', 'Position', [2 2 width_cm height_cm]);
    exportgraphics(gcf, fullfile('figures', [name '.pdf']), 'ContentType', 'vector');
end

function wB = bandwidth(S, w)
    magS = squeeze(bode(S, w));
    wB = w(find(magS >= 1/sqrt(2), 1));
end

function ts = settling_time(t, y, band)
    idx = find(abs(y) > band, 1, 'last');  
    ts = t(idx + 1);
end
