function check_bound_area()
%CHECK_BOUND_AREA  Replication of two results of the manuscript:
%  (1) exact polarization bound under a common periodic addition h: PM  L_N^2 <= eta^2 |a-b|^2, AM  L_T^2 <= eta^2 |a-b|^2
%      with eta = |h| / A (PM) or |h| / min(A,B) (AM): random search for violations and the worst ratio;
%  (2) growth from the oriented area between successive chords: b(t) = D(t) ^ D(t+T) scales as det(M) = |mu|^2 per period;
%      replication on e3c_e4x_wV_0250.mat (growing voltage-loop oscillation) with our block-wise clock and with a fixed
%      20 ms period: sigma from log(area^(1/4)) vs log(rms chord) per period, residuals, trace/det -> mu -> f_m, recurrence
%      residual; sanity on the sustained weak-grid record (det ~ 1) and on a noisy synthetic growing mode (50 dB).
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, '..', 'experiments', 'e2')); opt = e2_opts(); fs = 1e4;
wd = fullfile(here, '..', 'records'); Cab = sqrt(2/3)*[1 -1/2 -1/2; 0 sqrt(3)/2 -sqrt(3)/2];
N = 2*round(6/(opt.f_band/fs)); b = fir1(N, opt.f_band*2/fs); gd = N/2;
% ---------------- (1) bound ----------------
rng(1); worstPM = 0; worstAM = 0; nviol = 0;
for eta = [0.1 0.2 0.3 0.6]
  for k = 1:200000
    A = 0.2 + 2*rand; th = 2*pi*rand; e1 = [cos(th) sin(th)]; th2 = 2*pi*rand; e2 = [cos(th2) sin(th2)];
    H = eta*A*rand; ph = 2*pi*rand; h = H*[cos(ph) sin(ph)];
    a = A*e1 + h; bb = A*e2 + h; LN2 = (norm(a) - norm(bb))^2; ch2 = norm(a - bb)^2;
    if ch2 > 1e-12, r = LN2/ch2; worstPM = max(worstPM, r/eta^2); if r > eta^2*(1 + 1e-9), nviol = nviol + 1; end, end
    B = 0.2 + 2*rand; H = eta*min(A, B)*rand; h = H*[cos(ph) sin(ph)]; a = A*e1 + h; bb = B*e1 + h;
    LT2 = 2*(norm(a)*norm(bb) - dot(a, bb)); ch2 = norm(a - bb)^2;
    if ch2 > 1e-12, r = LT2/ch2; worstAM = max(worstAM, r/eta^2); if r > eta^2*(1 + 1e-9), nviol = nviol + 1; end, end
  end
end
fprintf('(1) bound: 1.6 million random pairs, violations %d; worst (L_N^2/|a-b|^2)/eta^2 PM = %.4f, worst (L_T^2/|a-b|^2)/eta^2 AM = %.4f (both must stay <= 1)\n', nviol, worstPM, worstAM);
% ---------------- (2) area growth on the record ----------------
S = load(fullfile(wd, 'e3c_e4x_wV_0250.mat')); t = S.t(:); IG = S.IG; if size(IG, 2) ~= 3, IG = IG.'; end
ab = (Cab*IG.').'; z = ab(:, 1) + 1i*ab(:, 2); zf = filter(b, 1, z); zf = zf(N+1:end); tf = t(gd+1:end-gd);
[Tl, ~, ~] = e2_localperiod(zf, tf, opt.blk, opt.f_range, opt.clock_tol);
for mode = {'block-wise clock', 'fixed 20 ms'}
  if strcmp(mode{1}, 'fixed 20 ms'), T = 0.02*ones(size(tf)); else, T = Tl; end
  zp = interp1(tf, zf, tf - T, 'spline', NaN); D = zf - zp;                   % chord at every phase
  D1 = interp1(tf, D, tf + T, 'spline', NaN); D2 = interp1(tf, D, tf + 2*T, 'spline', NaN);
  barea = imag(conj(D).*D1); carea = imag(conj(D).*D2);                       % D ^ D(+T), D ^ D(+2T)
  edges = 0.6:0.02:5.8; tc = edges(1:end-1) + 0.01; Rn = nan(size(tc)); Nn = Rn;
  for k = 1:numel(tc), m = tf >= edges(k) & tf < edges(k+1) & ~isnan(barea); Rn(k) = mean(barea(m).^2)^(1/4); Nn(k) = rms(abs(D(m & ~isnan(D)))); end
  fprintf('(2) %s:\n', mode{1});
  for win = [1.5 2.5; 2 3; 2.5 3.5; 3 4]'
    g = tc >= win(1) & tc < win(2);
    pa = polyfit(tc(g), log(Rn(g)), 1); ra = rms(log(Rn(g)) - polyval(pa, tc(g)));
    pn = polyfit(tc(g), log(Nn(g)), 1); rn = rms(log(Nn(g)) - polyval(pn, tc(g)));
    m = tf >= win(1) & tf < win(2) & ~isnan(barea) & ~isnan(carea) & abs(barea) > 0.05*rms(barea(~isnan(barea) & tf >= win(1) & tf < win(2)));
    detM = median(interp1(tf, barea, tf(m) + (strcmp(mode{1}, 'fixed 20 ms'))*0.02 + (~strcmp(mode{1}, 'fixed 20 ms'))*Tl(m), 'spline')./barea(m));
    trM = median(carea(m)./barea(m)); mu = roots([1 -trM detM]); sig = log(abs(mu(1)))/0.02; fm = abs(angle(mu(1)))/(2*pi*0.02);
    res = D2 - trM*D1 + detM*D; mm = m & ~isnan(res); rr = rms(abs(res(mm)))/rms(abs(D2(mm)));
    fprintf('   %.1f-%.1f s: sigma(area) %.4f 1/s (res %.6f) | sigma(norm) %.4f (res %.5f) | det %.4f tr %.4f -> |mu| %.4f sigma %.3f 1/s, f_m %.1f or %.1f Hz | recurrence residual %.3f %%\n', ...
      win(1), win(2), pa(1), ra, pn(1), rn, detM, trM, abs(mu(1)), sig, fm, 1/0.02 - fm, 100*rr);
  end
end
% sanity: sustained weak-grid record -> det ~ 1
G = load(fullfile(wd, 'e3c_showcase30.mat')); t2 = G.t(:); IG = G.IG; ab = (Cab*IG.').'; z2 = ab(:, 1) + 1i*ab(:, 2);
m = t2 >= 10 & t2 < 12; zf2 = filter(b, 1, z2(m)); zf2 = zf2(N+1:end); tf2 = t2(m); tf2 = tf2(gd+1:end-gd);
[Tl2, ~, ~] = e2_localperiod(zf2, tf2, opt.blk, opt.f_range, opt.clock_tol);
zp = interp1(tf2, zf2, tf2 - Tl2, 'spline', NaN); D = zf2 - zp; D1 = interp1(tf2, D, tf2 + Tl2, 'spline', NaN); D2 = interp1(tf2, D, tf2 + 2*Tl2, 'spline', NaN);
barea = imag(conj(D).*D1); carea = imag(conj(D).*D2); b1 = interp1(tf2, barea, tf2 + Tl2, 'spline', NaN);
mm = ~isnan(barea) & ~isnan(carea) & ~isnan(b1) & abs(barea) > 0.05*rms(barea(~isnan(barea)));
detM = median(b1(mm)./barea(mm)); trM = median(carea(mm)./barea(mm)); mu = roots([1 -trM detM]);
res = D2 - trM*D1 + detM*D; rr = rms(abs(res(mm)))/rms(abs(D2(mm)));
fprintf('(2) sustained weak-grid record (10-12 s): det %.4f (|mu| %.4f, sigma %.3f 1/s), tr %.4f -> f_m %.1f or %.1f Hz; recurrence residual %.1f %% (nonlinear limit cycle: the single-pair model is not expected to hold)\n', detM, abs(mu(1)), log(abs(mu(1)))/0.02, trM, abs(angle(mu(1)))/(2*pi*0.02), 50 - abs(angle(mu(1)))/(2*pi*0.02), 100*rr);
% noisy synthetic: growing elliptic mode sigma = +2.3 1/s, f_m 28 Hz, axis ratio 0.28, 50 dB and 40 dB noise
for snr = [80 50 40]
  tt = (0:1/fs:3).'; th = 2*pi*50*tt; Om = 2*pi*28; x = 0.002*exp(2.3*tt).*(cos(Om*tt) + 1i*0.28*sin(Om*tt));
  rng(3); zz = exp(1i*th).*(1 + x) + 0.05*exp(-1i*5*th) + 0.03*exp(1i*7*th) + 10^(-snr/20)*(randn(size(tt)) + 1i*randn(size(tt)))/sqrt(2);
  zf3 = filter(b, 1, zz); zf3 = zf3(N+1:end); tf3 = tt(gd+1:end-gd); T = 0.02*ones(size(tf3));
  zp = interp1(tf3, zf3, tf3 - T, 'spline', NaN); D = zf3 - zp; D1 = interp1(tf3, D, tf3 + T, 'spline', NaN);
  barea = imag(conj(D).*D1); edges = 0.6:0.02:2.9; tc = edges(1:end-1) + 0.01; Rn = nan(size(tc)); Nn = Rn;
  for k = 1:numel(tc), m = tf3 >= edges(k) & tf3 < edges(k+1) & ~isnan(barea); Rn(k) = mean(barea(m).^2)^(1/4); Nn(k) = rms(abs(D(m & ~isnan(D)))); end
  g = tc >= 1.0 & tc < 2.5; pa = polyfit(tc(g), log(Rn(g)), 1); ra = rms(log(Rn(g)) - polyval(pa, tc(g))); pn = polyfit(tc(g), log(Nn(g)), 1); rn = rms(log(Nn(g)) - polyval(pn, tc(g)));
  fprintf('(2) synthetic growing mode (sigma 2.3, 28 Hz, eps 0.28, harmonics, %d dB): sigma(area) %.3f (res %.4f) | sigma(norm) %.3f (res %.4f)\n', snr, pa(1), ra, pn(1), rn);
end
end
