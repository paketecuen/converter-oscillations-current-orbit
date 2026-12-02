function verify_e7()
%VERIFY_E7  Checks of four statements used in the manuscript.
%  1. Continuation at wn_PLL = 340 rad/s from the equilibrium: does P decay or is it a small sustained oscillation?
%  2. Symmetry residual r(tau) of the stable GFM_CC record at tau = T/4, T/3, T/2 (prose "every delay works" claim).
%  3. Exact identity H_T = Gamma(t-T)^-1 S_T Gamma(t) between the hodograph spinor and the position spinor (D1).
%  4. Exact identity S_T^(M) = (S_T^(u))^dagger S_T^(i) for the geometric power (D3).
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, '..', '..', 'e2'));
wd = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'vsc_lib_work'); fs = 1e4;
Cab = sqrt(2/3)*[1 -1/2 -1/2; 0 sqrt(3)/2 -sqrt(3)/2];
% ---- 1. continuation 340 ----
for wn = [320 340 360]
  if wn == 320, fn = fullfile(wd, 'e3c_cont_wn320.mat'); else, fn = fullfile(wd, sprintf('e3c_cont_wn%03d.mat', wn)); end
  Q = load(fn, 't', 'PP'); t = Q.t(:); P = Q.PP(:);
  fprintf('wn=%d: record %.1f s; std(P) in 1.5 s windows from 3 s: ', wn, t(end));
  for ws = 3:1.5:t(end)-1.5, m = t >= ws & t < ws+1.5; fprintf('%.5f ', std(P(m))); end; fprintf('\n');
end
d = dir(fullfile(wd, 'e3c_cont_wn*.mat')); fprintf('continuation files: %s\n', strjoin({d.name}, ' '));
d = dir(fullfile(wd, 'e3c_hyst*.mat')); fprintf('hysteresis files: %s\n', strjoin({d.name}, ' '));
% ---- 2. stable record symmetry residual ----
E = load(fullfile(wd, 'e1b_cases.mat')); R = E.R; r0 = R(strcmp({R.name}, 'stable'));
tr = r0.tI(:); IG = r0.IG; if size(IG, 2) ~= 3, IG = IG.'; end
tu = (tr(1):1/fs:tr(end)).'; IGu = interp1(tr, IG, tu, 'linear'); ab = (Cab*IGu.').'; z = ab(:, 1) + 1i*ab(:, 2);
m = tu >= tu(1) + 2 & tu < tu(1) + 3.5; z = z(m); tt = tu(m);
rr = e2_retspec(z, tt, [5 120]); T = 0.02;
for f = [1/4 1/3 1/2 2/3 1 1.5 2], [~, i] = min(abs(rr.taus - f*T)); fprintf('stable record: r(%.2f T = %.1f ms) = %.4f, theta* = %+.0f deg\n', f, 1e3*rr.taus(i), rr.r(i), rr.th(i)); end
fprintf('stable record: max r over 5-120 ms = %.4f, min = %.4f; defect of the frozen pipeline: ', max(rr.r), min(rr.r));
c = geo_v5(z, [], tt, e2_opts()); fprintf('%.4f (class %s)\n', c.defect, c.class);
% distortion content of the stable record: harmonic amplitudes relative to the fundamental
N = numel(z); Z = fft(z)/N; fax = (0:N-1)/N*fs; [~, i1] = max(abs(Z(fax > 40 & fax < 60)) ); fr = fax(fax > 40 & fax < 60); f1 = fr(i1);
fprintf('stable record: fundamental %.2f Hz; largest other lines (|Z|/|Z1|): ', f1);
Zr = abs(Z); Zr(abs(fax - f1) < 2) = 0; Zr(fax > fs/2) = 0; [v, k] = maxk(Zr, 6); A1 = max(abs(Z(abs(fax - f1) < 2)));
for j = 1:6, fprintf('%.0f Hz: %.3f  ', fax(k(j)), v(j)/A1); end; fprintf('\n');
% ---- 3 & 4. identities on the weak-grid record (10-11.5 s), complex arithmetic in coordinates ----
S = load(fullfile(wd, 'e3c_showcase30.mat')); t = S.t(:); ab = (Cab*S.IG.').'; zi = ab(:, 1) + 1i*ab(:, 2); abv = (Cab*S.VM.').'; zu = abv(:, 1) + 1i*abv(:, 2);
m = t >= 10 & t < 11.5; zi = zi(m); zu = zu(m); tt = t(m); dt = 1/fs;
opt = e2_opts(); N = 2*round(6/(opt.f_band*dt)); b = fir1(N, opt.f_band*2*dt); gd = N/2;
zf = filter(b, 1, zi); zi = zf(N+1:end); zf = filter(b, 1, zu); zu = zf(N+1:end); tt = tt(gd+1:end-gd);
Tl = e2_localperiod(zi, tt, opt.blk, opt.f_range, opt.clock_tol); Tc = median(Tl);
zp = interp1(tt, zi, tt - Tc, 'spline', NaN); S_i = zi./zp;                        % position spinor (complex coordinates)
v = gradient(zi, dt); vp = interp1(tt, v, tt - Tc, 'spline', NaN); H = v./vp;      % hodograph spinor
G = v./zi; Gp = interp1(tt, G, tt - Tc, 'spline', NaN);                            % position generator Gamma = i^-1 di/dt
ok = ~isnan(zp) & ~isnan(vp) & ~isnan(Gp) & abs(zi) > 0.05*rms(abs(zi)) & abs(zp) > 0.05*rms(abs(zi)) & abs(Gp) > 0;
rhs = S_i.*G./Gp;   % Gamma(t-T)^-1 S_T Gamma(t) (commutative in the plane)
fprintf('D1 identity H_T = Gamma(t-T)^-1 S_T Gamma(t): max |H - rhs|/|H| = %.2e (median %.2e) over %d samples\n', max(abs(H(ok) - rhs(ok))./abs(H(ok))), median(abs(H(ok) - rhs(ok))./abs(H(ok))), nnz(ok));
zup = interp1(tt, zu, tt - Tc, 'spline', NaN); S_u = zu./zup; M = conj(zu).*zi; Mp = interp1(tt, M, tt - Tc, 'spline', NaN); S_M = M./Mp;
ok2 = ~isnan(zup) & ~isnan(Mp) & abs(Mp) > 1e-6;
rhs2 = conj(S_u).*S_i;   % (S^(u))^dagger S^(i): in the plane the reverse is the conjugate
fprintf('D3 identity S_T^(M) = (S_T^(u))^dagger S_T^(i): max |S_M - rhs|/|S_M| = %.2e over %d samples\n', max(abs(S_M(ok2) - rhs2(ok2))./abs(S_M(ok2))), nnz(ok2));
fprintf('   (note: conj(u) i product convention; with a constant period both sides use the same interpolation)\n');
end
