function c = cmp_tfls(z, t, f0, opt)
%CMP_TFLS  Comparator 2: adaptive coherent least squares with harmonics in the model (Taylor-Fourier dynamic
%  phasor, de la O Serna 2007): order-2 Taylor polynomials on the harmonic set H, windows of 3 cycles, hop 1 ms,
%  two frequency iterations (frequency from the first Taylor coefficient of the fundamental). The unmodelled
%  residual on contiguous windows gives the resonance channel. Independent code; shared decision layer.
opt = e2_opts(opt); z = z(:); t = t(:); dt = median(diff(t)); rz = rms(abs(z));
H = [1 -1 -5 7 5 -7 11 -13]; K = 2; Wc = 3; hop = max(1, round(1e-3/dt));
f = f0; p = []; p1 = []; pinvX = []; X = []; Ns = 0;
for it = 1:2
  Ns = round(Wc/(f*dt)); tau = ((0:Ns-1).' - (Ns-1)/2)*dt;
  cols = cell(1, numel(H)*(K+1)); q = 0;
  for h = H, for kk = 0:K, q = q + 1; cols{q} = (tau.^kk).*exp(1i*2*pi*h*f*tau); end, end
  X = cell2mat(cols); pinvX = pinv(X);
  starts = 1:hop:(numel(z) - Ns + 1); nw = numel(starts); p = zeros(nw, 1); p1 = zeros(nw, 1);
  for j = 1:nw
    seg = z(starts(j):starts(j) + Ns - 1); a = pinvX*seg; p(j) = a(1); p1(j) = a(2);
  end
  finst = f + imag(p1./p)/(2*pi); f = mean(finst);
end
c.f = f;
mag = abs(p); m0 = mean(mag); ang = unwrap(angle(p));
am = detrend(mag)/m0; pm = detrend(ang, 2);
EN = mean(am.^2); ET = mean(pm.^2);
c.P = (ET - EN)/(ET + EN + eps); c.psi = atand(sqrt(ET/max(EN, eps)));
C = cov(am, pm); lam = sort(eig(C), 'descend'); c.eps = sqrt(max(lam(2), 0)/max(lam(1), eps));
c.defect = sqrt(EN + ET);
sig = e2_topdecile_sigma(z, dt); c.floor = sig*norm(pinvX(1, :))/m0;
% residual on contiguous (non-overlapping) windows: the resonance channel
starts2 = 1:Ns:(numel(z) - Ns + 1); res = zeros(numel(starts2)*Ns, 1);
for j = 1:numel(starts2)
  seg = z(starts2(j):starts2(j) + Ns - 1); a = pinvX*seg; res((j-1)*Ns + 1:j*Ns) = seg - X*a;
end
c.res_rel = rms(abs(res))/rz; c.floor_res = sig/rz; c.fD = e2_medfreq(res, dt);
if c.res_rel > max(3*c.floor_res, opt.abs_floor) && c.fD > opt.f_res
  c.class = 'RESONANCE';
else
  c.class = e2_decide(0, c.defect, c.floor, NaN, c.psi, c.eps, true, opt);
end
c.method = 'Taylor-Fourier LS, order 2, harmonics [1 -1 -5 7 5 -7 11 -13], 3-cycle windows, adaptive frequency';
end
