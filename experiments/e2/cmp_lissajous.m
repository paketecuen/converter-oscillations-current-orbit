function c = cmp_lissajous(z, w, t, T1, opt)
%CMP_LISSAJOUS  Comparator 7 (declared ADAPTATION): synchro-waveform Lissajous curves (Izadi & Mohsenian-Rad, TSG 2022)
%  read cycle by cycle on the Clarke alpha components of voltage and current. Per cycle k (period T1 from the same clock
%  budget as the pipeline): the (v_alpha, i_alpha) Lissajous ellipse gives a size a_k = rms current of the cycle and a
%  tilt phi_k = asin(A_k/(pi V_k I_k)) from the enclosed area A_k (shoelace). Amplitude modulation moves the size, phase
%  modulation moves the tilt; the cycle-rate sequences (ln a_k, phi_k) go through the shared decision layer. One sample per
%  cycle: no resonance channel (fD = NaN). The original work classifies events from these curves; the modulation typing
%  is our adaptation and is labelled as such.
opt = e2_opts(opt); z = z(:); w = w(:); t = t(:); dt = median(diff(t));
va = real(w); ia = real(z); n = numel(t);
Nc = round(T1/dt); K = floor(n/Nc);
if K < 4, c = struct('class', 'INVALID', 'P', NaN, 'psi', NaN, 'eps', NaN, 'defect', NaN, 'floor', NaN, 'fD', NaN, 'method', 'Lissajous (too short)'); return; end
a = nan(K, 1); ph = nan(K, 1);
for k = 1:K
  s = (k-1)*Nc + 1:k*Nc; v = va(s); i = ia(s);
  V = rms(v); I = rms(i); a(k) = I;
  A = 0.5*abs(sum(v.*circshift(i, -1) - circshift(v, -1).*i));   % shoelace area of the closed cycle curve
  ph(k) = asin(max(-1, min(1, A/(pi*V*I*2))));                   % sinusoids: A = pi*Vpk*Ipk*|sin phi| = 2*pi*V*I*|sin phi|
end
la = detrend(log(a)); pp = detrend(ph);
EN = mean(la.^2); ET = mean(pp.^2);
c.P = (ET - EN)/(ET + EN + eps); c.psi = atand(sqrt(ET/max(EN, eps)));
C = cov(la, pp); lam = sort(eig(C), 'descend'); c.eps = sqrt(max(lam(2), 0)/max(lam(1), eps));
c.defect = sqrt(EN + ET);
sig = e2_topdecile_sigma(z, dt); c.floor = sig/(sqrt(Nc)*mean(a));   % noise on a cycle rms
c.fD = NaN;
c.class = e2_decide(0, c.defect, c.floor, NaN, c.psi, c.eps, true, opt);
c.method = 'Lissajous cycle features (adaptation of Izadi-Mohsenian-Rad 2022): size = cycle rms, tilt from enclosed area';
end
