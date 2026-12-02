function c = cmp_mpencil(z, t, f0, opt)
%CMP_MPENCIL  Comparator 3: matrix pencil (Hua & Sarkar 1990; Sarkar & Pereira 1995) on the complex Clarke vector,
%  with complex residues. Anti-aliased decimation to 2.5 kS/s, last 1 s, pencil parameter L = N/3, model order from the
%  singular values (threshold 2e-3 relative, at most 14 modes). Decision layer (declared): fundamental = mode nearest
%  f0 with the largest residue; sidebands = modes 2-45 Hz from it, paired by symmetric offset; polarization from the
%  sideband residues c+ = R+/R1, c- = R-/R1 (chi = 2 Re(c+ c-)/(|c+|^2+|c-|^2), P = -chi; psi = |arg(c+ c-)|/2;
%  eps = ||c+|-|c-||/(|c+|+|c-|)); resonance = significant mode farther than f_res from the fundamental that is not
%  a stationary harmonic (or grows faster than 0.5/s). Independent code.
opt = e2_opts(opt); z = z(:); t = t(:); dt = median(diff(t)); rz = rms(abs(z));
fsd = 2500; q = max(1, round(1/(dt*fsd))); dtd = dt*q;   % 2.5 kS/s (Nyquist 1.25 kHz covers the monitoring band); campaign cost
if q > 1, zd = resample(real(z), 1, q) + 1i*resample(imag(z), 1, q); else, zd = z; end
Nseg = min(numel(zd), round(1.0/dtd)); x = zd(end - Nseg + 1:end); L = floor(Nseg/3);
Y = hankel(x(1:Nseg - L), x(Nseg - L:Nseg));
[~, S, V] = svd(Y, 'econ'); s = diag(S); M = max(1, min(14, sum(s > 2e-3*s(1))));
Vp = V(:, 1:M); V1 = Vp(1:end-1, :); V2 = Vp(2:end, :);
zk = conj(eig(pinv(V1)*V2));   % Y1 = U S V1', Y2 = U S V2' => poles = eig((V1')^+ V2') = conj(eig(V1^+ V2)); the conjugate matters for complex (analytic) data
Zm = zk(:).'.^((0:Nseg-1).'); Rk = Zm\x;
fk = angle(zk)/(2*pi*dtd); sk = log(abs(zk))/dtd;
c.sigma = e2_topdecile_sigma(z, dt); c.floor = c.sigma/rz; c.M = M; c.modes = [fk(:) sk(:) abs(Rk(:))];
c.P = NaN; c.psi = NaN; c.eps = NaN; c.defect = NaN; c.fD = NaN; c.fm = NaN;
cand = abs(fk - f0) < 5;
if ~any(cand), c.class = 'INVALID'; c.note = 'no fundamental mode near f0'; c.method = 'matrix pencil'; return; end
rr = abs(Rk); rr(~cand) = -Inf; [~, i1] = max(rr); R1 = Rk(i1); f1 = fk(i1);
rel = abs(Rk)/abs(R1); thr = max(3*c.floor, 0.005);
isharm = false(size(fk));
for k = 1:numel(fk), h = round(fk(k)/f1); isharm(k) = abs(fk(k) - h*f1) < 2 && h ~= 1; end
up = find(fk > f1 + 2 & fk < f1 + 45 & rel > thr); lo = find(fk < f1 - 2 & fk > f1 - 45 & rel > thr);
cp = 0; cm = 0; best = 0; fm = NaN;
for a = up(:).'
  for b = lo(:).'
    if abs((fk(a) - f1) - (f1 - fk(b))) < 1.5 && (rel(a) + rel(b)) > best
      best = rel(a) + rel(b); cp = Rk(a)/R1; cm = Rk(b)/R1; fm = ((fk(a) - f1) + (f1 - fk(b)))/2;
    end
  end
end
if best == 0 && (~isempty(up) || ~isempty(lo))
  if ~isempty(up), [~, j] = max(rel(up)); cp = Rk(up(j))/R1; fm = fk(up(j)) - f1;
  else, [~, j] = max(rel(lo)); cm = Rk(lo(j))/R1; fm = f1 - fk(lo(j)); end
end
d = abs(cp)^2 + abs(cm)^2; c.defect = sqrt(d); c.fm = fm;
% modes on the modulation comb f1 +- k*fm are higher-order sidebands of the modulation, not a resonance
comb = false(size(fk));
if ~isnan(fm), for k = 1:6, comb = comb | abs(abs(fk - f1) - k*fm) < 1.5; end, end
far = abs(fk - f1) > opt.f_res & rel > thr & ((~isharm) | sk > 0.5) & ~comb;
if d > 0
  if abs(cp) > 0 && abs(cm) > 0
    chi = 2*real(cp*cm)/d; c.P = -chi; c.psi = abs(angle(cp*cm))/2*180/pi; c.eps = abs(abs(cp) - abs(cm))/(abs(cp) + abs(cm));
  else
    c.P = 0; c.psi = 45; c.eps = 1;
  end
end
if any(far)
  c.class = 'RESONANCE'; [~, jf] = max(rel.*far); c.fD = abs(fk(jf) - f1);
  c.note = sprintf('far mode f=%.0f Hz sigma=%+.2f/s rel=%.3f', fk(jf), sk(jf), rel(jf));
elseif c.defect <= max(3*c.floor, opt.abs_floor)
  c.class = 'STABLE'; c.note = sprintf('M=%d f1=%.3f', M, f1);
elseif c.eps >= opt.eps_indet
  c.class = 'MOD-INDET'; c.note = sprintf('fm=%.1f |c+|=%.3f |c-|=%.3f', fm, abs(cp), abs(cm));
elseif c.psi >= opt.psi_T
  c.class = 'MOD-T'; c.note = sprintf('fm=%.1f |c+|=%.3f |c-|=%.3f', fm, abs(cp), abs(cm));
elseif c.psi <= opt.psi_N
  c.class = 'MOD-N'; c.note = sprintf('fm=%.1f |c+|=%.3f |c-|=%.3f', fm, abs(cp), abs(cm));
else
  c.class = 'MOD-MIXED'; c.note = sprintf('fm=%.1f |c+|=%.3f |c-|=%.3f', fm, abs(cp), abs(cm));
end
c.method = 'matrix pencil (Hua-Sarkar), complex residues, 2.5 kS/s, 1 s';
end
