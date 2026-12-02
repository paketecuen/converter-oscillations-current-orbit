function c = cmp_pq(z, w, t, opt)
%CMP_PQ  Comparator 6: instantaneous p-q (Akagi) read without filtering: s = conj(w) z, p = Re s, q = Im s, relative to the
%  mean active power. Its taxonomy is p-dominant / q-dominant (not amplitude / phase); the identifiability theorem says the
%  two coincide only at P0 = 0. Shared gates for STABLE and RESONANCE; class names MOD-P / MOD-Q / MOD-PQ.
opt = e2_opts(opt); z = z(:); w = w(:); t = t(:); dt = median(diff(t));
s = conj(w).*z; p = real(s); q = imag(s); p0 = mean(p);
pd = detrend(p)/max(abs(p0), eps); qd = detrend(q)/max(abs(p0), eps);
Ep = mean(pd.^2); Eq = mean(qd.^2); c.defect = sqrt(Ep + Eq); c.q_over_p = sqrt(Eq/max(Ep, eps));
c.fD = e2_medfreq(pd + 1i*qd, dt);
c.floor = e2_topdecile_sigma(s, dt)/max(abs(p0), eps);
if c.defect <= max(3*c.floor, opt.abs_floor), c.class = 'STABLE';
elseif c.fD > opt.f_res, c.class = 'RESONANCE';
elseif c.q_over_p > 1.5, c.class = 'MOD-Q';
elseif c.q_over_p < 1/1.5, c.class = 'MOD-P';
else, c.class = 'MOD-PQ'; end
c.method = 'instantaneous p-q (Akagi), unfiltered, relative to mean p';
end
