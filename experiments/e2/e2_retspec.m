function rr = e2_retspec(z, t, tau_ms)
%E2_RETSPEC  Symmetry (return-rotor) spectrum: r(tau) = min_theta ||z(t+tau) - e^{i theta} z(t)|| / ||z||, theta*(tau) = arg sum z(t+tau) conj z(t).
%  Implementation note (2026-10-18): for a uniform grid the lag tau = k dt is an integer shift, so the sums are computed
%  for all lags at once with an FFT cross-correlation and cumulative energies. Identical to the interp1 version on the
%  same tau grid (0.1 ms steps) whenever tau/dt is an integer; otherwise the nearest integer lag is used.
z = z(:); n = numel(z); dt = median(diff(t));
taus = (tau_ms(1):0.1:tau_ms(2))*1e-3; ks = round(taus/dt); ks = max(ks, 0); ks(ks > n - 2) = n - 2;
nf = 2^nextpow2(2*n); Z = fft(z, nf); cc = ifft(Z.*conj(Z));          % cc(k+1) = sum_n z(n+k) conj z(n), k >= 0
e = abs(z).^2; cs = cumsum(e);                                        % cs(m) = sum_{n<=m} e(n)
r = nan(size(taus)); th = r;
for j = 1:numel(ks)
  k = ks(j); C = cc(k + 1); Ea = cs(n) - cs(k); Eb = cs(n - k);         % Ea = sum_{n>k} e, Eb = sum_{n<=n-k} e
  r(j) = sqrt(max(real(Ea + Eb - 2*abs(C)), 0)/max(Eb, eps)); th(j) = angle(C)*180/pi;
end
rr.taus = taus; rr.r = r; rr.th = th;
end
