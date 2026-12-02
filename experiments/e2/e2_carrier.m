function f = e2_carrier(z, t, frange)
%E2_CARRIER  Dominant carrier frequency inside frange: Hann-windowed FFT peak refined by a bounded one-dimensional search
%  of the windowed coherent sum. Used only as the declared fallback clock of e2_localperiod.
z = z(:); t = t(:) - t(1); n = numel(z); dt = median(diff(t));
w = 0.5 - 0.5*cos(2*pi*(0:n-1)'/(n-1));
nf = 2^nextpow2(4*n); X = fft(z.*w, nf); ff = (0:nf-1)'/(nf*dt);
ix = find(ff >= frange(1) & ff <= frange(2));
if isempty(ix), f = NaN; return; end
[~, j] = max(abs(X(ix))); f0 = ff(ix(j)); df = 1/(nf*dt);
a = max(frange(1), f0 - 2*df); b = min(frange(2), f0 + 2*df);
obj = @(u) -abs(sum(w.*z.*exp(-1i*2*pi*u*t)))^2;
f = fminbnd(obj, a, b, optimset('Display', 'off', 'TolX', 1e-7));
end
