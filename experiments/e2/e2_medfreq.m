function f = e2_medfreq(d, dt)
%E2_MEDFREQ  Energy-median frequency (magnitude of signed frequency) of a complex record.
d = d(~isnan(d)); n = numel(d); if n < 16, f = NaN; return; end
wdw = 0.5 - 0.5*cos(2*pi*(0:n-1)'/(n-1));
X = abs(fft((d - mean(d)).*wdw)).^2; fr = (0:n-1)'/(n*dt); fr(fr > 1/(2*dt)) = fr(fr > 1/(2*dt)) - 1/dt; fa = abs(fr);
[fa, ix] = sort(fa); X = X(ix); cs = cumsum(X)/max(sum(X), eps); f = fa(find(cs >= 0.5, 1));
end
