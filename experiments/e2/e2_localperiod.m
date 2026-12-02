function [Tloc, Tb, valid, reason] = e2_localperiod(z, t, blk, frange, tol)
%E2_LOCALPERIOD  Local period from the winding of the raw angle in blocks of blk seconds, with a validity flag.
%  Declared fallback: when the winding clock is undefined (orbit through the origin: deep amplitude modulation, loss of
%  synchronism), the period is taken from the dominant carrier inside frange (FFT peak refined by a one-dimensional
%  search; constant over the record) and the reason is flagged 'carrier-fallback'. If that also fails, valid = false.
%  Validity = every block frequency inside frange and (dispersion about the median <= tol OR block-to-block jumps <= tol).
dt = median(diff(t)); zd = gradient(z, dt); thdot = imag(conj(z).*zd)./max(abs(z).^2, eps);
nb = max(1, floor((t(end) - t(1))/blk)); edges = linspace(t(1), t(end), nb + 1);
Tb = zeros(nb, 1); tc = zeros(nb, 1);
for k = 1:nb
  m = t >= edges(k) & t <= edges(k+1);
  Tb(k) = 2*pi/max(abs(mean(thdot(m))), eps); tc(k) = mean(t(m));
end
if nb == 1, Tloc = Tb*ones(size(t)); else, Tloc = interp1(tc, Tb, t, 'linear', 'extrap'); end
fb = 1./Tb; inrange = all(fb >= frange(1) & fb <= frange(2));
% a clock is valid if it is either bounded (dispersion about the median within tol: stationary oscillation, whose block
% periods beat with the modulation) or continuous (block-to-block jumps within tol: smooth frequency ramp); erratic and
% unbounded block periods (orbit through the origin) fail both and trigger the fallback
bounded = max(abs(Tb - median(Tb)))/median(Tb) <= tol;
if numel(Tb) > 1, continuous = max(abs(diff(Tb)))/median(Tb) <= tol; else, continuous = true; end
disp_ok = bounded || continuous;
valid = inrange && disp_ok;
if valid, reason = 'ok'; return; end
f0 = e2_carrier(z, t, frange);
if isfinite(f0) && f0 >= frange(1) && f0 <= frange(2)
  Tloc = (1/f0)*ones(size(t)); Tb = (1/f0)*ones(size(Tb)); valid = true;
  if ~inrange, reason = 'carrier-fallback(block-frequency-out-of-range)'; else, reason = 'carrier-fallback(block-periods-disperse)'; end
elseif ~inrange
  reason = 'block-frequency-out-of-range';
else
  reason = 'block-periods-disperse';
end
end
