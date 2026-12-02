function sig = e2_topdecile_sigma(x, dt)
%E2_TOPDECILE_SIGMA  Noise standard deviation (total, real+imaginary) estimated from the top decile of the sampled band.
%  Declared assumption: the band [0.45 fs, 0.5 fs] carries no converter signal. To be re-validated on switched plants (E5).
x = x(:); x = x(~isnan(x)); n = numel(x);
wdw = 0.5 - 0.5*cos(2*pi*(0:n-1)'/(n-1));
X = fft((x - mean(x)).*wdw); f = (0:n-1)'/(n*dt); f(f > 1/(2*dt)) = f(f > 1/(2*dt)) - 1/dt;
band = abs(f) >= 0.9/(2*dt);
sig = sqrt(mean(abs(X(band)).^2)/max(sum(wdw.^2), eps));
end
