function [z, w, t] = e8_synth(fs, dur, f1, ramp, kind, depth, fm, dist, snr_db, seed, G)
%E8_SYNTH  Current and voltage of the plane (complex coordinates) for the E8 scenarios (same generator as the local
%  function synth8 of run_E8.m; kept as a file for the figure script and later use).
%  G.type 'stiff'   : voltage = unit rotor at the (possibly ramping) fundamental; the converter imposes the modulated current
%  G.type 'weak'    : voltage = stiff source - (R + L d/dt) i with X = 1/G.scr (pu), R = X/10; the converter imposes the current
%  G.type 'imposed' : the SOURCE carries the modulation; the converter is an ideal current source ('current'), a constant
%                     admittance ('admittance', i = Y0 u) or a constant power ('power', u i = M0)
%  G.pf : lag of the current behind the voltage (deg). dist: 5th 5 % (neg.), 7th 3 %, 2 % negative-sequence fundamental on the
%  current; 1.5 / 1 / 2.5 % on the voltage when G.vdist. Noise: white, snr_db below unit rms, independent on u and i.
t = (0:1/fs:dur).'; th = 2*pi*(f1*t + 0.5*ramp*t.^2); A = ones(size(t)); ph = zeros(size(t));
switch kind, case 'AM', A = 1 + depth*cos(2*pi*fm*t); case 'PM', ph = depth*cos(2*pi*fm*t); end
phi0 = -G.pf*pi/180;
switch G.type
  case 'stiff'
    w = exp(1i*th); z = A.*exp(1i*(th + ph + phi0));
  case 'weak'
    z = A.*exp(1i*(th + ph + phi0)); X = 1/G.scr; Rg = X/10; Lg = X/(2*pi*f1);
    dz = gradient(z, 1/fs); w = exp(1i*th) - Rg*z - Lg*dz;
  case 'imposed'
    w = A.*exp(1i*(th + ph));
    switch G.conv
      case 'current',    z = exp(1i*(th + phi0));
      case 'admittance', z = exp(1i*phi0)*w;
      case 'power',      z = exp(-1i*phi0)./conj(w);
    end
end
if dist
  z = z + 0.05*exp(-1i*5*th) + 0.03*exp(1i*7*th) + 0.02*exp(-1i*th);
  if G.vdist, w = w + 0.015*exp(-1i*5*th) + 0.01*exp(1i*7*th) + 0.025*exp(-1i*th); end
end
rng(seed); z = z + 10^(-snr_db/20)*(randn(size(t)) + 1i*randn(size(t)))/sqrt(2); w = w + 10^(-snr_db/20)*(randn(size(t)) + 1i*randn(size(t)))/sqrt(2);
end
