function V = e6_perturb(z, w, t, seed)
%E6_PERTURB  Declared signal-level perturbations applied to a held-out record (Clarke current z, Clarke voltage w, time t).
%  Each variant carries a regime tag used by the scorer. Nothing here is a converter event: stationary distortion,
%  unbalance, white noise, a grid-frequency offset, a frequency ramp and a channel gain mismatch are nuisances the
%  classifier must be immune to.
%    clean       : as captured
%    noise40     : white complex noise at 40 dB below the rms of current and voltage
%    noise50     : idem at 50 dB
%    dist        : 5th harmonic 3 % (negative sequence), 7th 2 % (positive), 5 % negative-sequence fundamental (current);
%                  half those levels on the voltage
%    dist_fshift : grid frequency offset of +0.5 Hz (record shifted by e^{i 2 pi 0.5 t}; harmonics locked to the shifted fundamental)
%    dist_ramp   : frequency ramp of 1 Hz/s (record shifted by e^{i pi t^2}; harmonics locked to the ramping fundamental)
%    gain        : 2 % gain error on the phase-a current channel (adds (2g/3) Re z)
rng(seed); t = t(:) - t(1); z = z(:); w = w(:);
rz = rms(abs(z)); rw = rms(abs(w));
nz = @(db) 10^(-db/20)*(randn(size(z)) + 1i*randn(size(z)))/sqrt(2);
th = unwrap(angle(w)); th = th - th(1);                                 % voltage phase for coherent harmonics
pf = polyfit(t, th, 1); th = pf(1)*t;                                   % mean phase ramp (harmonics locked to the mean fundamental)
dz = rz*(0.03*exp(-1i*5*th) + 0.02*exp(1i*7*th) + 0.05*exp(-1i*th));
dw = rw*(0.015*exp(-1i*5*th) + 0.01*exp(1i*7*th) + 0.025*exp(-1i*th));
V = struct('name', {}, 'regime', {}, 'z', {}, 'w', {});
V(end+1) = struct('name', 'clean', 'regime', 'clean', 'z', z, 'w', w);
V(end+1) = struct('name', 'noise40', 'regime', 'noise', 'z', z + rz*nz(40), 'w', w + rw*nz(40));
V(end+1) = struct('name', 'noise50', 'regime', 'noise', 'z', z + rz*nz(50), 'w', w + rw*nz(50));
V(end+1) = struct('name', 'dist', 'regime', 'distortion', 'z', z + dz, 'w', w + dw);
% frequency offset and ramp: the record is shifted by e^{i phi_r(t)} and the stationary harmonics are synthesized on the
% TOTAL phase (mean fundamental + shift), so that they remain exact harmonics of the shifted fundamental, as in a real
% off-nominal grid (building them on the nominal phase and then shifting everything would make the 5th/7th non-harmonic
% by k-1 times the offset: a spurious resonance-like injection, not a frequency event)
phr = 2*pi*0.5*t; tt = th + phr;
dzr = rz*(0.03*exp(-1i*5*tt) + 0.02*exp(1i*7*tt) + 0.05*exp(-1i*tt)); dwr = rw*(0.015*exp(-1i*5*tt) + 0.01*exp(1i*7*tt) + 0.025*exp(-1i*tt));
V(end+1) = struct('name', 'dist_fshift', 'regime', 'distortion+frequency', 'z', z.*exp(1i*phr) + dzr, 'w', w.*exp(1i*phr) + dwr);
phr = pi*1.0*t.^2; tt = th + phr;
dzr = rz*(0.03*exp(-1i*5*tt) + 0.02*exp(1i*7*tt) + 0.05*exp(-1i*tt)); dwr = rw*(0.015*exp(-1i*5*tt) + 0.01*exp(1i*7*tt) + 0.025*exp(-1i*tt));
V(end+1) = struct('name', 'dist_ramp', 'regime', 'distortion+frequency', 'z', z.*exp(1i*phr) + dzr, 'w', w.*exp(1i*phr) + dwr);
g = 0.02;
V(end+1) = struct('name', 'gain', 'regime', 'gain', 'z', z + (2*g/3)*real(z), 'w', w);
end
