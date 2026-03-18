function [dur_ms, t_on_ms, t_off_ms] = egm_duration_neo(signal, Fs, varargin)
%EGM_DURATION_NEO Duration based on Nonlinear Energy Operator (NEO).
%
%   [dur_ms, t_on_ms, t_off_ms] = egm_duration_neo(signal, Fs)
%
%   Steps:
%   - Compute NEO: NEO(n) = x(n)^2 - x(n-1)*x(n+1)
%   - Smooth NEO
%   - Threshold at EnergyFrac * max(NEO)
%   - Onset = first time NEO crosses threshold (with interpolation)
%   - Offset = last time NEO crosses threshold (with interpolation)
%   - Adjust for index shift (NEO is defined on x(2:end-1))
%
%   Inputs
%   ------
%   signal : vector
%   Fs     : Hz
%
%   Name–Value options
%   ------------------
%   'EnergyFrac' : default 0.1
%       Fraction of max NEO used as threshold.
%   'SmoothWin'  : default 3
%       Moving-average window length (samples) for smoothing NEO.
%   'MaxWindowMs': default 100
%       Max analysis window from signal start.
%
%   Outputs
%   -------
%   dur_ms   : duration (ms)
%   t_on_ms  : onset time (ms)
%   t_off_ms : offset time (ms)

p = inputParser;
p.addRequired('signal', @(x)isvector(x) && ~isempty(x));
p.addRequired('Fs', @(x)isnumeric(x) && isscalar(x) && x>0);
p.addParameter('EnergyFrac', 0.1, @(x)isnumeric(x) && isscalar(x) && x>0);
p.addParameter('SmoothWin',  3,   @(x)isnumeric(x) && isscalar(x) && x>=1);
p.addParameter('MaxWindowMs', 100,@(x)isnumeric(x) && isscalar(x) && x>0);
p.parse(signal, Fs, varargin{:});
par = p.Results;

signal = signal(:)';  % row
dt = 1000 / Fs;

max_pts = min(length(signal), round(par.MaxWindowMs * Fs / 1000));
sig = signal(1:max_pts);

dur_ms   = NaN;
t_on_ms  = NaN;
t_off_ms = NaN;

if length(sig) < 3 || all(sig == 0)
    return;
end

% NEO
NEO = sig(2:end-1).^2 - sig(1:end-2).*sig(3:end);
smooth_NEO = movmean(NEO, par.SmoothWin);

if max(smooth_NEO) <= 0
    return;
end

energy_thresh = par.EnergyFrac * max(smooth_NEO);
above = find(smooth_NEO >= energy_thresh);

if isempty(above)
    return;
end

% --- onset with interpolation in NEO domain ---
on_raw = above(1);
if on_raw > 1
    y0 = smooth_NEO(on_raw-1);
    y1 = smooth_NEO(on_raw);
    if y1 ~= y0
        frac = (energy_thresh - y0) / (y1 - y0);
        frac_on = (on_raw-1) + frac;
    else
        frac_on = on_raw;
    end
else
    frac_on = on_raw;
end

% --- offset ---
off_raw = above(end);
if off_raw < length(smooth_NEO)
    y0 = smooth_NEO(off_raw);
    y1 = smooth_NEO(off_raw+1);
    if y1 ~= y0
        frac = (energy_thresh - y0) / (y1 - y0);
        frac_off = off_raw + frac;
    else
        frac_off = off_raw;
    end
else
    frac_off = off_raw;
end

% Adjust for NEO offset (NEO is on x(2:end-1))
frac_on  = frac_on  + 1;
frac_off = frac_off + 1;

t_on_ms  = frac_on  * dt;
t_off_ms = frac_off * dt;

if t_off_ms <= t_on_ms
    dur_ms = NaN;
else
    dur_ms = t_off_ms - t_on_ms;
end
end
