function [dur_ms, t_on_ms, t_off_ms] = egm_duration_deflection(signal, Fs, varargin)
%EGM_DURATION_DEFLECTION Duration from deflection threshold crossings.
%
%   [dur_ms, t_on_ms, t_off_ms] = egm_duration_deflection(signal, Fs)
%
%   Uses:
%   - baseline removal (median)
%   - deflection threshold = max(ThreshFrac*peak_to_peak, MinAbsThresh)
%   - onset at first |signal_centered| >= threshold
%   - offset at last  |signal_centered| >= threshold
%   with sub-ms linear interpolation.
%
%   Inputs
%   ------
%   signal : vector
%   Fs     : scalar, Hz
%
%   Name–Value options
%   ------------------
%   'ThreshFrac'   : default 0.075
%       Fraction of peak-to-peak amplitude.
%   'MinAbsThresh' : default 0.05
%       Minimum absolute threshold in mV.
%   'MaxWindowMs'  : default 100
%       Max analysis window from start.
%
%   Outputs
%   -------
%   dur_ms   : duration (ms)
%   t_on_ms  : onset time (ms)
%   t_off_ms : offset time (ms)

p = inputParser;
p.addRequired('signal', @(x)isvector(x) && ~isempty(x));
p.addRequired('Fs', @(x)isnumeric(x) && isscalar(x) && x>0);
p.addParameter('ThreshFrac',   0.075, @(x)isnumeric(x) && isscalar(x) && x>0);
p.addParameter('MinAbsThresh', 0.05,  @(x)isnumeric(x) && isscalar(x) && x>0);
p.addParameter('MaxWindowMs',  100,   @(x)isnumeric(x) && isscalar(x) && x>0);
p.parse(signal, Fs, varargin{:});
par = p.Results;

signal = signal(:)';  % row
dt = 1000 / Fs;

max_pts = min(length(signal), round(par.MaxWindowMs * Fs / 1000));
sig = signal(1:max_pts);

dur_ms   = NaN;
t_on_ms  = NaN;
t_off_ms = NaN;

if all(sig == 0)
    return;
end

% Baseline: median of early segment (or whole if short)
baseline = median(sig(1:max(1, min(round(0.01*Fs), length(sig))))); % ~10ms or less
sig_centered = sig - baseline;

ptp = max(sig_centered) - min(sig_centered);
deflection_thresh = max(par.ThreshFrac * ptp, par.MinAbsThresh);

idx = find(abs(sig_centered) >= deflection_thresh);
if isempty(idx)
    return;
end

% --- onset ---
on = idx(1);
if on > 1
    y0 = abs(sig_centered(on-1));
    y1 = abs(sig_centered(on));
    if y1 ~= y0
        frac = (deflection_thresh - y0) / (y1 - y0);
        t_on_ms = (on-1)*dt + frac*dt;
    else
        t_on_ms = on*dt;
    end
else
    t_on_ms = on*dt;
end

% --- offset ---
off = idx(end);
if off < length(sig_centered)
    y0 = abs(sig_centered(off));
    y1 = abs(sig_centered(off+1));
    if y1 ~= y0
        frac = (y0 - deflection_thresh) / (y0 - y1);
        t_off_ms = off*dt + frac*dt;
    else
        t_off_ms = off*dt;
    end
else
    t_off_ms = off*dt;
end

if t_off_ms <= t_on_ms
    dur_ms = NaN;
else
    dur_ms = t_off_ms - t_on_ms;
end
end
