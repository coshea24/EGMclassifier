function [dur_ms, t_on_ms, t_off_ms] = egm_duration_sustained(signal, Fs, varargin)
%EGM_DURATION_SUSTAINED Duration from sustained threshold crossing.
%
%   [dur_ms, t_on_ms, t_off_ms] = egm_duration_sustained(signal, Fs)
%
%   Uses:
%   - absolute peak of the signal
%   - a fraction of peak-to-peak amplitude (ThreshFrac)
%   - a sustain window (SustainMs) where |signal| < threshold
%   backwards (for onset) and forwards (for offset), with sub-ms linear
%   interpolation at first crossing back above threshold.
%
%   Inputs
%   ------
%   signal : vector
%   Fs     : sampling frequency [Hz]
%
%   Name–Value options
%   ------------------
%   'ThreshFrac' : default 0.05
%       Fraction of peak-to-peak amplitude for threshold.
%   'SustainMs'  : default 3
%       Duration in ms for the "silent" window around threshold.
%   'MaxWindowMs': default 100
%       Maximum analysis window from start of signal.
%
%   Outputs
%   -------
%   dur_ms   : duration (ms)
%   t_on_ms  : onset time (ms)
%   t_off_ms : offset time (ms)

p = inputParser;
p.addRequired('signal', @(x)isvector(x) && ~isempty(x));
p.addRequired('Fs', @(x)isnumeric(x) && isscalar(x) && x>0);
p.addParameter('ThreshFrac', 0.05, @(x)isnumeric(x) && isscalar(x) && x>0);
p.addParameter('SustainMs',  3,     @(x)isnumeric(x) && isscalar(x) && x>0);
p.addParameter('MaxWindowMs', 100,  @(x)isnumeric(x) && isscalar(x) && x>0);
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

% Threshold based on peak-to-peak
peak_to_peak_amp = max(sig) - min(sig);
thresh_amp = par.ThreshFrac * peak_to_peak_amp;

% peak index on absolute signal
[~, peak_idx] = max(abs(sig));

sustain_pts = ceil(par.SustainMs / dt);

% --- Interpolated onset ---
onset_time = NaN;
for j = peak_idx:-1:sustain_pts
    window = abs(sig(j - sustain_pts + 1 : j));
    if all(window < thresh_amp)
        k = j + 1;
        if k <= length(sig) - 1
            y0 = abs(sig(k-1));
            y1 = abs(sig(k));
            if y1 ~= y0
                frac = (thresh_amp - y0) / (y1 - y0);
                onset_time = (k - 1)*dt + frac*dt;
            else
                onset_time = k*dt;
            end
        else
            onset_time = k*dt;
        end
        break;
    end
end

% --- Interpolated offset ---
offset_time = NaN;
for j = peak_idx:(length(sig) - sustain_pts)
    window = abs(sig(j : j + sustain_pts - 1));
    if all(window < thresh_amp)
        k = j - 1;
        if k >= 1
            y0 = abs(sig(k));
            y1 = abs(sig(k+1));
            if y1 ~= y0
                frac = (y0 - thresh_amp) / (y0 - y1);
                offset_time = k*dt + frac*dt;
            else
                offset_time = k*dt;
            end
        else
            offset_time = j*dt;
        end
        break;
    end
end

if isnan(onset_time) || isnan(offset_time) || offset_time <= onset_time
    return;
end

dur_ms   = offset_time - onset_time;
t_on_ms  = onset_time;
t_off_ms = offset_time;
end
