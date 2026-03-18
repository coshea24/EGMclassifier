function [dur_ms, t_on_ms, t_off_ms, t_com_ms] = egm_duration_state_machine( ...
    signal, Fs, varargin)
%EGM_DURATION_STATE_MACHINE Robust EGM duration via state-machine logic.
%
%   [dur_ms, t_on_ms, t_off_ms, t_com_ms] = egm_duration_state_machine(signal, Fs)
%
%   Inputs
%   -------
%   signal : vector
%       EGM trace (unipolar or bipolar), arbitrary length.
%   Fs     : scalar
%       Sampling frequency [Hz].
%
%   Name–Value options
%   ------------------
%   'MaxWindowMs' : default 100
%       Maximum analysis window in ms from the start of the signal.
%   'IsoFrac'     : default 0.2
%       Fraction used in iso threshold:
%       iso_thresh = P5 + IsoFrac*(P100 - P5), with P5 the 5th percentile
%       and P100 the max of |signal|.
%   'IsoPrct'     : default 5
%       Percentile used for lower iso reference (P5).
%   'NoisePrct'   : default 95
%       Percentile of |signal| in iso windows used as noise threshold.
%   'CNT_B_max'   : default 6
%   'CNT_C_max'   : default 6
%   'CNT_D_max'   : default 2
%       State-machine counters as in your script.
%
%   Outputs
%   -------
%   dur_ms   : duration (t_end - t_begin) in ms (NaN if detection fails)
%   t_on_ms  : onset time in ms (NaN if fail)
%   t_off_ms : offset time in ms (NaN if fail)
%   t_com_ms : time at 50% cumulative rectified area (centre of mass), ms
%
%   Notes
%   -----
%   - You should pass **filtered** EGMs here (as you did in the script).
%   - This is the same method you used for robust_bipolar_duration_map and
%     robust_unipolar_duration_map.

% ---------- Parse inputs ----------
p = inputParser;
p.addRequired('signal', @(x)isvector(x) && ~isempty(x));
p.addRequired('Fs', @(x)isnumeric(x) && isscalar(x) && x>0);
p.addParameter('MaxWindowMs', 100, @(x)isnumeric(x) && isscalar(x) && x>0);
p.addParameter('IsoFrac',     0.2,  @(x)isnumeric(x) && isscalar(x));
p.addParameter('IsoPrct',       5,  @(x)isnumeric(x) && isscalar(x));
p.addParameter('NoisePrct',    95,  @(x)isnumeric(x) && isscalar(x));
p.addParameter('CNT_B_max',     6,  @(x)isnumeric(x) && isscalar(x) && x>=1);
p.addParameter('CNT_C_max',     6,  @(x)isnumeric(x) && isscalar(x) && x>=1);
p.addParameter('CNT_D_max',     2,  @(x)isnumeric(x) && isscalar(x) && x>=1);
p.parse(signal, Fs, varargin{:});
par = p.Results;

signal = signal(:)';  % row vector
dt = 1000 / Fs;       % ms per sample
max_pts = min(length(signal), round(par.MaxWindowMs * Fs / 1000));

sig = signal(1:max_pts);
dur_ms   = NaN; 
t_on_ms  = NaN; 
t_off_ms = NaN; 
t_com_ms = NaN;

if all(sig == 0)
    return; % leave NaNs
end

% ---------- Step 1: Isoelectric window ----------
sig_abs = abs(sig);
P5   = prctile(sig_abs, par.IsoPrct);
P100 = max(sig_abs);
iso_thresh = P5 + par.IsoFrac * (P100 - P5);

active_mask = sig_abs > iso_thresh;
edges = diff([0, active_mask, 0]);
start_idx = find(edges == 1);
stop_idx  = find(edges == -1) - 1;

if isempty(start_idx) || isempty(stop_idx)
    return; % fail -> NaNs
end

signal_window = [start_idx(1), stop_idx(end)];
iso_before = 1:(start_idx(1)-1);
iso_after  = (stop_idx(end)+1):length(sig);

% ---------- Step 2: Activation complex / noise threshold ----------
noise_window_idx = [iso_before, iso_after];
if isempty(noise_window_idx)
    return; % no iso region available
end

noise_thresh = prctile(sig_abs(noise_window_idx), par.NoisePrct);

% absolute peak within activation window
[~, peak_idx_rel] = max(sig_abs(signal_window(1):signal_window(2)));
peak_idx = peak_idx_rel + signal_window(1) - 1;

% ---------- Step 3: state-machine to find tbegin and tend ----------
sig_rect = sig_abs;

CNT_B_max = par.CNT_B_max;
CNT_C_max = par.CNT_C_max;
CNT_D_max = par.CNT_D_max;

% Backwards (onset)
tbegin = NaN; state = 'A'; cnt = 0; gcnt = 0;
for j = peak_idx:-1:2
    val = sig_rect(j);
    switch state
        case 'A'
            if val < noise_thresh
                state = 'B'; cnt = 1;
            end
        case 'B'
            if val < noise_thresh
                cnt = cnt + 1;
                if cnt >= CNT_B_max
                    state = 'C';
                end
            else
                state = 'A';
            end
        case 'C'
            if val < noise_thresh
                cnt = cnt + 1;
                if cnt >= CNT_C_max
                    tbegin = j;
                    break;
                end
            else
                state = 'D'; gcnt = 1;
            end
        case 'D'
            if val >= noise_thresh
                gcnt = gcnt + 1;
                if gcnt >= CNT_D_max
                    tbegin = j;
                    break;
                end
            else
                state = 'A';
            end
    end
end

% Forwards (offset)
tend = NaN; state = 'A'; cnt = 0; gcnt = 0;
for j = peak_idx+1:length(sig_rect)-1
    val = sig_rect(j);
    switch state
        case 'A'
            if val < noise_thresh
                state = 'B'; cnt = 1;
            end
        case 'B'
            if val < noise_thresh
                cnt = cnt + 1;
                if cnt >= CNT_B_max
                    state = 'C';
                end
            else
                state = 'A';
            end
        case 'C'
            if val < noise_thresh
                cnt = cnt + 1;
                if cnt >= CNT_C_max
                    tend = j;
                    break;
                end
            else
                state = 'D'; gcnt = 1;
            end
        case 'D'
            if val >= noise_thresh
                gcnt = gcnt + 1;
                if gcnt >= CNT_D_max
                    tend = j;
                    break;
                end
            else
                state = 'A';
            end
    end
end

if isnan(tbegin) || isnan(tend) || tend <= tbegin
    return;
end

% ---------- Outputs ----------
dur_ms  = (tend - tbegin) * dt;
t_on_ms = tbegin * dt;
t_off_ms = tend * dt;

segment = sig_rect(tbegin:tend);
cum_area = cumsum(segment);
total_area = cum_area(end);
half_idx = find(cum_area >= 0.5 * total_area, 1, 'first');
t_com_ms = (tbegin - 1 + half_idx) * dt;
end
