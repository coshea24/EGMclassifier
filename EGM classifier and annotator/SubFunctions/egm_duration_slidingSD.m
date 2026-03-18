function [dur_ms, t_on_ms, t_off_ms, dbg] = egm_duration_slidingSD(signal, Fs, varargin)
%EGM_DURATION_SLIDINGSD Duration using sliding-window SD thresholding (Masjedi et al.).
%
%   [dur_ms, t_on_ms, t_off_ms] = egm_duration_slidingSD(signal, Fs)
%   [dur_ms, t_on_ms, t_off_ms, dbg] = egm_duration_slidingSD(..., 'Name', Value, ...)
%
%   Method (Masjedi-style):
%   1) Bandpass filter (default 30–250 Hz)
%   2) Sliding-window standard deviation (SD curve)
%   3) Threshold = SDThreshFrac * max(SD curve)  (default 0.15)
%   4) Onset  = first SD threshold crossing
%      Offset = last  SD threshold crossing
%      (sub-sample interpolation on SD curve)
%   5) Duration = offset - onset
%
%   Name–Value options
%   ------------------
%   'BandpassHz'    : default [30 250]
%   'FiltOrder'     : default 4
%   'SDWindowMs'    : default 40
%   'SDThreshFrac'  : default 0.15
%   'MinIslandMs'   : default 0
%   'BridgeGapMs'   : default 0
%   'ReturnDebug'   : default false
%   'DebugPlot'     : default false   % NEW: show debug figure
%   'DebugTitle'    : default ''      % NEW: optional title
%
%   Outputs
%   -------
%   dur_ms   : duration (ms)
%   t_on_ms  : onset time (ms)
%   t_off_ms : offset time (ms)
%   dbg      : struct (optional)

% -------------------- parse inputs --------------------
p = inputParser;
p.addRequired('signal', @(x)isvector(x) && ~isempty(x));
p.addRequired('Fs', @(x)isnumeric(x) && isscalar(x) && x>0);

p.addParameter('BandpassHz',    [30 250], @(x)isnumeric(x) && (isempty(x) || (isvector(x) && numel(x)==2)));
p.addParameter('FiltOrder',     4,        @(x)isnumeric(x) && isscalar(x) && x>=1);
p.addParameter('SDWindowMs',    40,       @(x)isnumeric(x) && isscalar(x) && x>0);
p.addParameter('SDThreshFrac',  0.15,     @(x)isnumeric(x) && isscalar(x) && x>0 && x<1);

p.addParameter('MinIslandMs',   0,        @(x)isnumeric(x) && isscalar(x) && x>=0);
p.addParameter('BridgeGapMs',   0,        @(x)isnumeric(x) && isscalar(x) && x>=0);
p.addParameter('ReturnDebug',   false,    @(x)islogical(x) && isscalar(x));

% NEW
p.addParameter('DebugPlot',     false,    @(x)islogical(x) && isscalar(x));
p.addParameter('DebugTitle',    '',       @(x)ischar(x) || isstring(x));
p.addParameter('DebugVerbosity', 0, @(x)isnumeric(x) && isscalar(x) && x>=0);
p.addParameter('DebugID', '', @(x)ischar(x) || isstring(x));



p.parse(signal, Fs, varargin{:});
par = p.Results;

x = signal(:)';  % row
dt_ms = 1000/Fs;
t_ms = (0:numel(x)-1) * dt_ms;

dur_ms = NaN; t_on_ms = NaN; t_off_ms = NaN;
dbg = struct();

if all(x == 0) || all(~isfinite(x))
    early_return("all_zero_or_nonfinite");
    if par.DebugPlot
        local_debug_plot(x, x, nan(size(x)), nan, false(size(x)), NaN, NaN, NaN, Fs, par, "all_zero_or_nonfinite");
    end
    return;
end


% -------------------- bandpass filter --------------------
x_filt = x;
didFilter = false;
if ~isempty(par.BandpassHz)
    nyq = Fs/2;
    lo = par.BandpassHz(1);
    hi = min(par.BandpassHz(2), 0.99*nyq);

    if isfinite(lo) && isfinite(hi) && lo > 0 && hi > lo
        [b,a] = butter(par.FiltOrder, [lo hi]/nyq, 'bandpass');
        if length(x_filt) > 3*max(length(a),length(b))
            x_filt = filtfilt(b,a, x_filt);
            didFilter = true;
        end
    end
end

% -------------------- sliding SD curve --------------------
N = max(3, round(par.SDWindowMs * Fs / 1000));
if mod(N,2)==0, N = N+1; end
halfN = floor(N/2);

win = ones(1,N);
sumx  = conv(x_filt, win, 'same');
sumx2 = conv(x_filt.^2, win, 'same');

mu = sumx / N;
var_pop = max(0, (sumx2 / N) - mu.^2);
sd = sqrt(var_pop * (N/(N-1)));   % sample SD

% mask unreliable edges
sd(1:halfN) = NaN;
sd(end-halfN+1:end) = NaN;

% -------------------- threshold --------------------
sd_max = max(sd, [], 'omitnan');
if ~isfinite(sd_max) || sd_max <= 0
    early_return("sd_max_invalid");
    if par.DebugPlot
        local_debug_plot(x, x_filt, sd, NaN, false(size(sd)), NaN, NaN, NaN, Fs, par, "sd_max_invalid");
    end
    return;
end


theta = par.SDThreshFrac * sd_max;
mask = isfinite(sd) & (sd >= theta);

% -------------------- optional cleanup --------------------
if par.BridgeGapMs > 0
    gapN = round(par.BridgeGapMs * Fs / 1000);
    mask = bridge_gaps_1d(mask, gapN);
end

if par.MinIslandMs > 0
    minN = round(par.MinIslandMs * Fs / 1000);
    mask = remove_short_islands_1d(mask, minN);
end

idx = find(mask);
if isempty(idx)
    early_return("no_suprathreshold");
    if par.DebugPlot
        local_debug_plot(x, x_filt, sd, theta, mask, NaN, NaN, NaN, Fs, par, "no_suprathreshold");
    end
    return;
end


k_on  = idx(1);
k_off = idx(end);

% -------------------- sub-sample interpolation --------------------
if k_on > 1 && isfinite(sd(k_on-1))
    y0 = sd(k_on-1); y1 = sd(k_on);
    frac = (theta - y0) / (y1 - y0);
    t_on_ms = (k_on-2)*dt_ms + frac*dt_ms;
else
    t_on_ms = (k_on-1)*dt_ms;
end

if k_off < length(sd) && isfinite(sd(k_off+1))
    y0 = sd(k_off); y1 = sd(k_off+1);
    frac = (y0 - theta) / (y0 - y1);
    t_off_ms = (k_off-1)*dt_ms + frac*dt_ms;
else
    t_off_ms = (k_off-1)*dt_ms;
end

if t_off_ms > t_on_ms
    dur_ms = t_off_ms - t_on_ms;
end

% -------------------- debug struct --------------------
if par.ReturnDebug
    dbg.x_raw   = x;
    dbg.x_filt  = x_filt;
    dbg.sd      = sd;
    dbg.theta   = theta;
    dbg.sd_max  = sd_max;
    dbg.mask    = mask;
    dbg.k_on    = k_on;
    dbg.k_off   = k_off;
    dbg.t_on_ms = t_on_ms;
    dbg.t_off_ms= t_off_ms;
    dbg.dur_ms  = dur_ms;
    dbg.didFilter = didFilter;
    dbg.N_sd = N;
    dbg.params = par;
end

% -------------------- debug plot --------------------
if par.DebugPlot
    local_debug_plot(x, x_filt, sd, theta, mask, t_on_ms, t_off_ms, dur_ms, Fs, par, '');
end

end

% ======================================================================
function mask_out = bridge_gaps_1d(mask_in, gapN)
mask_out = mask_in;
if gapN <= 0, return; end
mask = mask_in(:)';

d = diff([false mask false]);
starts = find(d==1);
ends   = find(d==-1)-1;

for r = 1:(numel(starts)-1)
    gap_len = starts(r+1) - ends(r) - 1;
    if gap_len > 0 && gap_len <= gapN
        mask_out(ends(r)+1:starts(r+1)-1) = true;
    end
end
end

function mask_out = remove_short_islands_1d(mask_in, minN)
mask_out = mask_in;
if minN <= 1, return; end
mask = mask_in(:)';

d = diff([false mask false]);
starts = find(d==1);
ends   = find(d==-1)-1;

for r = 1:numel(starts)
    if (ends(r) - starts(r) + 1) < minN
        mask_out(starts(r):ends(r)) = false;
    end
end
end

function local_debug_plot(x_raw, x_filt, sd, theta, mask, t_on_ms, t_off_ms, dur_ms, Fs, par, reason)
dt_ms = 1000/Fs;
t_ms = (0:numel(x_raw)-1)*dt_ms;

figName = "SlidingSD debug";
try
    if strlength(string(par.DebugTitle)) > 0
        figName = figName + " | " + string(par.DebugTitle);
    end
catch
end

figure('Name', figName, 'Color','w'); %#ok<FIGURE>
tl = tiledlayout(3,1,'Padding','compact','TileSpacing','compact');

% --- Signal ---
nexttile;
plot(t_ms, x_raw, 'k', 'LineWidth', 1); hold on;
plot(t_ms, x_filt, 'LineWidth', 1);
grid on;
xlabel('Time (ms)'); ylabel('mV');
lg = {'raw','filtered'};
titleStr = "Signal";
if strlength(string(reason)) > 0
    titleStr = titleStr + " (reason: " + string(reason) + ")";
end
title(titleStr, 'Interpreter','none');
legend(lg, 'Location','best');

% --- SD curve + threshold ---
nexttile;
plot(t_ms, sd, 'LineWidth', 1); hold on;
if isfinite(theta)
    yline(theta, '--', 'theta');
end
grid on;
xlabel('Time (ms)'); ylabel('SD (mV)');
title(sprintf('SD curve | SDWindowMs=%.2f | SDThreshFrac=%.3f', par.SDWindowMs, par.SDThreshFrac), 'Interpreter','none');

% --- Mask + detected times ---
nexttile;
maskPlot = double(mask);
maskPlot(~isfinite(maskPlot)) = 0;
plot(t_ms, maskPlot, 'LineWidth', 1); hold on;
ylim([-0.1 1.1]); grid on;
xlabel('Time (ms)'); ylabel('Suprathresh');
title('Suprathreshold mask & detected onset/offset', 'Interpreter','none');

if isfinite(t_on_ms)
    xline(t_on_ms, ':', 'on');
end
if isfinite(t_off_ms)
    xline(t_off_ms, ':', 'off');
end

sgtitleStr = "SlidingSD";
if isfinite(dur_ms)
    sgtitleStr = sgtitleStr + sprintf(' | dur=%.2f ms', dur_ms);
end
sgtitle(tl, sgtitleStr, 'Interpreter','none');
end

    function early_return(reasonStr)
        % Store reason
        if par.ReturnDebug
            dbg.reason = char(reasonStr);
        end

        % Print (only if requested)
        v = double(par.DebugVerbosity);
        if v >= 1
            id = string(par.DebugID);
            if strlength(id) > 0
                warning('[egm_duration_slidingSD] Early return (%s): %s', id, char(reasonStr));
            else
                warning('[egm_duration_slidingSD] Early return: %s', char(reasonStr));
            end
        end

        % Plot if requested
        if par.DebugPlot
            % Use whatever we have so far; caller should pass in best-known vars
            % (we'll call local_debug_plot from the return sites)
        end
    end

