%% Photocurrent of an optically pumped sample against pump power
% One CSV file of current against time per pump power. The power is read from the file name
% (100mW.csv, 1_5W.csv, no-laser.csv) and the files without laser give the baseline.
% Writes powerSweep_summary.csv, regime_fits.csv and photocurrent_vs_power.png into the data folder.
%
% Needs the Signal Processing Toolbox. The default folder holds the synthetic traces that
% "python make_synthetic_scans.py" writes: a photocurrent that grows with P up to 1 W and with
% sqrt(P) above, on 1 nA of dark current.
clear; close all; clc

%% Settings
dataDir         = 'synthetic/photocurrent';
transientFrac   = 0.30;     % first part of every trace, left out because the current still settles
signFlip        = false;    % true for a negative photocurrent
PmaxFit         = 4.0;      % W, upper limit of the second fit with a single line
winPts          = 9;        % points in the sliding window for the local slope (odd)
maxRegimes      = 3;
minPtsPerRegime = 8;
titleText       = 'Synthetic traces';

%% Mean and standard deviation of the settled current in every file
files = dir(fullfile(dataDir, '*.csv'));
rows = cell(0, 4);
for i = 1:numel(files)
    P = power_from_name(files(i).name);
    if isnan(P), continue, end                      % no power in the name, such as regime_fits.csv
    I = read_current(fullfile(dataDir, files(i).name));
    I(abs(I) > 9e36) = NaN;                         % the source meter writes 9.9e37 on overflow
    I = I(max(1, round(transientFrac*numel(I))):end);
    rows(end+1, :) = {files(i).name, P, mean(I, 'omitnan'), std(I, 'omitnan')}; %#ok<SAGROW>
end
if isempty(rows), error('No CSV file with a power in its name in %s', dataDir), end
summary = sortrows(cell2table(rows, 'VariableNames', {'File', 'Power_W', 'I_mean_A', 'I_std_A'}), 'Power_W');

%% Subtract the baseline
dark = summary.Power_W == 0;
if any(dark)
    baseMean = mean(summary.I_mean_A(dark));
    % scatter between the dark files and noise within them
    baseStd = sqrt(std(summary.I_mean_A(dark))^2 + mean(summary.I_std_A(dark))^2);
else
    warning('No file without laser, so no baseline is subtracted.')
    baseMean = 0; baseStd = 0;
end
summary.Baseline_mean_A(:) = baseMean;
summary.Baseline_std_A(:) = baseStd;
summary.Iphoto_mean_A = summary.I_mean_A - baseMean;
summary.Iphoto_std_A = sqrt(summary.I_std_A.^2 + baseStd^2);
writetable(summary, fullfile(dataDir, 'powerSweep_summary.csv'))

%% Power law I = A*P^slope, fitted as a straight line in log-log scale
y = summary.Iphoto_mean_A;
if signFlip, y = -y; end
positive = summary.Power_W > 0 & y > 0;
P = summary.Power_W(positive);
y = y(positive);
[slopeAll, Aall, R2all] = power_law(P, y);
[slopeLow, ~, R2low] = power_law(P(P <= PmaxFit), y(P <= PmaxFit));
fprintf('one line, all %d powers: slope %.3f, R^2 %.3f\n', numel(P), slopeAll, R2all)
fprintf('one line, %d powers up to %g W: slope %.3f, R^2 %.3f\n', sum(P <= PmaxFit), PmaxFit, slopeLow, R2low)

%% Local slope in a sliding window, and a line for each range of powers with its own slope (regime)
% The R^2 of a single line can be close to 1 although the slope changes, so the local slope decides.
if numel(P) < max(10, winPts), error('The local slope needs at least 10 powers.'), end
half = floor(winPts/2);
slope = zeros(size(P));
for i = 1:numel(P)
    window = max(1, i - half):min(numel(P), i + half);
    slope(i) = power_law(P(window), y(window));
end
changes = findchangepts(movmedian(slope, 3), 'MaxNumChanges', maxRegimes - 1, 'Statistic', 'rms');
first = 1;                                          % first point of every regime
for c = changes(:)'
    if c - first(end) >= minPtsPerRegime && numel(P) + 1 - c >= minPtsPerRegime
        first(end+1) = c; %#ok<SAGROW>
    end
end
last = [first(2:end) - 1, numel(P)];

regimes = table();
for r = 1:numel(first)
    k = first(r):last(r);
    [s, A, R2] = power_law(P(k), y(k));
    regimes = [regimes; table(r, P(k(1)), P(k(end)), numel(k), s, log10(A), R2, 'VariableNames', ...
        {'Regime', 'Pmin_W', 'Pmax_W', 'N', 'Slope', 'Intercept', 'R2'})]; %#ok<AGROW>
end
disp(regimes)
writetable(regimes, fullfile(dataDir, 'regime_fits.csv'))

%% Figure
blue = [0 114 178]/255; orange = [213 94 0]/255;
figure('Color', 'w', 'Position', [100 100 1200 400])

subplot(1, 3, 1)
errorbar(summary.Power_W, summary.Iphoto_mean_A*1e6, summary.Iphoto_std_A*1e6, 'o-', 'Color', blue)
xlabel('Pump power (W)'); ylabel('Photocurrent (\muA)'); title('Baseline subtracted')

subplot(1, 3, 2)
loglog(P, y, 'o', 'Color', blue, 'DisplayName', 'data'); hold on
loglog(P, Aall*P.^slopeAll, '--', 'Color', [0.55 0.55 0.55], ...
    'DisplayName', sprintf('one line, slope %.2f', slopeAll))
for r = 1:numel(first)
    k = first(r):last(r);
    loglog(P(k), 10^regimes.Intercept(r)*P(k).^regimes.Slope(r), '-', 'Color', orange, 'LineWidth', 1.8, ...
        'DisplayName', sprintf('regime %d, slope %.2f', r, regimes.Slope(r)))
end
xlabel('Pump power (W)'); ylabel('Photocurrent (A)'); title('Log-log fits')
legend('Location', 'northwest', 'Box', 'off')

subplot(1, 3, 3)
semilogx(P, slope, 'o-', 'Color', blue); hold on
for k = first(2:end), xline(P(k), '--'), end
xlabel('Pump power (W)'); ylabel('Local slope'); title(sprintf('Slope over %d points', winPts))

sgtitle(titleText)
save_figure(fullfile(dataDir, 'photocurrent_vs_power.png'))

%% Functions
function P = power_from_name(name)
% Pump power in W. An underscore between digits is a decimal point: 1_5W.csv is 1.5 W.
name = lower(name);
if contains(name, {'no-laser', 'no laser', 'nolaser'})
    P = 0;
    return
end
% The number must not follow a letter, so sample2_100mW.csv is 100 mW.
token = regexp(name, '(?<![a-z\d])(\d+(?:[._]\d+)?)\s*(m?)w', 'tokens', 'once');
if isempty(token)
    P = NaN;
    return
end
P = str2double(strrep(token{1}, '_', '.'));
if ~isempty(token{2}), P = P/1000; end
end

function I = read_current(file)
% Column "Reading" of a source meter export, which has lines with settings above the column titles.
titles = find(startsWith(readlines(file), "Reading,"), 1);
if isempty(titles), error('No line that starts with "Reading," in %s', file), end
data = readtable(file, 'NumHeaderLines', titles - 1, 'VariableNamingRule', 'preserve');
I = data.Reading;
end

function [slope, A, R2] = power_law(P, y)
% Least-squares line through log10(y) against log10(P).
x = log10(P); z = log10(y);
c = polyfit(x, z, 1);
slope = c(1);
A = 10^c(2);
R2 = 1 - sum((z - polyval(c, x)).^2)/sum((z - mean(z)).^2);
end
