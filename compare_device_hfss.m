%% Transmission of a patterned sample before and after annealing, compared with an HFSS conductivity sweep
% Needs the Signal Processing Toolbox. The default files are the synthetic ones that
% "python make_synthetic_scans.py" writes: a thin conducting film on a slab, with 500,000 S/m before
% and 1,000,000 S/m after annealing, and a sweep over 500,000, 750,000 and 1,000,000 S/m.
clear; close all; clc

%% Files and settings
folder    = 'synthetic';
airFile   = 'air.txt';
scanFiles = {'film_before.txt', 'film_after.txt'};
scanNames = {'before annealing', 'after annealing'};
sweepFile = 'film_sweep.csv';       % HFSS export: conductivity (S/m), frequency (THz), |t|
fringe    = 100;                    % GHz, fringe spacing c/(2*n*d) of the slab
band      = [210 990];              % GHz, where scan and sweep are compared
titleText = 'Synthetic film on a slab';

colors = [0 114 178; 213 94 0; 0 158 115; 204 121 167; 230 159 0; 86 180 233; 140 140 140]/255;

%% Measured transmission, smoothed over 50 points (2 GHz)
for i = 1:2
    [f{i}, T{i}] = envelope_ratio(fullfile(folder, airFile), fullfile(folder, scanFiles{i})); %#ok<SAGROW>
    T{i} = movmean(T{i}, 50); %#ok<SAGROW>
end

%% Sweep
sweep = readmatrix(fullfile(folder, sweepFile));
sigma = unique(sweep(:, 1));
for k = 1:numel(sigma)
    rows = sweep(:, 1) == sigma(k);
    fSweep{k} = sweep(rows, 2)*1000; %#ok<SAGROW>
    TSweep{k} = sweep(rows, 3); %#ok<SAGROW>
end

%% Closest conductivity for each scan
% A flat line at the mean transmission is the comparison: an rms difference means little if a flat
% line does as well.
best = zeros(1, 2);
for i = 1:2
    in = f{i} > band(1) & f{i} < band(2);
    difference = zeros(size(sigma));
    for k = 1:numel(sigma)
        misfit = T{i}(in) - interp1(fSweep{k}, TSweep{k}, f{i}(in));
        difference(k) = rms(misfit);
        fprintf('%s, sweep at %d S/m: difference rms %.3f, mean %+.3f\n', scanNames{i}, sigma(k), ...
            difference(k), mean(misfit))
    end
    [~, best(i)] = min(difference);
    fprintf('%s: closest is %d S/m, rms %.3f. A flat line gives %.3f\n\n', scanNames{i}, ...
        sigma(best(i)), min(difference), std(T{i}(in), 1))
end

%% Mean transmission in steps of 100 GHz
edges = 100*round(band/100);
for low = edges(1):100:edges(2) - 100
    means = cellfun(@(f, T) mean(T(f >= low & f < low + 100)), f, T);
    fprintf('%d-%d GHz: %s %.3f, %s %.3f, change %+.3f\n', low, low + 100, scanNames{1}, means(1), ...
        scanNames{2}, means(2), means(2) - means(1))
end

%% Figure 1: both scans, each with its closest sweep curve
figure('Color', 'w', 'Position', [100 100 860 500]); hold on; box on; grid on
for i = 1:2
    plot(f{i}, T{i}, 'Color', colors(i, :), 'DisplayName', scanNames{i})
    plot(fSweep{best(i)}, TSweep{best(i)}, '--', 'Color', colors(i, :)*0.6, 'LineWidth', 1.8, ...
        'DisplayName', sprintf('sweep, %d S/m', sigma(best(i))))
end
xlabel('Frequency (GHz)'); ylabel('Transmission |t| (field)'); title(titleText)
legend('Location', 'northoutside', 'NumColumns', 2)
save_figure(fullfile(folder, 'device_and_sweep.png'))

%% Figure 2: averaged over one fringe, the level of the second scan against every conductivity
average = @(f, T) movmean(T, round(fringe/mean(diff(f))), 'Endpoints', 'fill');
figure('Color', 'w', 'Position', [100 100 860 500]); hold on; box on; grid on
plot(f{2}, average(f{2}, T{2}), 'k', 'LineWidth', 1.8, 'DisplayName', scanNames{2})
for k = 1:numel(sigma)
    color = colors(mod(k - 1, size(colors, 1)) + 1, :);
    plot(fSweep{k}, average(fSweep{k}, TSweep{k}), '--', 'Color', color, 'LineWidth', 1.8, ...
        'DisplayName', sprintf('sweep, %d S/m', sigma(k)))
end
xlabel('Frequency (GHz)'); ylabel('Transmission |t|, fringe average'); title(titleText)
legend('Location', 'northoutside', 'NumColumns', 2)
save_figure(fullfile(folder, 'device_and_sweep_average.png'))
