%% THz transmission of a sample from its scan and an air reference
% The transmission is the ratio of the two fringe envelopes (envelope_ratio.m).
% Needs the Signal Processing Toolbox. The default files are the synthetic scans that
% "python make_synthetic_scans.py" writes.
clear; close all; clc

%% Files
airFile    = 'synthetic/air.txt';
sampleFile = 'synthetic/slab.txt';
outName    = 'synthetic/slab';          % writes slab_transmission.csv and slab_transmission.png
titleText  = 'Synthetic slab';

%% Transmission
[f, T, air, sample] = envelope_ratio(airFile, sampleFile);
writetable(table(f, T, 'VariableNames', {'Frequency_GHz', 'Transmission'}), [outName '_transmission.csv'])

%% Figure
blue = [0 114 178]/255; orange = [213 94 0]/255; grey = [0.55 0.55 0.55];
figure('Color', 'w', 'Position', [100 100 860 640])

subplot(2, 1, 1); hold on; box on
plot(f, air, 'Color', grey)
plot(f, sample, 'Color', blue)
xlim(f([1 end]))
ylabel('THz photocurrent (nA)')
legend('air', 'sample', 'Orientation', 'horizontal')
title(titleText)

subplot(2, 1, 2); hold on; box on
plot(f, T, 'Color', blue)
plot(f, movmean(T, 50), 'Color', orange, 'LineWidth', 1.5)      % 50 points are 2 GHz
xlim(f([1 end])); ylim([0 1.3])
xlabel('Frequency (GHz)'); ylabel('Transmission |t| (field)')
legend('envelope ratio', 'moving mean', 'Orientation', 'horizontal')

save_figure([outName '_transmission.png'])
