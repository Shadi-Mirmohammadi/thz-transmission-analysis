function [f, T, air, sample] = envelope_ratio(airFile, sampleFile)
% Field transmission |t| of a sample from two CW-THz scans: the height of the photocurrent fringes
% with the sample divided by their height without it.
%
% f is in GHz, on the frequencies of the air scan; air and sample are the two photocurrents in nA.

[f, air] = read_scan(airFile);
[fSample, sample] = read_scan(sampleFile);
common = f >= fSample(1) & f <= fSample(end);
if ~any(common)
    error('The air and sample scans have no frequencies in common.')
end
f = f(common);
air = air(common);
sample = interp1(fSample, sample, f, 'spline');     % linear would cut the tops of the fringes
T = fringe_height(sample) ./ fringe_height(air);
end

function height = fringe_height(current)
% Moving rms over 30 points (1.2 GHz at a step of 0.04 GHz). For a sine this is 1/sqrt(2) of the
% height, which cancels in the ratio. Both envelopes contain the mean current, their difference does not.
[upper, lower] = envelope(current, 30, 'rms');
height = (upper - lower) / 2;
end

function [f, current] = read_scan(file)
% Text file with one header line and two columns. Some scans run from high to low frequency.
data = sortrows(readmatrix(file, 'NumHeaderLines', 1));
f = data(:, 1);
current = data(:, 2);
end
