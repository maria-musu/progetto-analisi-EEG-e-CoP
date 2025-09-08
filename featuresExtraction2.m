function [Higuchi, output_lnLk] = featuresExtraction2(segments, klin, kmax)
% Function for feature extraction
%
% INPUTS:
% segments : matrix of dimension NxM where N is the
% number of segments and M the length of the segment.
% klin : number of points to use for the linear fit (default is 6)
% kmax : maximum value of k for the HFD calculation (default is 18)
%
% OUTPUTS:
% Higuchi : vector of Higuchi Fractal Dimensions (one for each segment)
% output_lnLk : matrix of log L(k) values (one row for each segment)

% Set default values if not provided
if nargin < 2
    kmax = 18;
    klin = 6;
end

% Initialize output variables
Higuchi = NaN(size(segments, 1), 1);
output_lnLk = NaN(size(segments, 1), kmax); % Inizializzare output_lnLk correttamente

% Loop through each segment
for n = 1:size(segments, 1)
    % Calculate the Higuchi Fractal Dimension and ln(L(k)) values
    [HFD, lnk, lnLk] = hfd(segments(n, :), kmax);
    
    % Perform linear fit on the log-log plot of L(k) vs. k
    p = polyfit(lnk(1:klin), lnLk(1:klin), 1);
    
    % Higuchi Fractal Dimension is the slope of the linear fit
    Higuchi(n) = p(1);
    
    % Store the log L(k) values
    output_lnLk(n, :) = lnLk;
end
end