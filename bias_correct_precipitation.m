function [corrected_data] = bias_correct_precipitation(obs_data, gcm_hist, gcm_future, method)
% BIAS_CORRECT_PRECIPITATION Applies bias correction to GCM precipitation data
%
% Inputs:
%   obs_data    - Observed precipitation data (historical period) [n x 1] or [n x m]
%   gcm_hist    - GCM simulated precipitation for historical period [n x 1] or [n x m]
%   gcm_future  - GCM simulated precipitation for future period to be corrected [p x 1] or [p x m]
%   method      - Bias correction method ('QM' for Quantile Mapping, 'LS' for Linear Scaling)
%
% Output:
%   corrected_data - Bias-corrected future precipitation data

% Check input dimensions
if ~isequal(size(obs_data), size(gcm_hist))
    error('Observed and historical GCM data must have same dimensions');
end

% Convert all data to column vectors if they're matrices
if ~isvector(obs_data)
    [n, m] = size(obs_data);
    obs_data = reshape(obs_data, [], 1);
    gcm_hist = reshape(gcm_hist, [], 1);
    gcm_future = reshape(gcm_future, [], 1);
    is_matrix = true;
else
    is_matrix = false;
    m = 1;
end

% Remove NaN values (if any) by linear interpolation
obs_data = fillmissing(obs_data, 'linear');
gcm_hist = fillmissing(gcm_hist, 'linear');
gcm_future = fillmissing(gcm_future, 'linear');

% Apply selected bias correction method
switch upper(method)
    case 'QM'  % Quantile Mapping
        corrected_data = quantile_mapping(obs_data, gcm_hist, gcm_future);
        
    case 'LS'  % Linear Scaling
        corrected_data = linear_scaling(obs_data, gcm_hist, gcm_future);
        
    otherwise
        error('Unknown method. Choose "QM" for Quantile Mapping or "LS" for Linear Scaling');
end

% Reshape back to original dimensions if input was matrix
if is_matrix
    corrected_data = reshape(corrected_data, [], m);
end

end

%% Quantile Mapping function
function [corrected] = quantile_mapping(obs_data, gcm_hist, gcm_future) %XXXXXXXXXXXXXXXXXXXXXXXXx
% QUANTILE_MAPPING Applies quantile mapping bias correction
    
    % Parameters
    n_quantiles = 1000;  % Number of quantiles to use
    wet_threshold = 0.1; % Threshold for wet days (mm/day)
    
    % Separate wet and dry days for observed and historical GCM
    obs_wet = obs_data(obs_data >= wet_threshold);       %XXXXXXXXXXXXXXXXXXXXXXXXx
    gcm_hist_wet = gcm_hist(gcm_hist >= wet_threshold);
    gcm_future_wet = gcm_future(gcm_future >= wet_threshold);
    
    % Calculate empirical CDFs
    [f_obs, x_obs] = ecdf(obs_wet);
    [f_gcm_hist, x_gcm_hist] = ecdf(gcm_hist_wet);
    [f_gcm_future, x_gcm_future] = ecdf(gcm_future_wet);
    
    % Create interpolant functions
    F_obs_inv = griddedInterpolant(f_obs, x_obs, 'pchip', 'nearest');
%     F_gcm_hist = griddedInterpolant(x_gcm_hist, f_gcm_hist, 'pchip', 'nearest'); % ?????????????????
    F_gcm_hist = griddedInterpolant(f_gcm_hist, x_gcm_hist, 'pchip', 'nearest'); % ?????????????????

    % Apply quantile mapping to future GCM wet days
    corrected_wet = zeros(size(gcm_future_wet));
    for i = 1:length(gcm_future_wet)
        % Get the quantile in GCM future distribution
        q = F_gcm_hist(gcm_future_wet(i));
        
        % Find corresponding value in observed distribution
        corrected_wet(i) = F_obs_inv(q);
    end
    
    % Handle dry days (below threshold)
    corrected = zeros(size(gcm_future));
    wet_days = gcm_future >= wet_threshold;
    corrected(wet_days) = corrected_wet;
    corrected(~wet_days) = 0; % Set dry days to zero
    
    % Ensure no negative values
    corrected = max(corrected, 0);
end

%% Linear Scaling function
function [corrected] = linear_scaling(obs, gcm_hist, gcm_future)
% LINEAR_SCALING Applies simple linear scaling bias correction
    
    % Calculate monthly scaling factors (assuming data is monthly)
    % If daily data, you would need to group by month first
    
    obs_mean = mean(obs, 'omitnan');
    gcm_hist_mean = mean(gcm_hist, 'omitnan');
    
    % Scaling factor
    scaling_factor = obs_mean / gcm_hist_mean;
    
    % Apply scaling to future data
    corrected = gcm_future * scaling_factor;
    
    % Ensure no negative precipitation
    corrected = max(corrected, 0);
end