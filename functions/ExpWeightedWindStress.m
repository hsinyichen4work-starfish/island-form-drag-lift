function tau_exp = ExpWeightedWindStress(jt, tau, k)
%EXPWEIGHTEDWINDSTRESS Exponentially weighted average wind stress.
%
%   tau_exp = ExpWeightedWindStress(jt, tau, k)
%
%   Inputs:
%       jt  - time in days
%       tau - wind stress [N/m^2]
%       k   - exponential decay timescale [days]
%
%   Output:
%       tau_exp - exponentially weighted average wind stress [N/m^2]
%
%   The weighting emphasizes recent wind stress:
%
%       weight = exp((t' - t) / k)
%
%   where t' <= t.

    if nargin < 3
        k = 8;   % default decay timescale [days]
    end

    % Convert time and decay scale to seconds
    sz  = size(tau);
    jt  = jt(:)';  tau = tau(:)';   % force rows (column time input gave an i-by-i matrix)
    jts = jt .* 24 .* 60 .* 60;
    ks  = k  .* 24 .* 60 .* 60;

    % Assume approximately uniform time interval
    dt = mean(diff(jts), "omitnan");

    tau_exp = NaN(size(tau));

    for i = 1:length(jt)

        weights = exp((jts(1:i) - jts(i)) ./ ks);

        numerator = sum(tau(1:i) .* weights .* dt, "omitnan");
        denominator = sum(weights .* dt, "omitnan");

        tau_exp(i) = numerator ./ denominator;

    end
    tau_exp = reshape(tau_exp, sz);

end