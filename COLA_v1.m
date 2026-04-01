N = 2000; NWindows = 10; alpha = 1; 
tc = linspace(0,1,NWindows+1); % Cutoff times
SB = (tc(2) - tc(1)) * alpha; % Stop width 
[Gn, Wn] = generalized_Gaussian_COLAWindows(N, tc, [SB 1e-6]); % stopband attenuation gs = 1e-6;
function [Gn, Wn] = generalized_Gaussian_COLAWindows(N, tcs, SBSpec)
    n = (0:N-1)'; a = 2; tc = tcs(2:end-1); 
    P = numel(tc); tmp = ones(N,1); gs = SBSpec(2); 
    Gn = zeros(N, P); Wn = zeros(N, P+1); 
    for i = 1:P
        tci = (N-1) * tc(i); 
        tsi = (N-1) * (tc(i) + SBSpec(1)); 
        m = round(log10(-log(gs)/log(sqrt(a))) / log10(tsi/tci)); 
        Gn(:,i) = exp(-((n / tci) .^ m) * log(sqrt(a)));
        if i == 1
            Wn(:, i) = Gn(:,i);
        else
            tmp = tmp .* (1 - prev_Gn); 
            Wn(:, i) = tmp .* Gn(:,i);
        end
        prev_Gn = Gn(:,i);
    end
    Wn(:, P+1) = tmp .* (1 - prev_Gn);
end
plot(Wn);