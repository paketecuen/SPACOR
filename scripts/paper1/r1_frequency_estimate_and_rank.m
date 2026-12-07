function r1_frequency_estimate_and_rank()
%R1_FREQUENCY_ESTIMATE_AND_RANK Two checks with the estimator without modification.
%
% 1) Estimated frequency.  Load of the degradation study with the supply at
%    50.05, 50.2, and 50.5 Hz.  The estimator is run with the nominal
%    frequency (50 Hz) and with the frequency estimated from the phase drift
%    of the fundamental of v_ab between consecutive nominal cycles (Appendix).
% 2) Numerical rank with noise.  Single-frequency records of the study behind
%    Table IV (six-parameter models): fraction of windows with full rank,
%    fraction with positive parameters, and condition number (Section III-B).
%
% Run from the repository root:
%   matlab -batch "run('scripts/paper1/r1_frequency_estimate_and_rank.m')"
% Report: results/paper1/r1_frequency_estimate_and_rank.txt

outDir = paper1_setup();
fid = fopen(fullfile(outDir, 'r1_frequency_estimate_and_rank.txt'), 'w');
cleanup = onCleanup(@() fclose(fid));

%% 1) Estimated frequency
config = nv3_default_config();
config.duration = 0.8;
config.fs = 20000;
config.f0 = 50;
config.adaptiveHarmonics = true;
config.harmonicCandidates = [1 3 5 7 9 11 13];
config.activeThreshold = 1e-3;
config.conditionLimit = 1e8;
base = struct('model', 'delta_parallel_glc', 'noiseSnrDb', Inf, 'randomSeed', 11);
base.vabComponents = [100, 1, 0.00; 8, 5, 0.40; 4, 7, -1.00];
base.vbcComponents = [92, 1, -2.18; 6, 5, -0.75; 3, 7, 1.15];
emit(fid, '1) Supply away from the nominal frequency, one-cycle windows\n');
emit(fid, '%-8s %-5s | %10s | %10s %10s | %10s %10s\n', 'f (Hz)', 'SNR', 'f estim.', ...
    'err 50 Hz', 'pow.res.', 'err f est.', 'pow.res.');
for snr = [Inf 60 40]
    for f = [50.05 50.2 50.5]
        opts = base;
        opts.f0 = f;
        opts.noiseSnrDb = snr;
        data = nv3_synthetic_delta_parallel_case(config, opts);
        fest = estimate_frequency(data.vab, config.fs, 50);
        e = zeros(1, 2); p = zeros(1, 2);
        f0s = [50, fest];
        for k = 1:2
            r = nv3_identify_three_wire_windowed(data, config, struct('model', 'delta_parallel_glc', ...
                'windowCycles', 1, 'hopCycles', 0.1, 'adaptiveHarmonics', true, 'f0', f0s(k)));
            mask = isfinite(r.summary.RelativeError) & r.summary.Truth > 0;
            e(k) = max(r.summary.RelativeError(mask));
            p(k) = r.summary.Properties.UserData.MedianPowerResidual;
        end
        emit(fid, '%-8.2f %-5g | %10.5f | %10.2e %10.2e | %10.2e %10.2e\n', f, snr, fest, e(1), p(1), e(2), p(2));
    end
end

%% 2) Numerical rank with noise
config = nv3_default_config();
emit(fid, '\n2) Single-frequency records of the study behind Table IV (6 parameters)\n');
emit(fid, '%-18s %-4s %-5s | %8s %8s %8s %10s %10s\n', 'model', 'SNR', 'cyc.', 'rank6', ...
    'passive', 'cover.', 'kappa med', 'kappa max');
for model = {'delta_parallel_gl', 'wye_series_rl'}
    for snr = [Inf 60 40]
        for wc = [0.5 1 2]
            opts = struct('noiseSnrDb', snr);
            if strcmp(model{1}, 'delta_parallel_gl')
                opts.vabComponents = [100, 1, 0.00];
                opts.vbcComponents = [92, 1, -2.18];
                data = nv3_synthetic_delta_parallel_case(config, opts);
            else
                opts.iaComponents = [10.0, 1, 0.10];
                opts.ibComponents = [8.0, 1, -2.05];
                data = nv3_synthetic_wye_series_case(config, opts);
            end
            r = nv3_identify_three_wire_windowed(data, config, struct('harmonics', 'adaptive', ...
                'windowCycles', wc, 'hopCycles', 0.1));
            full = r.windows.Rank >= 6;
            k = r.windows.ConditionNumber(full & isfinite(r.windows.ConditionNumber));
            if isempty(k), k = NaN; end
            emit(fid, '%-18s %-4g %-5g | %8.3f %8.3f %8.3f %10.2e %10.2e\n', model{1}, snr, wc, mean(full), ...
                mean(r.windows.Passive > 0), r.summary.Properties.UserData.ValidCoverage, median(k), max(k));
        end
    end
end
end

function f = estimate_frequency(x, fs, fnom)
% Frequency from the phase drift of the fundamental between nominal cycles.
spc = round(fs / fnom);
nb = floor(numel(x) / spc);
b = reshape(x(1:nb * spc), spc, nb);
c = fft(b);
ph = unwrap(angle(c(2, :)));
p = polyfit(0:nb - 1, ph, 1);
f = fs / spc * (1 + p(1) / (2 * pi));
end

function emit(fid, varargin)
fprintf(1, varargin{:});
fprintf(fid, varargin{:});
end
