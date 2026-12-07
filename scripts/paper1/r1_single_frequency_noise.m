function r1_single_frequency_noise()
%R1_SINGLE_FREQUENCY_NOISE Single-frequency record with noise and the rule of Eq. (32).
%
% Checks, with the windowed estimator without modification, whether a record
% that contains only the fundamental (insufficient rank for the nine-parameter
% delta parallel RLC model) is accepted by the observable rule of Eq. (32)
% when noise is added: coverage >= 0.80, power residual <= 0.05, and
% kappa <= 1e8.
%
% Run from the repository root:
%   matlab -batch "run('scripts/paper1/r1_single_frequency_noise.m')"
% Report: results/paper1/r1_single_frequency_noise.txt

outDir = paper1_setup();
fid = fopen(fullfile(outDir, 'r1_single_frequency_noise.txt'), 'w');
cleanup = onCleanup(@() fclose(fid));

config = nv3_default_config();
config.duration = 0.8;
config.fs = 20000;
config.f0 = 50;
config.adaptiveHarmonics = true;
config.harmonicCandidates = [1 3 5 7 9 11 13];
config.activeThreshold = 1e-3;
config.conditionLimit = 1e8;
base = struct('model', 'delta_parallel_glc', 'noiseSnrDb', Inf, 'randomSeed', 108);
base.vabComponents = [100, 1, 0.00];
base.vbcComponents = [92, 1, -2.18];

emit(fid, 'Delta parallel RLC (9 parameters) with a single-frequency voltage.\n');
emit(fid, '%-8s %-6s %-9s | %8s %8s %10s %10s %10s %10s %8s | %s\n', 'SNR', 'cyc.', 'harm.', ...
    'cover.', 'rank9', 'kappa', 'pow.res.', 'max.err', 'med.err', 'passive', 'rule');
for snr = [Inf 80 60 40]
    for wc = [0.5 1 2]
        opts = base;
        opts.noiseSnrDb = snr;
        data = nv3_synthetic_delta_parallel_case(config, opts);
        for hmode = {'adaptive', [1 3 5 7]}
            idOpts = struct('model', 'delta_parallel_glc', 'windowCycles', wc, 'hopCycles', 0.1);
            if ischar(hmode{1})
                idOpts.adaptiveHarmonics = true; label = 'adapt.';
            else
                idOpts.adaptiveHarmonics = false; idOpts.harmonics = hmode{1}; label = '1,3,5,7';
            end
            r = nv3_identify_three_wire_windowed(data, config, idOpts);
            u = r.summary.Properties.UserData;
            mask = isfinite(r.summary.RelativeError) & r.summary.Truth > 0;
            err = r.summary.RelativeError(mask);
            if isempty(err), emax = NaN; emed = NaN; else, emax = max(err); emed = median(err); end
            rule = u.ValidCoverage >= 0.80 && u.MedianCondition <= 1e8 && u.MedianPowerResidual <= 0.05;
            txt = 'reject';
            if rule, txt = 'ACCEPT'; end
            emit(fid, '%-8g %-6g %-9s | %8.3f %8.3f %10.2e %10.2e %10.2e %10.2e %8.3f | %s\n', snr, wc, label, ...
                u.ValidCoverage, mean(r.windows.Rank >= 9), median(r.windows.ConditionNumber(isfinite(r.windows.ConditionNumber))), ...
                u.MedianPowerResidual, emax, emed, mean(r.windows.Passive > 0), txt);
        end
    end
end
end

function emit(fid, varargin)
fprintf(1, varargin{:});
fprintf(fid, varargin{:});
end
