function r1_baseline_delay_basis_tests()
%R1_BASELINE_DELAY_BASIS_TESTS Baseline checks, delay sweep, and basis mismatch.
%
% Uses the windowed estimator of matlab/legacy/runtime/three_wire_validation
% without modification.
%
%   0) Baseline checks of Table III (same cases as run_three_wire_smoke_campaign).
%   1) Two configurations of the degradation study (clean and 50 us delay).
%   2) Sweep of the delay of the current channels (Section IV-B).
%   3) Components outside the harmonic basis and frequency deviation (Appendix).
%
% Run from the repository root:
%   matlab -batch "run('scripts/paper1/r1_baseline_delay_basis_tests.m')"
% Report: results/paper1/r1_baseline_delay_basis_tests.txt

outDir = paper1_setup();
fid = fopen(fullfile(outDir, 'r1_baseline_delay_basis_tests.txt'), 'w');
cleanup = onCleanup(@() fclose(fid));
say = @(varargin) emit(fid, varargin{:});

%% 0) Table III
say('0) Table III (cases of run_three_wire_smoke_campaign, 0.5-cycle windows)\n');
config = nv3_default_config();
cases = {
    'Delta clean', @() nv3_synthetic_delta_parallel_case(config, struct('noiseSnrDb', Inf));
    'Delta 60 dB', @() nv3_synthetic_delta_parallel_case(config, struct('noiseSnrDb', 60));
    'Wye clean',   @() nv3_synthetic_wye_series_case(config, struct('noiseSnrDb', Inf));
    'Wye 60 dB',   @() nv3_synthetic_wye_series_case(config, struct('noiseSnrDb', 60))};
header(say);
for k = 1:size(cases, 1)
    data = cases{k, 2}();
    r = nv3_identify_three_wire_windowed(data, config, struct('harmonics', 'adaptive', ...
        'windowCycles', config.windowCycles, 'hopCycles', config.hopCycles));
    row(say, cases{k, 1}, r);
end

%% Configuration of the degradation study (identical to the campaign)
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
idOpts = @(wc) struct('model', 'delta_parallel_glc', 'windowCycles', wc, ...
    'hopCycles', 0.1, 'adaptiveHarmonics', true, 'f0', 50);

%% 1) Two configurations of the degradation study
say('\n1) Degradation study, one-cycle windows (campaign: clean 2.45e-14; 50 us 0.3725)\n');
header(say);
data = nv3_synthetic_delta_parallel_case(config, base);
row(say, 'clean', nv3_identify_three_wire_windowed(data, config, idOpts(1)));
d50 = nv3_apply_measurement_degradation(data, struct('currentDelaySec', 50e-6));
row(say, 'delay 50 us', nv3_identify_three_wire_windowed(d50, config, idOpts(1)));

%% 2) Delay sweep
say('\n2) Sweep of the delay of the current channels, one-cycle windows\n');
header(say);
for snr = [Inf 60]
    for tau = [2 5 10 20 50] * 1e-6
        opts = base;
        opts.noiseSnrDb = snr;
        opts.randomSeed = 105;
        data = nv3_synthetic_delta_parallel_case(config, opts);
        data = nv3_apply_measurement_degradation(data, struct('currentDelaySec', tau));
        r = nv3_identify_three_wire_windowed(data, config, idOpts(1));
        row(say, sprintf('tau=%2.0f us, SNR=%g', tau * 1e6, snr), r);
    end
end

% Mechanism: i(t - tau) ~ i - tau di/dt.  Fraction of di/dt outside the space
% spanned by the regressors of the model (v, primitive of v, dv/dt per branch).
data = nv3_synthetic_delta_parallel_case(config, base);
c = data.clean;
z = zeros(size(c.vab));
X = [];
for term = {{c.vab, c.vbc, c.vca}, {c.qab, c.qbc, c.qca}, {c.dvab, c.dvbc, c.dvca}}
    f = term{1};
    X = [X, [f{1}, z, -f{3}; -f{1}, f{2}, z; z, -f{2}, f{3}]]; %#ok<AGROW>
end
dt = 1 / config.fs;
d = @(x) gradient(x, dt);
keep = 5:(numel(c.ia) - 4);
rows = [keep, keep + numel(c.ia), keep + 2 * numel(c.ia)];
y = [d(c.ia); d(c.ib); d(c.ic)];
res = y(rows) - X(rows, :) * (X(rows, :) \ y(rows));
say('   fraction of di/dt not explained by the regressors: %.3f (relative 2-norm)\n', ...
    norm(res) / norm(y(rows)));
say('   ratio ||tau di/dt|| / ||i|| for tau = 50 us: %.4f\n', ...
    50e-6 * norm(y(rows)) / norm([c.ia(keep); c.ib(keep); c.ic(keep)]));

%% 3) Components outside the basis and frequency deviation
say('\n3) Mismatch of the harmonic basis (candidates 1,3,...,13 of 50 Hz)\n');
header(say);
for wc = [1 2]
    for amp = [1 3]
        opts = base;                       % interharmonic of order 2.5 (125 Hz)
        opts.vabComponents = [base.vabComponents; amp, 2.5, 0.30];
        opts.vbcComponents = [base.vbcComponents; 0.9 * amp, 2.5, -1.70];
        data = nv3_synthetic_delta_parallel_case(config, opts);
        row(say, sprintf('interharm. 125 Hz %g%%, %g cyc.', amp, wc), ...
            nv3_identify_three_wire_windowed(data, config, idOpts(wc)));
    end
    opts = base;                           % 17th harmonic, outside the candidates
    opts.vabComponents = [base.vabComponents; 2, 17, 0.30];
    opts.vbcComponents = [base.vbcComponents; 1.8, 17, -1.70];
    data = nv3_synthetic_delta_parallel_case(config, opts);
    row(say, sprintf('17th harmonic 2%%, %g cyc.', wc), ...
        nv3_identify_three_wire_windowed(data, config, idOpts(wc)));
    for f = [50.05 50.2 50.5]              % supply at f, analysis assuming 50 Hz
        opts = base;
        opts.f0 = f;
        data = nv3_synthetic_delta_parallel_case(config, opts);
        row(say, sprintf('supply at %.2f Hz, %g cyc.', f, wc), ...
            nv3_identify_three_wire_windowed(data, config, idOpts(wc)));
    end
end
say('\nend\n');
end

function header(say)
say('   %-30s %8s %8s %10s %10s %10s %10s %8s\n', 'case', 'coverage', 'kappa', ...
    'eq.res.', 'pow.res.', 'max.err', 'p90.err', 'passive');
end

function row(say, name, r)
u = r.summary.Properties.UserData;
mask = isfinite(r.summary.RelativeError) & r.summary.Truth > 0;
err = sort(r.summary.RelativeError(mask));
if isempty(err)
    emax = NaN; e90 = NaN;
else
    emax = err(end);
    pos = 1 + (numel(err) - 1) * 0.9;
    e90 = err(floor(pos)) + (err(ceil(pos)) - err(floor(pos))) * (pos - floor(pos));
end
say('   %-30s %8.3f %8.2f %10.2e %10.2e %10.2e %10.2e %8.3f\n', name, ...
    u.ValidCoverage, u.MedianCondition, u.MedianEquationResidual, ...
    u.MedianPowerResidual, emax, e90, mean(r.windows.Passive > 0));
end

function emit(fid, varargin)
fprintf(1, varargin{:});
fprintf(fid, varargin{:});
end
