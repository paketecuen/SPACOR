function r1_prediction_test()
%R1_PREDICTION_TEST Prediction of the response to a different excitation (Section IV-B).
%
% Record A: excitation of the studies of the paper, with noise.  The
% equivalent is identified with the windowed estimator, without modification,
% and the median of the parameters is taken.
% Record B: another unbalance, other amplitudes and phases of the fifth and
% seventh harmonics, and an eleventh harmonic that is absent from A.
% Record B': B without the eleventh harmonic.
% The response in B is predicted with the circuit identified in A and is
% compared with that of the true circuit (without noise).
% Control: admittances (delta) or impedances (wye) per phase and harmonic,
% referred to the virtual neutral, measured in record A.
%
% Run from the repository root:
%   matlab -batch "run('scripts/paper1/r1_prediction_test.m')"
% Report: results/paper1/r1_prediction_test.txt

outDir = paper1_setup();
fid = fopen(fullfile(outDir, 'r1_prediction_test.txt'), 'w');
say = @(varargin) emit(fid, varargin{:});

config = nv3_default_config();
config.duration = 0.8;
config.fs = 20000;
config.f0 = 50;
config.adaptiveHarmonics = true;
config.harmonicCandidates = [1 3 5 7 9 11 13];
config.activeThreshold = 1e-3;
config.conditionLimit = 1e8;

% Excitations.  Rows: [amplitude, harmonic, phase].
dA = {[100, 1, 0.00; 8, 5, 0.40; 4, 7, -1.00], [92, 1, -2.18; 6, 5, -0.75; 3, 7, 1.15]};
dB = {[93, 1, 0.20; 3, 5, 1.90; 6, 7, 0.50; 2, 11, -0.40], [104, 1, -1.90; 9, 5, 0.30; 2, 7, -2.00; 3, 11, 1.00]};
yA = {[10.0, 1, 0.10; 0.90, 5, -0.30; 0.45, 7, 1.20], [8.0, 1, -2.05; 0.70, 5, 0.85; 0.25, 7, -1.40]};
yB = {[9.0, 1, 0.30; 0.40, 5, 1.20; 0.70, 7, 0.40; 0.25, 11, -0.50], [11.0, 1, -1.85; 0.90, 5, 0.20; 0.30, 7, -1.90; 0.30, 11, 0.90]};

cases = {
    'delta_parallel_gl',  'Delta parallel RL (Table IV)',   dA, dB;
    'delta_parallel_glc', 'Delta parallel RLC (Fig. 14)',   dA, dB;
    'wye_series_rl',      'Wye series RL (Table IV)',       yA, yB};
% The wye series RLC family is not available in the windowed estimator
% (only wye_series_rl), so it is not part of this test.

say('Prediction with a different excitation. Parameters: median of the windows in record A.\n');
say('par.err.: maximum parameter error. circ.: circuit identified in A. phase: admittances or\n');
say('impedances per phase and harmonic (virtual neutral) measured in A. B'': B without the 11th harmonic.\n');
say('Error: norm of the error of the three line currents (delta) or line voltages (wye)\n');
say('divided by the norm of the true ones.\n\n');
say('%-34s %4s %5s | %9s %8s | %9s %9s | %9s %9s\n', 'load', 'SNR', 'cyc.', ...
    'par.err.', 'cover.', 'circ. B', 'phase B', 'circ. B''', 'phase B''');

for c = 1:size(cases, 1)
    model = cases{c, 1};
    delta = startsWith(model, 'delta');
    excA = cases{c, 3};
    excB = cases{c, 4};
    excB2 = {excB{1}(1:3, :), excB{2}(1:3, :)};
    for snr = [Inf 60 40]
        dataA = generate(config, model, delta, excA, snr, 105, struct());
        for wc = [0.5 1 2]
            r = nv3_identify_three_wire_windowed(dataA, config, struct('model', model, ...
                'windowCycles', wc, 'hopCycles', 0.1, 'adaptiveHarmonics', true, 'f0', 50));
            u = r.summary.Properties.UserData;
            est = struct();
            for k = 1:height(r.summary)
                est.(r.summary.Parameter{k}) = r.summary.Median(k);
            end
            mask = isfinite(r.summary.RelativeError) & r.summary.Truth > 0;
            epar = max(r.summary.RelativeError(mask));
            res = zeros(1, 4);
            exc = {excB, excB2};
            for e = 1:2
                ref = generate(config, model, delta, exc{e}, Inf, 1, struct());
                pre = generate(config, model, delta, exc{e}, Inf, 1, est);
                res(2 * e - 1) = relerror(response(pre, delta), response(ref, delta));
                res(2 * e) = relerror(perphase(dataA, ref, delta, config), response(ref, delta));
            end
            say('%-34s %4g %5.2g | %9.2e %8.3f | %9.2e %9.2e | %9.2e %9.2e\n', cases{c, 2}, snr, wc, ...
                epar, u.ValidCoverage, res(1), res(2), res(3), res(4));
        end
    end
    say('\n');
end
say('end\n');
fclose(fid);
end

function data = generate(config, model, delta, exc, snr, seed, truth)
opts = struct('model', model, 'noiseSnrDb', snr, 'randomSeed', seed);
if ~isempty(fieldnames(truth))
    opts.truth = truth;
end
if delta
    opts.vabComponents = exc{1};
    opts.vbcComponents = exc{2};
    data = nv3_synthetic_delta_parallel_case(config, opts);
else
    opts.iaComponents = exc{1};
    opts.ibComponents = exc{2};
    data = nv3_synthetic_wye_series_case(config, opts);
end
end

function y = response(data, delta)
% Response without noise: line currents (delta) or line voltages (wye).
if delta
    y = [data.clean.ia; data.clean.ib; data.clean.ic];
else
    y = [data.clean.vab; data.clean.vbc; data.clean.vca];
end
end

function e = relerror(y, ref)
e = norm(y - ref) / norm(ref);
end

function y = perphase(dataA, dataB, delta, config)
% Description per phase and harmonic referred to the virtual neutral, measured in A
% (with its noise) and applied to the excitation of B.  The harmonics that are not
% in A are not predicted.
n = numel(dataA.t);
cycle = round(config.fs / config.f0);
assert(mod(n, cycle) == 0, 'The record does not contain an integer number of cycles');
k = n / cycle;                         % harmonic h is at index h*k+1
h = 1:13;
idx = h * k + 1;
[vA, iA] = phasors(dataA.vab, dataA.vbc, dataA.vca, dataA.ia, dataA.ib, dataA.ic, idx);
[vB, iB] = phasors(dataB.clean.vab, dataB.clean.vbc, dataB.clean.vca, ...
    dataB.clean.ia, dataB.clean.ib, dataB.clean.ic, idx);
t = dataB.t(:);
w = 2 * pi * config.f0 * h;
y = [];
if delta
    % i_x = Y_x v_xn'
    pred = zeros(n, 3);
    for x = 1:3
        ok = abs(vA(:, x)) > 1e-3 * max(abs(vA(:, x)));
        Y = zeros(numel(h), 1);
        Y(ok) = iA(ok, x) ./ vA(ok, x);
        pred(:, x) = waveform(Y .* vB(:, x), w, t);
    end
    y = [pred(:, 1); pred(:, 2); pred(:, 3)];
else
    % v_xn' = Z_x i_x ; line voltages by difference
    vf = zeros(n, 3);
    for x = 1:3
        ok = abs(iA(:, x)) > 1e-3 * max(abs(iA(:, x)));
        Z = zeros(numel(h), 1);
        Z(ok) = vA(ok, x) ./ iA(ok, x);
        vf(:, x) = waveform(Z .* iB(:, x), w, t);
    end
    y = [vf(:, 1) - vf(:, 2); vf(:, 2) - vf(:, 3); vf(:, 3) - vf(:, 1)];
end
end

function [v, i] = phasors(vab, vbc, vca, ia, ib, ic, idx)
% Harmonic phasors of the voltages referred to the virtual neutral and of the currents.
n = numel(vab);
F = @(x) 2 * subsref(fft(x(:)) / n, struct('type', '()', 'subs', {{idx}}));
Vab = F(vab); Vbc = F(vbc); Vca = F(vca);
v = [(Vab - Vca) / 3, (Vbc - Vab) / 3, (Vca - Vbc) / 3];
i = [F(ia), F(ib), F(ic)];
end

function x = waveform(c, w, t)
x = real(exp(1j * t * w) * c(:));
end

function emit(fid, varargin)
fprintf(varargin{:});
fprintf(fid, varargin{:});
end
