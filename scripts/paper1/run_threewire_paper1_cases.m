function campaign = run_threewire_paper1_cases(saveMat)
%RUN_THREEWIRE_PAPER1_CASES Nine-case three-wire study of the paper.
%
% The campaign is paper-specific and is built on the public SPACOR API.  It
% generates nine three-wire loads with known physical parameters,
% characterizes them with spacor.threewire.characterize, in which the family
% of each window is selected among several candidates, and exports the
% summaries of the online material.  Case D-GLC-noise (delta parallel RLC,
% 70 dB) is the case of the figure of recovered parameters of the paper.
%
% Run from the repository root:
%   matlab -batch "run('scripts/paper1/run_threewire_paper1_cases.m')"
% Output: results/paper1_cases/ (case_summary.csv, parameter_recovery.csv,
% window_diagnostics.csv, and one folder per case).  The folder
% short_records/ receives the first five cycles of the waveforms and the
% window-by-window estimates of cases D-GLC-noise and Y-RLC-noise, which are
% the data plotted by paper1_plot_figures.m.
%
% run_threewire_paper1_cases(true) also saves the signals and the complete
% report of each case as MAT files (about 300 MB per case).

if nargin < 1 || isempty(saveMat)
    saveMat = false;
end

thisFile = mfilename('fullpath');
repoRoot = fileparts(fileparts(fileparts(thisFile)));
outDir = fullfile(repoRoot, 'results', 'paper1_cases');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

addpath(fullfile(repoRoot, 'matlab'));
startup_spacor_lab;

config = spacor.threewire.default_config();
config.fs = 20000;
config.f0 = 50;
config.duration = 0.60;
config.windowCycles = 0.75;
config.hopCycles = 0.10;
config.harmonics = [1 3 5 7];
config.harmonicCandidates = [1 3 5 7 9 11];
config.adaptiveHarmonics = true;
config.conditionLimit = 1e9;
config.modelResidualFloor = 2.5e-3;
config.energyResidualFloor = 2.5e-3;

opts = struct('candidateMode', 'mixed_blackbox', ...
    'windowCycles', config.windowCycles, ...
    'hopCycles', config.hopCycles);

cases = paper1_case_definitions(config);
nCases = numel(cases);
reports = cell(nCases, 1);
dataCases = cell(nCases, 1);
summaryRows = cell(nCases, 17);
paramTables = cell(nCases, 1);
windowTables = cell(nCases, 1);

fprintf('\n');
fprintf('============================================================\n');
fprintf('Paper 1 three-wire synthetic campaign\n');
fprintf('Output: %s\n', outDir);
fprintf('============================================================\n\n');

for k = 1:nCases
    spec = cases(k);
    fprintf('[%d/%d] %s\n', k, nCases, spec.shortTitle);
    data = spec.makeData();
    data.label = spec.shortTitle;
    data.paperCase = spec.id;
    data.paperTruthModel = spec.truthModel;

    if isfield(spec, 'degrade') && ~isempty(spec.degrade)
        data = apply_degradation(data, spec.degrade, config);
    end
    if isfield(spec, 'switching') && ~isempty(spec.switching)
        data = apply_thyristor_switching(data, spec.switching);
    end

    report = spacor.threewire.characterize(data, config, opts);
    [paramTable, paramStats] = extract_parameter_recovery(k, spec, report);
    windowTable = extract_window_diagnostics(k, spec, report);

    reports{k} = report;
    dataCases{k} = data;
    paramTables{k} = paramTable;
    windowTables{k} = windowTable;

    summaryRows(k, :) = {k, spec.id, spec.shortTitle, spec.rowGroup, ...
        spec.truthModel, spec.expectedCandidate, report.canonical.selectedModel, ...
        report.recommendation.topology, ...
        report.recommendation.terms, report.recommendation.selectedCoverage, ...
        report.recommendation.adequateCoverage, ...
        report.recommendation.dominantFraction, ...
        report.recommendation.medianCondition, ...
        report.recommendation.medianPowerResidual, ...
        report.recommendation.medianEnergyResidual, ...
        paramStats.meanAbsRelativeError, paramStats.validParameterCount};

    caseDir = fullfile(outDir, sprintf('case_%02d_%s', k, safe_name(spec.id)));
    if ~exist(caseDir, 'dir')
        mkdir(caseDir);
    end
    if saveMat
        save(fullfile(caseDir, 'data.mat'), 'data', 'spec', 'config', '-v7.3');
        save(fullfile(caseDir, 'report.mat'), 'report', 'spec', 'config', '-v7.3');
    end
    writetable(paramTable, fullfile(caseDir, 'parameter_recovery.csv'));
    writetable(windowTable, fullfile(caseDir, 'window_diagnostics.csv'));
    if any(strcmp(spec.id, {'D-GLC-noise', 'Y-RLC-noise'}))
        export_short_record(fullfile(outDir, 'short_records'), k, spec, data, report);
    end

    fprintf('  selected=%s, coverage=%.2f, mean abs error=%.3g\n', ...
        report.canonical.selectedModel, report.recommendation.selectedCoverage, ...
        paramStats.meanAbsRelativeError);
end

summary = cell2table(summaryRows, 'VariableNames', { ...
    'CaseIndex', 'CaseId', 'ShortTitle', 'Group', 'TruthModel', ...
    'ExpectedCandidate', 'SelectedModel', 'SelectedTopology', ...
    'SelectedTerms', 'SelectedCoverage', 'AdequateCoverage', ...
    'DominantFraction', 'MedianCondition', 'MedianPowerResidual', ...
    'MedianEnergyResidual', 'MeanAbsRelativeError', ...
    'ValidParameterCount'});
parameters = vertcat(paramTables{:});
windows = vertcat(windowTables{:});

writetable(summary, fullfile(outDir, 'case_summary.csv'));
writetable(parameters, fullfile(outDir, 'parameter_recovery.csv'));
writetable(windows, fullfile(outDir, 'window_diagnostics.csv'));
if saveMat
    % Keep the campaign-level MAT compact.  Full data/report MAT files are
    % stored case by case.
    save(fullfile(outDir, 'paper1_threewire_cases_compact.mat'), 'summary', ...
        'parameters', 'windows', 'cases', 'config', '-v7.3');
end

campaign = struct('outputDir', outDir, 'summary', summary, ...
    'parameters', parameters, 'windows', windows, 'reports', {reports}, ...
    'dataCases', {dataCases}, 'config', config);

fprintf('\nSaved campaign files in:\n%s\n\n', outDir);
end

function cases = paper1_case_definitions(config)
cases = repmat(empty_case(), 9, 1);

cases(1) = make_case('D-GL-bal', 'Delta GL balanced', 'Delta: balanced GL', ...
    'delta', 'delta_parallel_gl', 'delta_gl_balanced', ...
    @() nv3_synthetic_delta_parallel_case(config, struct( ...
        'model', 'delta_parallel_gl', 'truth', delta_truth_gl(1.0), ...
        'noiseSnrDb', Inf, 'randomSeed', 101)));

cases(2) = make_case('D-GL-unb', 'Delta GL unbalanced', 'Delta: unbalanced GL', ...
    'delta', 'delta_parallel_gl', 'delta_gl_full_unbalanced', ...
    @() nv3_synthetic_delta_parallel_case(config, struct( ...
        'model', 'delta_parallel_gl', 'truth', delta_truth_gl(0.0), ...
        'noiseSnrDb', Inf, 'randomSeed', 102)));

cases(3) = make_case('D-GLC-noise', 'Delta GLC + noise', 'Delta: GLC, noisy', ...
    'delta', 'delta_parallel_glc', 'delta_glc_full_unbalanced', ...
    @() nv3_synthetic_delta_parallel_case(config, struct( ...
        'model', 'delta_parallel_glc', 'truth', delta_truth_glc(0.0), ...
        'noiseSnrDb', 70, 'randomSeed', 103)));

cases(4) = make_case('Y-RL-bal', 'Wye RL balanced', 'Wye: balanced RL', ...
    'wye', 'wye_series_rl', 'wye_rl_balanced', ...
    @() nv3_synthetic_wye_series_case(config, struct( ...
        'model', 'wye_series_rl', 'truth', wye_truth_rl(1.0), ...
        'noiseSnrDb', Inf, 'randomSeed', 104)));

cases(5) = make_case('Y-RLC-unb', 'Wye RLC unbalanced', 'Wye: unbalanced RLC', ...
    'wye', 'wye_series_rlc', 'wye_rlgamma_full_unbalanced', ...
    @() nv3_synthetic_wye_series_case(config, struct( ...
        'model', 'wye_series_rlc', 'truth', wye_truth_rlc(0.0), ...
        'noiseSnrDb', Inf, 'randomSeed', 105)));

cases(6) = make_case('Y-RLC-noise', 'Wye RLC + noise', 'Wye: RLC, noisy', ...
    'wye', 'wye_series_rlc', 'wye_rlgamma_full_unbalanced', ...
    @() nv3_synthetic_wye_series_case(config, struct( ...
        'model', 'wye_series_rlc', 'truth', wye_truth_rlc(0.0), ...
        'noiseSnrDb', 70, 'randomSeed', 106)));

cases(7) = make_case('D-GLC-extreme', 'Delta GLC extreme', 'Delta: extreme unbalance', ...
    'stress', 'delta_parallel_glc', 'delta_glc_full_unbalanced', ...
    @() nv3_synthetic_delta_parallel_case(config, struct( ...
        'model', 'delta_parallel_glc', 'truth', delta_truth_extreme(), ...
        'noiseSnrDb', Inf, 'randomSeed', 107)));

cases(8) = make_case('D-GLC-fund', 'Delta GLC fundamental', 'Delta: low-rank excitation', ...
    'stress', 'delta_parallel_glc', 'delta_glc_full_unbalanced', ...
    @() nv3_synthetic_delta_parallel_case(config, struct( ...
        'model', 'delta_parallel_glc', 'truth', delta_truth_glc(0.0), ...
        'vabComponents', [100, 1, 0.00], ...
        'vbcComponents', [92, 1, -2.18], ...
        'noiseSnrDb', Inf, 'randomSeed', 108)));

cases(9) = make_case('D-GLC-noise60', 'Delta GLC + 60 dB noise', 'Delta: GLC, 60 dB noise', ...
    'stress', 'delta_parallel_glc', 'delta_glc_full_unbalanced', ...
    @() nv3_synthetic_delta_parallel_case(config, struct( ...
        'model', 'delta_parallel_glc', 'truth', delta_truth_glc(0.0), ...
        'noiseSnrDb', 60, 'randomSeed', 109)));
end

function spec = empty_case()
spec = struct('id', '', 'shortTitle', '', 'panelTitle', '', 'rowGroup', '', ...
    'truthModel', '', 'expectedCandidate', '', 'makeData', [], ...
    'degrade', [], 'switching', []);
end

function spec = make_case(id, shortTitle, panelTitle, rowGroup, truthModel, expectedCandidate, makeData)
spec = empty_case();
spec.id = id;
spec.shortTitle = shortTitle;
spec.panelTitle = panelTitle;
spec.rowGroup = rowGroup;
spec.truthModel = truthModel;
spec.expectedCandidate = expectedCandidate;
spec.makeData = makeData;
end

function truth = delta_truth_gl(balanceFlag)
if balanceFlag
    truth = struct('Gab', 1/20, 'Gbc', 1/20, 'Gca', 1/20, ...
        'Lab', 0.080, 'Lbc', 0.080, 'Lca', 0.080);
else
    truth = struct('Gab', 1/20, 'Gbc', 1/30, 'Gca', 1/15, ...
        'Lab', 0.080, 'Lbc', 0.120, 'Lca', 0.060);
end
truth.Gammaab = 1 / truth.Lab;
truth.Gammabc = 1 / truth.Lbc;
truth.Gammaca = 1 / truth.Lca;
end

function truth = delta_truth_glc(balanceFlag)
truth = delta_truth_gl(balanceFlag);
if balanceFlag
    truth.Cab = 80e-6; truth.Cbc = 80e-6; truth.Cca = 80e-6;
else
    truth.Cab = 80e-6; truth.Cbc = 120e-6; truth.Cca = 60e-6;
end
end

function truth = delta_truth_extreme()
truth = struct('Gab', 1/40, 'Gbc', 1/20, 'Gca', 1/10, ...
    'Lab', 0.160, 'Lbc', 0.080, 'Lca', 0.040, ...
    'Cab', 40e-6, 'Cbc', 80e-6, 'Cca', 160e-6);
truth.Gammaab = 1 / truth.Lab;
truth.Gammabc = 1 / truth.Lbc;
truth.Gammaca = 1 / truth.Lca;
end

function truth = wye_truth_rl(balanceFlag)
if balanceFlag
    truth = struct('Ra', 0.80, 'Rb', 0.80, 'Rc', 0.80, ...
        'La', 5.0e-3, 'Lb', 5.0e-3, 'Lc', 5.0e-3);
else
    truth = struct('Ra', 0.50, 'Rb', 1.20, 'Rc', 0.80, ...
        'La', 5.0e-3, 'Lb', 8.0e-3, 'Lc', 3.0e-3);
end
end

function truth = wye_truth_rlc(balanceFlag)
truth = wye_truth_rl(balanceFlag);
if balanceFlag
    truth.Ca = 450e-6; truth.Cb = 450e-6; truth.Cc = 450e-6;
else
    truth.Ca = 450e-6; truth.Cb = 320e-6; truth.Cc = 680e-6;
end
truth.Gammaa = 1 / truth.Ca;
truth.Gammab = 1 / truth.Cb;
truth.Gammac = 1 / truth.Cc;
end

function data = apply_degradation(data, degradation, config) %#ok<INUSD>
if isempty(degradation)
    return;
end
error('Unimplemented degradation "%s".', degradation.type);
end

function data = apply_thyristor_switching(data, spec)
% Periodic branch gating: one delta branch is off for a fraction of each cycle.
if ~isfield(data, 'clean') || ~all(isfield(data.clean, {'iab', 'ibc', 'ica'}))
    error('Switching case requires clean delta branch currents.');
end
phase = mod(data.t * data.f0, 1);
gate = double(phase >= spec.offFraction);
iab = data.clean.iab;
ibc = data.clean.ibc;
ica = data.clean.ica;
switch lower(spec.branch)
    case 'ab'
        iab = iab .* gate;
    case 'bc'
        ibc = ibc .* gate;
    case 'ca'
        ica = ica .* gate;
    otherwise
        error('Unknown switched branch "%s".', spec.branch);
end
data.ia = iab - ica;
data.ib = ibc - iab;
data.ic = ica - ibc;
data.clean.iab = iab;
data.clean.ibc = ibc;
data.clean.ica = ica;
data.switching = spec;
data.truth.switchingBranch = spec.branch;
data.truth.switchingOffFraction = spec.offFraction;
data.power.measured = data.vab .* data.ia + data.vbc .* (data.ia + data.ib);
data.power.clean = data.power.measured;
end

function [paramTable, stats] = extract_parameter_recovery(caseIndex, spec, report)
rows = report.candidates(strcmp(report.candidates.CandidateModel, spec.expectedCandidate), :);
usable = rows.Usable > 0 & isfinite(rows.PowerResidual);
rowsUsable = rows(usable, :);
if isempty(rowsUsable)
    rowsUsable = rows(false, :);
end
theta = parse_theta_rows(rowsUsable.FullTheta);
[names, units, truthValues, estimateValues] = physical_parameter_values(spec, theta);

n = numel(names);
out = cell(n, 15);
rel = NaN(n, 1);
for k = 1:n
    values = estimateValues(:, k);
    values = values(isfinite(values));
    med = NaN; q25 = NaN; q75 = NaN; normalized = NaN;
    if ~isempty(values)
        med = median(values);
        q25 = percentile_local(values, 25);
        q75 = percentile_local(values, 75);
    end
    if isfinite(truthValues(k)) && abs(truthValues(k)) > eps && isfinite(med)
        normalized = med / truthValues(k);
        rel(k) = abs(normalized - 1);
    end
    out(k, :) = {caseIndex, spec.id, spec.shortTitle, spec.panelTitle, ...
        spec.rowGroup, spec.truthModel, spec.expectedCandidate, names{k}, ...
        parameter_group(names{k}), units{k}, truthValues(k), med, q25, q75, ...
        normalized};
end
paramTable = cell2table(out, 'VariableNames', { ...
    'CaseIndex', 'CaseId', 'ShortTitle', 'PanelTitle', 'Group', ...
    'TruthModel', 'ExpectedCandidate', 'Parameter', 'ParameterGroup', ...
    'Unit', 'Truth', 'MedianEstimate', 'Q25', 'Q75', 'NormalizedEstimate'});
stats = struct('meanAbsRelativeError', mean(rel, 'omitnan'), ...
    'validParameterCount', sum(isfinite(rel)));
end

function windowTable = extract_window_diagnostics(caseIndex, spec, report)
w = report.windows;
n = height(w);
caseCols = table(repmat(caseIndex, n, 1), repmat({spec.id}, n, 1), ...
    repmat({spec.shortTitle}, n, 1), ...
    'VariableNames', {'CaseIndex', 'CaseId', 'ShortTitle'});
windowTable = [caseCols, w(:, {'Window', 'CenterTime', 'SelectedModel', ...
    'SelectedTopology', 'SelectedTerms', 'SelectedFamily', 'SelectedN', ...
    'Rank', 'ConditionNumber', 'PowerResidual', 'EnergyResidual', ...
    'Passive', 'Adequate', 'Selected', 'Reason'})];
end

function theta = parse_theta_rows(fullThetaColumn)
n = numel(fullThetaColumn);
theta = NaN(n, 9);
for k = 1:n
    text = fullThetaColumn{k};
    if isstring(text)
        text = char(text);
    end
    values = sscanf(regexprep(text, '[\\[\\]]', ''), '%f').';
    theta(k, 1:min(9, numel(values))) = values(1:min(9, numel(values)));
end
end

function [names, units, truthValues, estimates] = physical_parameter_values(spec, theta)
if startsWith(spec.truthModel, 'delta')
    names = {'G_{ab}', 'G_{bc}', 'G_{ca}'};
    units = {'S', 'S', 'S'};
    truthValues = [spec.makeData().truth.Gab, spec.makeData().truth.Gbc, spec.makeData().truth.Gca];
    estimates = theta(:, 1:3);
    if contains(spec.truthModel, 'gl')
        names = [names, {'L_{ab}', 'L_{bc}', 'L_{ca}'}];
        units = [units, {'H', 'H', 'H'}];
        data = spec.makeData();
        truthValues = [truthValues, data.truth.Lab, data.truth.Lbc, data.truth.Lca];
        estimates = [estimates, 1 ./ theta(:, 4:6)];
    end
    if contains(spec.truthModel, 'glc')
        names = [names, {'C_{ab}', 'C_{bc}', 'C_{ca}'}];
        units = [units, {'F', 'F', 'F'}];
        data = spec.makeData();
        truthValues = [truthValues, data.truth.Cab, data.truth.Cbc, data.truth.Cca];
        estimates = [estimates, theta(:, 7:9)];
    end
else
    names = {'R_a', 'R_b', 'R_c'};
    units = {'ohm', 'ohm', 'ohm'};
    data = spec.makeData();
    truthValues = [data.truth.Ra, data.truth.Rb, data.truth.Rc];
    estimates = theta(:, 1:3);
    if contains(spec.truthModel, 'rl')
        names = [names, {'L_a', 'L_b', 'L_c'}];
        units = [units, {'H', 'H', 'H'}];
        truthValues = [truthValues, data.truth.La, data.truth.Lb, data.truth.Lc];
        estimates = [estimates, theta(:, 4:6)];
    end
    if contains(spec.truthModel, 'rlc')
        names = [names, {'C_a', 'C_b', 'C_c'}];
        units = [units, {'F', 'F', 'F'}];
        truthValues = [truthValues, data.truth.Ca, data.truth.Cb, data.truth.Cc];
        estimates = [estimates, 1 ./ theta(:, 7:9)];
    end
end
truthValues = truthValues(:).';
end

function group = parameter_group(name)
if contains(name, 'G_') || contains(name, 'R_')
    group = 'dissipative';
elseif contains(name, 'L_')
    group = 'magnetic';
elseif contains(name, 'C_')
    group = 'electric';
else
    group = 'other';
end
end

function value = percentile_local(x, p)
x = sort(x(:));
if isempty(x)
    value = NaN;
    return;
end
pos = 1 + (numel(x) - 1) * p / 100;
lo = floor(pos);
hi = ceil(pos);
if lo == hi
    value = x(lo);
else
    value = x(lo) + (pos - lo) * (x(hi) - x(lo));
end
end

function textOut = safe_name(textIn)
textOut = regexprep(char(textIn), '[^A-Za-z0-9]+', '_');
textOut = regexprep(textOut, '_+', '_');
textOut = regexprep(textOut, '^_|_$', '');
end

function export_short_record(shortDir, caseIndex, spec, data, report)
% Five-cycle waveforms and window-by-window estimates of one case.
if ~exist(shortDir, 'dir')
    mkdir(shortDir);
end
if startsWith(spec.truthModel, 'delta')
    topology = 'delta';
else
    topology = 'wye';
end
writetable(short_waveform_table(data, 5), ...
    fullfile(shortDir, [spec.id '_waveforms.csv']));
writetable(short_parameter_table(report, data, spec.expectedCandidate, topology), ...
    fullfile(shortDir, [spec.id '_parameters.csv']));
writetable(short_diagnostic_table(report, caseIndex, spec.id), ...
    fullfile(shortDir, [spec.id '_diagnostics.csv']));
end

function T = short_waveform_table(data, nCycles)
t0 = data.t(1);
tEnd = t0 + nCycles / data.f0;
mask = data.t <= tEnd;
t = data.t(mask) - t0;
vScale = max(abs([data.vab(mask); data.vbc(mask); data.vca(mask)]));
iScale = max(abs([data.ia(mask); data.ib(mask); data.ic(mask)]));
T = table();
T.t_ms = 1e3 * t;
T.vab_pu = data.vab(mask) / max(vScale, eps);
T.vbc_pu = data.vbc(mask) / max(vScale, eps);
T.vca_pu = data.vca(mask) / max(vScale, eps);
T.ia_pu = data.ia(mask) / max(iScale, eps);
T.ib_pu = data.ib(mask) / max(iScale, eps);
T.ic_pu = data.ic(mask) / max(iScale, eps);
end

function T = short_parameter_table(report, data, expectedModel, topology)
varNames = {'t_ms', 'Parameter', 'ParameterGroup', 'Truth', 'Estimate', ...
    'NormalizedEstimate', 'Usable', 'PowerResidual', 'EnergyResidual'};
rows = report.candidates(strcmp(report.candidates.CandidateModel, expectedModel), :);
if isempty(rows)
    T = cell2table(cell(0, 9), 'VariableNames', varNames);
    return;
end
rows = rows(isfinite(rows.CenterTime), :);
theta = parse_theta_rows(rows.FullTheta);
[names, truth, estimates] = short_convert_theta(data, topology, theta);

out = {};
for p = 1:numel(names)
    y = estimates(:, p) ./ truth(p);
    for k = 1:numel(y)
        out(end + 1, :) = {1e3 * rows.CenterTime(k), names{p}, ...
            short_parameter_group(names{p}), truth(p), estimates(k, p), y(k), ...
            rows.Usable(k), rows.PowerResidual(k), rows.EnergyResidual(k)}; %#ok<AGROW>
    end
end
T = cell2table(out, 'VariableNames', varNames);
end

function T = short_diagnostic_table(report, caseIndex, caseId)
w = report.windows;
T = table();
T.CaseIndex = repmat(caseIndex, height(w), 1);
T.CaseId = repmat({caseId}, height(w), 1);
T.t_ms = 1e3 * w.CenterTime;
T.Selected = w.Selected;
T.Adequate = w.Adequate;
T.ConditionNumber = w.ConditionNumber;
T.PowerResidual = w.PowerResidual;
T.EnergyResidual = w.EnergyResidual;
end

function [names, truth, estimates] = short_convert_theta(data, topology, theta)
switch topology
    case 'delta'
        names = {'G_ab', 'G_bc', 'G_ca', 'L_ab', 'L_bc', 'L_ca'};
        truth = [data.truth.Gab, data.truth.Gbc, data.truth.Gca, ...
            data.truth.Lab, data.truth.Lbc, data.truth.Lca];
        estimates = [theta(:, 1:3), 1 ./ theta(:, 4:6)];
        if isfield(data.truth, 'Cab')
            names = [names, {'C_ab', 'C_bc', 'C_ca'}];
            truth = [truth, data.truth.Cab, data.truth.Cbc, data.truth.Cca];
            estimates = [estimates, theta(:, 7:9)];
        end
    case 'wye'
        names = {'R_a', 'R_b', 'R_c', 'L_a', 'L_b', 'L_c'};
        truth = [data.truth.Ra, data.truth.Rb, data.truth.Rc, ...
            data.truth.La, data.truth.Lb, data.truth.Lc];
        estimates = theta(:, 1:6);
        if isfield(data.truth, 'Ca')
            names = [names, {'C_a', 'C_b', 'C_c'}];
            truth = [truth, data.truth.Ca, data.truth.Cb, data.truth.Cc];
            estimates = [estimates, 1 ./ theta(:, 7:9)];
        end
    otherwise
        error('Unknown topology "%s".', topology);
end
end

function group = short_parameter_group(name)
if startsWith(name, 'G_') || startsWith(name, 'R_')
    group = 'dissipative';
elseif startsWith(name, 'L_')
    group = 'magnetic';
elseif startsWith(name, 'C_')
    group = 'electric';
else
    group = 'other';
end
end
