function paper1_plot_figures(dataDir, shortDir, outDir)
%PAPER1_PLOT_FIGURES Figures of the paper and of the online material.
%
% The figures are drawn from CSV summaries.  No simulation is run here.
%
%   paper1_plot_figures(dataDir, shortDir, outDir)
%
%   dataDir   folder with case_summary.csv, parameter_recovery.csv,
%             window_diagnostics.csv, and the summary and parameter files of
%             the degradation study.  Default: website/assets/data, which
%             holds the published copies.
%   shortDir  folder with the short records written by
%             run_threewire_paper1_cases.  Default:
%             results/paper1_cases/short_records.  The three figures that
%             use them are skipped when the folder does not exist.
%   outDir    output folder.  Default: results/paper1_figures.
%
% Figures of the paper:
%   fig_paper1_delta_glc_physical_parameters_4x1   recovered parameters, case D-GLC-noise
%   fig_paper1_degradation_error_boxes             degradation study, windows of 0.5 to 2 cycles
% Figures of the online material:
%   fig_paper1_nine_case_summary, fig_supp_case_recovery_9cases,
%   fig_supp_case_error_and_coverage, fig_supp_case_diagnostic_summary,
%   fig_supp_window_diagnostics_9cases, fig_supp_degradation_heatmaps,
%   fig_supp_degradation_parameter_cloud, fig_supp_human_D_GLC_noise_4x1,
%   fig_supp_human_Y_RLC_noise_4x1
%
% In the nine-case files, PowerResidual is the L2 power residual and
% EnergyResidual is the integrated energy mismatch of the adaptive selector.

thisFile = mfilename('fullpath');
repoRoot = fileparts(fileparts(fileparts(thisFile)));
if nargin < 1 || isempty(dataDir)
    dataDir = fullfile(repoRoot, 'website', 'assets', 'data');
end
if nargin < 2 || isempty(shortDir)
    shortDir = fullfile(repoRoot, 'results', 'paper1_cases', 'short_records');
end
if nargin < 3 || isempty(outDir)
    outDir = fullfile(repoRoot, 'results', 'paper1_figures');
end
if ~exist(outDir, 'dir')
    mkdir(outDir);
end
hasShort = exist(fullfile(shortDir, 'D-GLC-noise_waveforms.csv'), 'file') == 2;

degParamFile = find_file(dataDir, {'degradation_stress_delta_parallel_rlc_parameters.csv', ...
    'three_wire_geometric_degradation_parameters.csv'});
degSummaryFile = find_file(dataDir, {'degradation_stress_delta_parallel_rlc_summary.csv', ...
    'three_wire_geometric_degradation_summary.csv'});

restoreDefaults = onCleanup(@reset_graphics_defaults);
set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');

% Figures in the style of the paper.
if hasShort
    makeRecoveredParameterFigure(shortDir, outDir);
else
    fprintf('Short records not found in %s: three figures skipped.\n', shortDir);
end
makeDegradationBoxFigure(degParamFile, outDir);
makeNineCaseSummaryFigure(fullfile(dataDir, 'parameter_recovery.csv'), outDir);

% Figures of the online material.
set(groot, 'DefaultFigureColor', 'w');
set(groot, 'DefaultAxesFontName', 'Times New Roman');
set(groot, 'DefaultTextFontName', 'Times New Roman');

colors.blue = [0.00 0.28 0.67];
colors.red = [0.78 0.16 0.12];
colors.green = [0.08 0.48 0.20];
colors.orange = [0.88 0.43 0.05];
colors.purple = [0.40 0.22 0.62];
colors.gray = [0.35 0.35 0.35];
colors.lightGray = [0.88 0.88 0.88];

paramT = readtable(fullfile(dataDir, 'parameter_recovery.csv'), 'TextType', 'string');
summaryT = readtable(fullfile(dataDir, 'case_summary.csv'), 'TextType', 'string');
diagT = readtable(fullfile(dataDir, 'window_diagnostics.csv'), 'TextType', 'string');
degParamT = readtable(degParamFile, 'TextType', 'string');
degSummaryT = readtable(degSummaryFile, 'TextType', 'string');

paramT = addPhysicalCoordinates(paramT);
degParamT = addDegradationPhysicalCoordinates(degParamT);

makeCaseRecoveryFigure(paramT, summaryT, outDir, colors);
makeCaseErrorFigure(paramT, summaryT, outDir, colors);
makeCaseDiagnosticsFigure(summaryT, outDir, colors);
makeWindowDiagnosticsFigure(diagT, outDir, colors);
makeDegradationHeatmapFigure(degSummaryT, outDir, colors);
makeDegradationParameterFigure(degParamT, outDir, colors);
if hasShort
    makeHumanCaseFigure(shortDir, outDir, colors, "D-GLC-noise", "Delta parallel RLC with 70 dB measurement noise");
    makeHumanCaseFigure(shortDir, outDir, colors, "Y-RLC-noise", "Wye series RLC with 70 dB measurement noise");
end

fprintf('Figures written to: %s\n', outDir);
end

%% Local functions

function file = find_file(folder, names)
    for k = 1:numel(names)
        file = fullfile(folder, names{k});
        if exist(file, 'file') == 2
            return;
        end
    end
    error('None of the files %s was found in %s.', strjoin(names, ', '), folder);
end

function reset_graphics_defaults()
    props = {'defaultTextInterpreter', 'defaultAxesTickLabelInterpreter', ...
        'defaultLegendInterpreter', 'DefaultFigureColor', ...
        'DefaultAxesFontName', 'DefaultTextFontName'};
    for k = 1:numel(props)
        set(groot, props{k}, 'remove');
    end
end

function makeRecoveredParameterFigure(shortDir, outDir)
    caseId = 'D-GLC-noise';
    caseTitle = 'Delta parallel RLC unbalanced load, 70 dB measurement noise';
    tMaxMs = 100; % five 50-Hz cycles

    waves = readtable(fullfile(shortDir, [caseId '_waveforms.csv']));
    params = readtable(fullfile(shortDir, [caseId '_parameters.csv']));

    waveMask = waves.t_ms <= tMaxMs;
    waves = waves(waveMask, :);

    % Okabe-Ito inspired palette, readable in print.
    cBlue   = [0.000 0.447 0.698];
    cOrange = [0.835 0.369 0.000];
    cYellow = [0.902 0.624 0.000];
    cGreen  = [0.000 0.620 0.451];
    cPurple = [0.459 0.439 0.702];
    cCyan   = [0.337 0.706 0.914];

    branchColors = containers.Map( ...
        {'ab', 'bc', 'ca'}, ...
        {cBlue, cOrange, cGreen});

    fig = figure('Color', 'w', 'Units', 'pixels', 'Position', [100 100 1850 1450]);
    set(fig, 'DefaultAxesToolbarVisible', 'off');
    tl = tiledlayout(fig, 4, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

    %% 1) Terminal waveforms
    ax1 = nexttile(tl, 1);
    hold(ax1, 'on');
    plot(ax1, waves.t_ms, waves.vab_pu, '-',  'Color', cBlue,   'LineWidth', 0.95);
    plot(ax1, waves.t_ms, waves.vbc_pu, '-',  'Color', cOrange, 'LineWidth', 0.95);
    plot(ax1, waves.t_ms, waves.vca_pu, '-',  'Color', cYellow, 'LineWidth', 0.95);
    plot(ax1, waves.t_ms, waves.ia_pu,  '--', 'Color', cPurple, 'LineWidth', 0.90);
    plot(ax1, waves.t_ms, waves.ib_pu,  '--', 'Color', cGreen,  'LineWidth', 0.90);
    plot(ax1, waves.t_ms, waves.ic_pu,  '--', 'Color', cCyan,   'LineWidth', 0.90);
    hold(ax1, 'off');
    title(ax1, '\textbf{Terminal waveforms}', 'Interpreter', 'latex', 'FontSize', 36);
    ylabel(ax1, '\textrm{normalized}', 'Interpreter', 'latex', 'FontSize', 32);
    xlim(ax1, [0 tMaxMs]);
    ylim(ax1, [-1.22 1.22]);
    legend(ax1, {'$v_{ab}$', '$v_{bc}$', '$v_{ca}$', '$i_a$', '$i_b$', '$i_c$'}, ...
        'Location', 'northeast', 'NumColumns', 6, 'Box', 'on', 'FontSize', 28, ...
        'Interpreter', 'latex', 'Color', 'white', 'EdgeColor', [0.15 0.15 0.15]);
    style_axis(ax1);

    %% 2-4) Physical recovered parameters
    ax2 = nexttile(tl, 2);
    plot_parameter_group(ax2, params, {'G_ab', 'G_bc', 'G_ca'}, branchColors, ...
        1, '$\Omega$', 'Recovered resistances', tMaxMs, 0.8);

    ax3 = nexttile(tl, 3);
    plot_parameter_group(ax3, params, {'L_ab', 'L_bc', 'L_ca'}, branchColors, ...
        1e3, '$\mathrm{mH}$', 'Recovered inductances', tMaxMs, 6.0);

    ax4 = nexttile(tl, 4);
    plot_parameter_group(ax4, params, {'C_ab', 'C_bc', 'C_ca'}, branchColors, ...
        1e6, '$\mu\mathrm{F}$', 'Recovered capacitances', tMaxMs, 6.0);
    xlabel(ax4, '\textrm{time / window center }$(\mathrm{ms})$', 'Interpreter', 'latex', 'FontSize', 32);

    linkaxes([ax1 ax2 ax3 ax4], 'x');

    exportBoth(fig, outDir, 'fig_paper1_delta_glc_physical_parameters_4x1');
end

function plot_parameter_group(ax, params, names, branchColors, scale, unitLabel, panelTitle, tMaxMs, minMargin)
    hold(ax, 'on');
    allValues = [];

    for k = 1:numel(names)
        name = names{k};
        suffix = extractAfter(name, '_');
        color = branchColors(char(suffix));
        mask = strcmp(params.Parameter, name) & params.t_ms <= tMaxMs & params.Usable > 0;
        p = params(mask, :);

        if startsWith(string(name), "G_")
            truth = (1 / p.Truth(1)) * scale;
            estimates = (1 ./ p.Estimate) * scale;
        else
            truth = p.Truth(1) * scale;
            estimates = p.Estimate * scale;
        end
        allValues = [allValues; truth; estimates(:)]; %#ok<AGROW>

        yline(ax, truth, '--', 'Color', color, 'LineWidth', 0.95, ...
            'HandleVisibility', 'off', 'Alpha', 0.65);
        plot(ax, p.t_ms, estimates, '-o', ...
            'Color', color, ...
            'LineWidth', 1.20, ...
            'MarkerSize', 3.2, ...
            'MarkerFaceColor', 'w', ...
            'MarkerEdgeColor', color, ...
            'DisplayName', tex_parameter_label(name));
    end

    hold(ax, 'off');
    ylabel(ax, unitLabel, 'Interpreter', 'latex', 'FontSize', 32);
    title(ax, ['\textbf{' panelTitle '} \textrm{(dashed: true value)}'], ...
        'Interpreter', 'latex', 'FontSize', 36);
    xlim(ax, [0 tMaxMs]);
    set_y_limits(ax, allValues, minMargin);
    legend(ax, 'Location', 'northeast', 'NumColumns', 3, 'Box', 'on', ...
        'FontSize', 28, 'Interpreter', 'latex', ...
        'Color', 'white', 'EdgeColor', [0.15 0.15 0.15]);
    style_axis(ax);
end

function label = tex_parameter_label(name)
    parts = split(string(name), '_');
    symbol = parts(1);
    if symbol == "G"
        symbol = "R";
    end
    label = sprintf('$%s_{%s}$', symbol, parts(2));
end

function set_y_limits(ax, values, minMargin)
    values = values(isfinite(values));
    if isempty(values)
        return;
    end
    lo = min(values);
    hi = max(values);
    span = max(hi - lo, minMargin);
    margin = 0.18 * span;
    ylim(ax, [lo - margin, hi + margin]);
end

function style_axis(ax)
    grid(ax, 'on');
    ax.GridAlpha = 0.18;
    ax.LineWidth = 0.75;
    ax.FontName = 'Helvetica';
    ax.FontSize = 28.0;
    ax.TickDir = 'out';
    ax.Box = 'off';
    try
        disableDefaultInteractivity(ax);
        ax.Toolbar.Visible = 'off';
    catch
    end
end

function makeDegradationBoxFigure(paramFile, outDir)
    T = readtable(paramFile, 'VariableNamingRule', 'preserve');

    % Main-paper view: use windows that are long enough to represent a practical
    % measurement horizon. The deliberately fragile 0.25-cycle cases remain in
    % the CSV for supplement/reviewer response.
    T = T(T.WindowCycles >= 0.5, :);

    orderRaw = ["clean", "noise_60db", "noise_40db", "quantized_12bit", ...
        "gain_mismatch", "current_delay_50us", "delay_plus_noise_60db"];
    labels = ["Clean", "60 dB noise", "40 dB noise", "12-bit ADC", ...
        "Gain", "Delay", "Delay + noise"];

    % Convert estimator-native parameters to physical R, L, C parameters.
    n = height(T);
    deg = strings(n, 1);
    element = strings(n, 1);
    errPct = nan(n, 1);

    for k = 1:n
        p = string(T.Parameter{k});
        truth = T.Truth(k);
        estimate = T.Median(k);
        deg(k) = string(T.Degradation{k});

        if startsWith(p, "Gamma")
            element(k) = "L";
            truthPhys = 1 / truth;
            estimatePhys = 1 / estimate;
        elseif startsWith(p, "G")
            element(k) = "R";
            truthPhys = 1 / truth;
            estimatePhys = 1 / estimate;
        elseif startsWith(p, "C")
            element(k) = "C";
            truthPhys = truth;
            estimatePhys = estimate;
        else
            continue;
        end

        errPct(k) = 100 * abs(estimatePhys - truthPhys) / abs(truthPhys);
    end

    valid = isfinite(errPct) & errPct >= 0 & ismember(deg, orderRaw);
    deg = deg(valid);
    element = element(valid);
    errPct = max(errPct(valid), 1e-3); % log-scale floor for exact clean cases.

    [~, xIdx] = ismember(deg, orderRaw);

    cBox = [0.70 0.78 0.88];
    cR = [0.000 0.447 0.698];
    cL = [0.835 0.369 0.000];
    cC = [0.000 0.620 0.451];

    fig = figure('Color', 'w', 'Units', 'pixels', 'Position', [100 100 1750 900]);
    ax = axes(fig);
    hold(ax, 'on');
    ax.Position = [0.18 0.19 0.79 0.74];

    hBox = boxchart(ax, xIdx, errPct, ...
        'BoxFaceColor', cBox, ...
        'BoxFaceAlpha', 0.82, ...
        'WhiskerLineColor', [0.20 0.20 0.20], ...
        'MarkerStyle', 'none', ...
        'LineWidth', 1.6);
    hBox.HandleVisibility = 'off';

    % Overlay individual physical parameters with deterministic jitter.
    rng(240504);
    for e = ["R", "L", "C"]
        idx = element == e;
        x = xIdx(idx) + 0.13 * (rand(sum(idx), 1) - 0.5);
        switch e
            case "R"
                color = cR; marker = 'o'; name = '$R$';
            case "L"
                color = cL; marker = 's'; name = '$L$';
            otherwise
                color = cC; marker = '^'; name = '$C$';
        end
        scatter(ax, x, errPct(idx), 75, ...
            'Marker', marker, ...
            'MarkerFaceColor', 'w', ...
            'MarkerEdgeColor', color, ...
            'LineWidth', 1.8, ...
            'DisplayName', name);
    end

    hLimit = yline(ax, 5, '--', '$5\%$', ...
        'Color', [0.75 0.10 0.10], ...
        'LineWidth', 2.1, ...
        'LabelHorizontalAlignment', 'left', ...
        'LabelVerticalAlignment', 'bottom', ...
        'Interpreter', 'latex', ...
        'FontSize', 26);
    hLimit.HandleVisibility = 'off';

    ax.YScale = 'log';
    ylim(ax, [1e-3 1e2]);
    yticks(ax, [1e-3 1e-2 1e-1 1 10 100]);
    yticklabels(ax, {'$10^{-3}$', '$10^{-2}$', '$10^{-1}$', ...
        '$1$', '$10$', '$10^2$'});

    xlim(ax, [0.45 numel(orderRaw) + 0.55]);
    xticks(ax, 1:numel(orderRaw));
    xticklabels(ax, labels);
    xtickangle(ax, 0);
    grid(ax, 'on');
    ax.GridAlpha = 0.18;
    ax.MinorGridAlpha = 0.08;
    ax.LineWidth = 1.0;
    ax.FontName = 'Helvetica';
    ax.FontSize = 23;
    ax.TickDir = 'out';
    ax.Box = 'off';

    ylabel(ax, {'relative physical', 'parameter error (\%)'}, ...
        'Interpreter', 'latex', 'FontSize', 27);
    xlabel(ax, 'measurement degradation', 'Interpreter', 'latex', ...
        'FontSize', 27);

    leg = legend(ax, 'Location', 'northwest', 'NumColumns', 3);
    leg.FontSize = 24;
    leg.Box = 'on';
    leg.Color = 'w';
    leg.EdgeColor = [0.20 0.20 0.20];

    try
        disableDefaultInteractivity(ax);
        ax.Toolbar.Visible = 'off';
    catch
    end

    exportBoth(fig, outDir, 'fig_paper1_degradation_error_boxes');
end

function makeNineCaseSummaryFigure(recoveryFile, outDir)
    recovery = readtable(recoveryFile, 'VariableNamingRule', 'preserve');

    % Color-blind friendly palette.
    cG = [0.000 0.447 0.698];
    cL = [0.835 0.369 0.000];
    cC = [0.000 0.620 0.451];
    cAmbig = [0.72 0.45 0.00];
    cBand = [0.92 0.95 1.00];

    fig = figure('Color', 'w', 'Units', 'pixels', 'Position', [80 80 2100 1550]);
    set(fig, 'DefaultAxesToolbarVisible', 'off');
    tl = tiledlayout(fig, 3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

    for caseIdx = 1:9
        ax = nexttile(tl, caseIdx);
        hold(ax, 'on');

        r = recovery(recovery.CaseIndex == caseIdx, :);
        panelTitle = string(r.PanelTitle(1));

        % Tolerance band around perfect recovery.
        patch(ax, [0 20 20 0], [0.95 0.95 1.05 1.05], cBand, ...
            'EdgeColor', 'none', 'FaceAlpha', 1.0, 'HandleVisibility', 'off');
        yline(ax, 1.0, 'k-', 'LineWidth', 0.9, 'HandleVisibility', 'off');

        if caseIdx == 8
            draw_special_panel(ax, panelTitle, ...
                "Insufficient rank for full $GLC$", ...
                "single-frequency data do not span the model", cAmbig);
        else
            plot_recovery_points(ax, r, cG, cL, cC);
        end

        title(ax, ['\textbf{' char(panelTitle) '}'], 'Interpreter', 'latex', ...
            'FontSize', 24);
        xlim(ax, [0.5 max(9.5, height(r) + 0.5)]);
        ylim(ax, [0.88 1.12]);
        grid(ax, 'on');
        ax.GridAlpha = 0.18;
        ax.LineWidth = 0.75;
        ax.FontName = 'Helvetica';
        ax.FontSize = 18;
        ax.TickDir = 'out';
        ax.Box = 'off';
        ylabel(ax, '$\hat{x}/x_{\mathrm{true}}$', 'Interpreter', 'latex', ...
            'FontSize', 23);

        try
            disableDefaultInteractivity(ax);
            ax.Toolbar.Visible = 'off';
        catch
        end
    end

    exportBoth(fig, outDir, 'fig_paper1_nine_case_summary');
end

function plot_recovery_points(ax, r, cG, cL, cC)
    for k = 1:height(r)
        ratio = r.NormalizedEstimate(k);
        if ~isfinite(ratio)
            continue;
        end

        truth = r.Truth(k);
        if truth == 0 || ~isfinite(truth)
            continue;
        end
        q25 = r.Q25(k) / truth;
        q75 = r.Q75(k) / truth;
        lo = max(0, ratio - q25);
        hi = max(0, q75 - ratio);

        group = string(r.ParameterGroup(k));
        switch group
            case "dissipative"
                color = cG; marker = 'o';
            case "magnetic"
                color = cL; marker = 's';
            otherwise
                color = cC; marker = '^';
        end

        errorbar(ax, k, ratio, lo, hi, ...
            'Color', color, ...
            'Marker', marker, ...
            'MarkerSize', 8.8, ...
            'MarkerFaceColor', 'w', ...
            'MarkerEdgeColor', color, ...
            'LineWidth', 2.0, ...
            'CapSize', 7, ...
            'HandleVisibility', 'off');
    end

    labels = cell(height(r), 1);
    for k = 1:height(r)
        labels{k} = ['$' char(r.Parameter(k)) '$'];
    end
    xticks(ax, 1:height(r));
    xticklabels(ax, labels);
    ax.XTickLabelRotation = 45;
end

function draw_special_panel(ax, panelTitle, headline, detail, color) %#ok<INUSL>
    xticks(ax, []);
    yticks(ax, [0.9 1.0 1.1]);
    text(ax, 0.5, 0.70, ['\textbf{' char(headline) '}'], 'Units', 'normalized', ...
        'HorizontalAlignment', 'center', 'Interpreter', 'latex', ...
        'FontSize', 22, 'Color', color);
    text(ax, 0.5, 0.36, char(detail), 'Units', 'normalized', ...
        'HorizontalAlignment', 'center', 'Interpreter', 'latex', ...
        'FontSize', 16, 'Color', [0.10 0.10 0.10]);
    text(ax, 0.5, 0.16, '\textrm{additional excitation is required}', 'Units', 'normalized', ...
        'HorizontalAlignment', 'center', 'Interpreter', 'latex', ...
        'FontSize', 16, 'Color', [0.25 0.25 0.25]);
end

function T = addPhysicalCoordinates(T)
    n = height(T);
    T.PhysicalParameter = strings(n, 1);
    T.PhysicalGroup = strings(n, 1);
    T.PhysicalNormalized = nan(n, 1);
    T.PhysicalQ25 = nan(n, 1);
    T.PhysicalQ75 = nan(n, 1);
    T.PhysicalRelativeError = nan(n, 1);
    for k = 1:n
        p = T.Parameter(k);
        g = T.ParameterGroup(k);
        normVal = T.NormalizedEstimate(k);
        q25 = T.Q25(k) / T.Truth(k);
        q75 = T.Q75(k) / T.Truth(k);
        if startsWith(p, "G_") || startsWith(p, "G_{")
            T.PhysicalParameter(k) = replace(p, "G", "R");
            T.PhysicalGroup(k) = "R";
            if isfinite(normVal) && normVal ~= 0
                T.PhysicalNormalized(k) = 1 / normVal;
                vals = [1 / q25, 1 / q75];
                T.PhysicalQ25(k) = min(vals);
                T.PhysicalQ75(k) = max(vals);
                T.PhysicalRelativeError(k) = abs(T.PhysicalNormalized(k) - 1);
            end
        elseif startsWith(p, "R_") || startsWith(p, "R")
            T.PhysicalParameter(k) = p;
            T.PhysicalGroup(k) = "R";
            T.PhysicalNormalized(k) = normVal;
            T.PhysicalQ25(k) = q25;
            T.PhysicalQ75(k) = q75;
            T.PhysicalRelativeError(k) = abs(normVal - 1);
        elseif startsWith(p, "L_") || startsWith(p, "L")
            T.PhysicalParameter(k) = p;
            T.PhysicalGroup(k) = "L";
            T.PhysicalNormalized(k) = normVal;
            T.PhysicalQ25(k) = q25;
            T.PhysicalQ75(k) = q75;
            T.PhysicalRelativeError(k) = abs(normVal - 1);
        elseif startsWith(p, "C_") || startsWith(p, "C")
            T.PhysicalParameter(k) = p;
            T.PhysicalGroup(k) = "C";
            T.PhysicalNormalized(k) = normVal;
            T.PhysicalQ25(k) = q25;
            T.PhysicalQ75(k) = q75;
            T.PhysicalRelativeError(k) = abs(normVal - 1);
        else
            T.PhysicalParameter(k) = p;
            T.PhysicalGroup(k) = g;
            T.PhysicalNormalized(k) = normVal;
            T.PhysicalQ25(k) = q25;
            T.PhysicalQ75(k) = q75;
            T.PhysicalRelativeError(k) = abs(normVal - 1);
        end
    end
end

function T = addDegradationPhysicalCoordinates(T)
    n = height(T);
    T.PhysicalGroup = strings(n, 1);
    T.PhysicalRelativeError = nan(n, 1);
    for k = 1:n
        p = T.Parameter(k);
        if startsWith(p, "Gamma")
            T.PhysicalGroup(k) = "L";
            if isfinite(T.Median(k)) && T.Median(k) ~= 0
                T.PhysicalRelativeError(k) = abs(T.Truth(k) / T.Median(k) - 1);
            end
        elseif startsWith(p, "G")
            T.PhysicalGroup(k) = "R";
            if isfinite(T.Median(k)) && T.Median(k) ~= 0
                T.PhysicalRelativeError(k) = abs(T.Truth(k) / T.Median(k) - 1);
            end
        elseif startsWith(p, "C")
            T.PhysicalGroup(k) = "C";
            T.PhysicalRelativeError(k) = T.RelativeError(k);
        end
    end
end

function makeCaseRecoveryFigure(paramT, summaryT, outDir, colors)
    fig = figure('Units', 'centimeters', 'Position', [1 1 28 20]);
    tl = tiledlayout(3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    caseIds = unique(paramT.CaseId, 'stable');
    for i = 1:numel(caseIds)
        nexttile;
        rows = paramT(paramT.CaseId == caseIds(i), :);
        rows.GroupOrder = groupOrder(rows.PhysicalGroup);
        rows = sortrows(rows, {'GroupOrder', 'PhysicalParameter'});
        x = 1:height(rows);
        y = rows.PhysicalNormalized;
        lo = y - rows.PhysicalQ25;
        hi = rows.PhysicalQ75 - y;
        hold on;
        yline(1, '--', 'Color', colors.gray, 'LineWidth', 1.2);
        yline(0.95, ':', 'Color', 0.65 * [1 1 1], 'LineWidth', 0.9);
        yline(1.05, ':', 'Color', 0.65 * [1 1 1], 'LineWidth', 0.9);
        finiteMask = isfinite(y);
        groupColors = groupColor(rows.PhysicalGroup, colors);
        for k = find(finiteMask)'
            errorbar(x(k), y(k), lo(k), hi(k), 'o', ...
                'Color', groupColors(k,:), 'MarkerFaceColor', groupColors(k,:), ...
                'MarkerSize', 4.8, 'LineWidth', 1.2, 'CapSize', 5);
        end
        if ~any(finiteMask)
            text(0.5, 0.52, 'rank deficient', 'Units', 'normalized', ...
                'HorizontalAlignment', 'center', 'FontSize', 13, 'Color', colors.red);
            text(0.5, 0.39, 'no reliable full RLC estimate', 'Units', 'normalized', ...
                'HorizontalAlignment', 'center', 'FontSize', 10, 'Color', colors.gray);
        end
        title(sprintf('%s', latexEscape(summaryT.ShortTitle(i))), 'FontSize', 13);
        ylim([0.90 1.10]);
        xlim([0.3 max(1, height(rows)) + 0.7]);
        xticks(x);
        xticklabels(parameterLabels(rows.PhysicalParameter));
        xtickangle(40);
        grid on;
        set(gca, 'FontSize', 10, 'LineWidth', 0.8);
        if mod(i-1, 3) == 0
            ylabel('$\hat{x}/x_{\mathrm{true}}$', 'FontSize', 13);
        end
    end
    xlabel(tl, 'Recovered physical branch parameters', 'FontSize', 14, 'Interpreter', 'latex');
    exportBoth(fig, outDir, 'fig_supp_case_recovery_9cases');
end

function makeCaseErrorFigure(paramT, summaryT, outDir, colors)
    fig = figure('Units', 'centimeters', 'Position', [1 1 26 13]);
    tl = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    nexttile;
    hold on;
    groups = ["R", "L", "C"];
    cmat = [colors.blue; colors.green; colors.orange];
    for gi = 1:numel(groups)
        g = groups(gi);
        for ci = 1:height(summaryT)
            rows = paramT(paramT.CaseIndex == summaryT.CaseIndex(ci) & paramT.PhysicalGroup == g, :);
            vals = 100 * rows.PhysicalRelativeError;
            vals = vals(isfinite(vals));
            if isempty(vals), continue; end
            x = ci + (gi - 2) * 0.18;
            scatter(x * ones(size(vals)), vals, 28, cmat(gi,:), 'filled', ...
                'MarkerFaceAlpha', 0.76, 'MarkerEdgeColor', 'none');
            plot([x-0.08 x+0.08], [median(vals) median(vals)], '-', ...
                'Color', cmat(gi,:), 'LineWidth', 1.4);
        end
    end
    yline(5, '--', '5\%', 'Color', colors.red, 'LineWidth', 1.1, ...
        'LabelHorizontalAlignment', 'left', 'Interpreter', 'latex');
    set(gca, 'YScale', 'log');
    ylim([1e-8 1e2]);
    xlim([0.4 height(summaryT)+0.6]);
    xticks(1:height(summaryT));
    xticklabels(summaryT.CaseId);
    xtickangle(35);
    ylabel('relative error (\%)', 'FontSize', 13);
    title('Element-wise parameter error', 'FontSize', 14);
    grid on;
    groupLegend(cmat);
    set(gca, 'FontSize', 11, 'LineWidth', 0.8);

    nexttile;
    bar(summaryT.CaseIndex, summaryT.SelectedCoverage, 0.72, 'FaceColor', colors.blue, 'EdgeColor', 'none');
    hold on;
    yyaxis right;
    plot(summaryT.CaseIndex, log10(summaryT.MedianCondition), 'o-', ...
        'Color', colors.orange, 'LineWidth', 1.8, 'MarkerFaceColor', colors.orange);
    ylabel('$\log_{10}(\kappa)$', 'FontSize', 13);
    yyaxis left;
    ylabel('window coverage', 'FontSize', 13);
    ylim([0 1.08]);
    xlim([0.4 height(summaryT)+0.6]);
    xticks(1:height(summaryT));
    xticklabels(summaryT.CaseId);
    xtickangle(35);
    title('Coverage and conditioning', 'FontSize', 14);
    grid on;
    set(gca, 'FontSize', 11, 'LineWidth', 0.8);
    exportBoth(fig, outDir, 'fig_supp_case_error_and_coverage');
end

function makeCaseDiagnosticsFigure(summaryT, outDir, colors)
    fig = figure('Units', 'centimeters', 'Position', [1 1 26 18]);
    tl = tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    x = summaryT.CaseIndex;
    labels = summaryT.CaseId;
    metrics = {summaryT.MedianCondition, summaryT.MedianPowerResidual, summaryT.MedianEnergyResidual};
    ylabels = {'condition number $\kappa$', '$L_2$ power residual', 'integrated energy mismatch'};
    titles = {'Median numerical conditioning', 'Median $L_2$ power residual', 'Median integrated energy mismatch'};
    cols = [colors.orange; colors.red; colors.green];
    for k = 1:3
        nexttile;
        semilogy(x, metrics{k}, 'o-', 'Color', cols(k,:), ...
            'MarkerFaceColor', cols(k,:), 'LineWidth', 1.8, 'MarkerSize', 5.5);
        decadeTicks(gca);
        grid on;
        xlim([0.5 max(x)+0.5]);
        xticks(x);
        xticklabels(labels);
        xtickangle(35);
        ylabel(ylabels{k}, 'FontSize', 13);
        title(titles{k}, 'FontSize', 14);
        set(gca, 'FontSize', 11, 'LineWidth', 0.8);
    end
    xlabel(tl, 'Campaign case', 'FontSize', 14, 'Interpreter', 'latex');
    exportBoth(fig, outDir, 'fig_supp_case_diagnostic_summary');
end

function makeWindowDiagnosticsFigure(diagT, outDir, colors)
    fig = figure('Units', 'centimeters', 'Position', [1 1 28 18]);
    tl = tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    caseIds = unique(diagT.CaseId, 'stable');
    cmap = lines(numel(caseIds));
    metrics = {'ConditionNumber', 'PowerResidual', 'EnergyResidual'};
    ylabels = {'condition number $\kappa$', '$L_2$ power residual', 'integrated energy mismatch'};
    for m = 1:numel(metrics)
        nexttile;
        hold on;
        for ci = 1:numel(caseIds)
            rows = diagT(diagT.CaseId == caseIds(ci), :);
            y = rows.(metrics{m});
            y(~isfinite(y) | y <= 0) = NaN;
            semilogy(rows.CenterTime * 1000, y, '-', 'Color', [cmap(ci,:) 0.78], 'LineWidth', 1.15);
        end
        set(gca, 'YScale', 'log');
        decadeTicks(gca);
        grid on;
        ylabel(ylabels{m}, 'FontSize', 13);
        if m == 1
            title('Window-by-window diagnostics for the nine-case campaign', 'FontSize', 14);
            legend(caseIds, 'Location', 'eastoutside', 'FontSize', 9, 'Interpreter', 'none');
        end
        set(gca, 'FontSize', 11, 'LineWidth', 0.8);
    end
    xlabel(tl, 'window center (ms)', 'FontSize', 14, 'Interpreter', 'latex');
    exportBoth(fig, outDir, 'fig_supp_window_diagnostics_9cases');
end

function makeDegradationHeatmapFigure(S, outDir, colors) %#ok<INUSD>
    if ~all(ismember({'RuleAccepted', 'ErrorWithinBand'}, S.Properties.VariableNames))
        error(['The degradation summary has no RuleAccepted and ErrorWithinBand columns. ' ...
            'Regenerate it with run_three_wire_geometric_degradation_campaign.']);
    end
    degOrder = unique(S.Degradation, 'stable');
    winOrder = unique(S.WindowCycles, 'stable');
    p90 = nan(numel(degOrder), numel(winOrder));
    cond = nan(numel(degOrder), numel(winOrder));
    rule = nan(numel(degOrder), numel(winOrder));
    band = nan(numel(degOrder), numel(winOrder));
    for i = 1:numel(degOrder)
        for j = 1:numel(winOrder)
            row = S(S.Degradation == degOrder(i) & S.WindowCycles == winOrder(j), :);
            if ~isempty(row)
                p90(i,j) = 100 * row.P90RelativeError(1);
                cond(i,j) = log10(row.MedianCondition(1));
                rule(i,j) = row.RuleAccepted(1);
                band(i,j) = row.ErrorWithinBand(1);
            end
        end
    end
    fig = figure('Units', 'centimeters', 'Position', [1 1 34 13]);
    tiledlayout(1, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
    p90log = log10(max(p90, 1e-8));
    plotHeat(nexttile, p90log, winOrder, degOrder, '$\log_{10}(\mathrm{P90\ error\ \%})$');
    plotHeat(nexttile, cond, winOrder, degOrder, '$\log_{10}(\kappa)$');
    yticklabels([]);
    plotHeat(nexttile, rule, winOrder, degOrder, 'accepted by the observable rule');
    yticklabels([]); yesNoColorbar();
    plotHeat(nexttile, band, winOrder, degOrder, 'maximum error $\le 5\%$');
    yticklabels([]); yesNoColorbar();
    exportBoth(fig, outDir, 'fig_supp_degradation_heatmaps');
end

function yesNoColorbar()
    cm = parula(256);
    colormap(gca, cm([1 end], :));
    clim([0 1]);
    cb = colorbar;
    cb.Ticks = [0.25 0.75];
    cb.TickLabels = {'no', 'yes'};
end

function makeDegradationParameterFigure(T, outDir, colors)
    fig = figure('Units', 'centimeters', 'Position', [1 1 27 15]);
    hold on;
    degOrder = unique(T.Degradation, 'stable');
    groups = ["R", "L", "C"];
    cmat = [colors.blue; colors.green; colors.orange];
    for di = 1:numel(degOrder)
        for gi = 1:numel(groups)
            rows = T(T.Degradation == degOrder(di) & T.PhysicalGroup == groups(gi), :);
            vals = 100 * rows.PhysicalRelativeError;
            vals = vals(isfinite(vals));
            if isempty(vals), continue; end
            x = di + (gi - 2) * 0.18;
            scatter(x * ones(size(vals)), vals, 24, cmat(gi,:), 'filled', ...
                'MarkerFaceAlpha', 0.55, 'MarkerEdgeColor', 'none');
            plot([x-0.09 x+0.09], [median(vals) median(vals)], '-', ...
                'Color', cmat(gi,:), 'LineWidth', 1.5);
        end
    end
    yline(5, '--', '5\%', 'Color', colors.red, 'LineWidth', 1.2, ...
        'LabelHorizontalAlignment', 'left', 'Interpreter', 'latex');
    set(gca, 'YScale', 'log');
    ylim([1e-8 1e2]);
    xlim([0.4 numel(degOrder)+0.6]);
    xticks(1:numel(degOrder));
    xticklabels(degradationLabels(degOrder));
    xtickangle(30);
    ylabel('relative error in physical parameters (\%)', 'FontSize', 13);
    title('All element-level errors in the degradation campaign', 'FontSize', 14);
    grid on;
    groupLegend(cmat);
    set(gca, 'FontSize', 11, 'LineWidth', 0.8);
    exportBoth(fig, outDir, 'fig_supp_degradation_parameter_cloud');
end

function makeHumanCaseFigure(humanDir, outDir, colors, caseId, titleText)
    wave = readtable(fullfile(humanDir, caseId + "_waveforms.csv"), 'TextType', 'string');
    params = readtable(fullfile(humanDir, caseId + "_parameters.csv"), 'TextType', 'string');
    diag = readtable(fullfile(humanDir, caseId + "_diagnostics.csv"), 'TextType', 'string');
    params = addHumanPhysicalCoordinates(params);
    xmax = min(100, max(wave.t_ms));
    fig = figure('Units', 'centimeters', 'Position', [1 1 24 23]);
    tl = tiledlayout(4, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

    nexttile;
    hold on;
    plot(wave.t_ms, wave.vab_pu, '-', 'Color', colors.blue, 'LineWidth', 1.25);
    plot(wave.t_ms, wave.vbc_pu, '-', 'Color', colors.green, 'LineWidth', 1.25);
    plot(wave.t_ms, wave.vca_pu, '-', 'Color', colors.orange, 'LineWidth', 1.25);
    plot(wave.t_ms, wave.ia_pu, '--', 'Color', colors.red, 'LineWidth', 1.15);
    plot(wave.t_ms, wave.ib_pu, '--', 'Color', colors.purple, 'LineWidth', 1.15);
    plot(wave.t_ms, wave.ic_pu, '--', 'Color', [0.45 0.24 0.12], 'LineWidth', 1.15);
    xlim([0 xmax]); ylim([-1.14 1.14]); grid on;
    ylabel('p.u.', 'FontSize', 14);
    title(titleText, 'FontSize', 16);
    legend({'$v_{ab}$','$v_{bc}$','$v_{ca}$','$i_a$','$i_b$','$i_c$'}, ...
        'Location', 'northeast', 'NumColumns', 3, 'FontSize', 11, 'Color', 'w');
    set(gca, 'FontSize', 12, 'LineWidth', 0.9);

    plotPhysicalGroup(params, "R", "Recovered resistance ratios", colors.blue, xmax);
    plotPhysicalGroup(params, "L", "Recovered inductance ratios", colors.green, xmax);
    plotPhysicalGroup(params, "C", "Recovered capacitance ratios", colors.orange, xmax);
    xlabel(tl, 'time (ms)', 'FontSize', 14, 'Interpreter', 'latex');

    % Add compact diagnostic text to final axes.
    ax = gca;
    medCond = median(diag.ConditionNumber(isfinite(diag.ConditionNumber)));
    medPow = median(diag.PowerResidual(isfinite(diag.PowerResidual)));
    txt = sprintf('$\\mathrm{median}\\;\\kappa=%.2g$, $\\rho_p=%.2g$', medCond, medPow);
    text(ax, 0.02, 0.08, txt, 'Units', 'normalized', 'FontSize', 11, ...
        'BackgroundColor', 'w', 'Margin', 4, 'EdgeColor', 0.78 * [1 1 1]);

    safeId = strrep(strrep(caseId, '-', '_'), '+', 'p');
    exportBoth(fig, outDir, "fig_supp_human_" + safeId + "_4x1");
end

function params = addHumanPhysicalCoordinates(params)
    n = height(params);
    params.PhysicalGroup = strings(n,1);
    params.PhysicalNormalized = nan(n,1);
    for k = 1:n
        p = params.Parameter(k);
        if startsWith(p, "G_") || startsWith(p, "G")
            params.PhysicalGroup(k) = "R";
            if isfinite(params.NormalizedEstimate(k)) && params.NormalizedEstimate(k) ~= 0
                params.PhysicalNormalized(k) = 1 / params.NormalizedEstimate(k);
            end
        elseif startsWith(p, "R_") || startsWith(p, "R")
            params.PhysicalGroup(k) = "R";
            params.PhysicalNormalized(k) = params.NormalizedEstimate(k);
        elseif startsWith(p, "L_") || startsWith(p, "L")
            params.PhysicalGroup(k) = "L";
            params.PhysicalNormalized(k) = params.NormalizedEstimate(k);
        elseif startsWith(p, "C_") || startsWith(p, "C")
            params.PhysicalGroup(k) = "C";
            params.PhysicalNormalized(k) = params.NormalizedEstimate(k);
        end
    end
end

function plotPhysicalGroup(params, group, titleText, color, xmax)
    nexttile;
    rows = params(params.PhysicalGroup == group & params.t_ms <= xmax, :);
    hold on;
    yline(1, '--', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.0);
    yline(0.95, ':', 'Color', [0.65 0.65 0.65], 'LineWidth', 0.8);
    yline(1.05, ':', 'Color', [0.65 0.65 0.65], 'LineWidth', 0.8);
    paramsList = unique(rows.Parameter, 'stable');
    styles = {'-', '--', ':'};
    for k = 1:numel(paramsList)
        r = rows(rows.Parameter == paramsList(k), :);
        y = r.PhysicalNormalized;
        y(~isfinite(y)) = NaN;
        plot(r.t_ms, y, styles{mod(k-1, numel(styles))+1}, 'Color', color, ...
            'LineWidth', 1.45);
    end
    xlim([0 xmax]);
    if group == "C" && isempty(rows)
        ylim([0.8 1.2]);
        text(0.5, 0.52, 'not present in this equivalent', 'Units', 'normalized', ...
            'HorizontalAlignment', 'center', 'FontSize', 13, 'Color', [0.35 0.35 0.35]);
    else
        finiteY = rows.PhysicalNormalized(isfinite(rows.PhysicalNormalized));
        if isempty(finiteY)
            ylim([0.5 1.5]);
        else
            lo = max(0.5, min(0.92, min(finiteY)-0.04));
            hi = min(1.5, max(1.08, max(finiteY)+0.04));
            ylim([lo hi]);
        end
    end
    ylabel('$\hat{x}/x$', 'FontSize', 14);
    title(titleText, 'FontSize', 14);
    grid on;
    set(gca, 'FontSize', 12, 'LineWidth', 0.9);
end

function plotHeat(ax, M, winOrder, degOrder, titleText)
    axes(ax);
    imagesc(M);
    colorbar;
    title(titleText, 'FontSize', 13, 'Interpreter', 'latex');
    xticks(1:numel(winOrder));
    xticklabels(string(winOrder));
    yticks(1:numel(degOrder));
    yticklabels(degradationLabels(degOrder));
    xlabel('window (cycles)', 'FontSize', 12);
    set(gca, 'FontSize', 10, 'LineWidth', 0.8);
end

function labels = parameterLabels(params)
    labels = strings(size(params));
    for k = 1:numel(params)
        labels(k) = "$" + params(k) + "$";
        labels(k) = replace(labels(k), "_", "_");
    end
end

function C = groupColor(groups, colors)
    C = zeros(numel(groups), 3);
    for k = 1:numel(groups)
        switch groups(k)
            case "R"
                C(k,:) = colors.blue;
            case "L"
                C(k,:) = colors.green;
            case "C"
                C(k,:) = colors.orange;
            otherwise
                C(k,:) = colors.gray;
        end
    end
end

function o = groupOrder(groups)
    o = zeros(numel(groups), 1);
    for k = 1:numel(groups)
        switch groups(k)
            case "R"
                o(k) = 1;
            case "L"
                o(k) = 2;
            case "C"
                o(k) = 3;
            otherwise
                o(k) = 9;
        end
    end
end

function labels = degradationLabels(deg)
    labels = strings(size(deg));
    for k = 1:numel(deg)
        d = deg(k);
        d = replace(d, "_", " ");
        d = replace(d, "noise 60db", "60 dB noise");
        d = replace(d, "noise 40db", "40 dB noise");
        d = replace(d, "quantized 12bit", "12-bit ADC");
        d = replace(d, "gain mismatch", "gain mismatch");
        d = replace(d, "current delay", "current delay");
        d = replace(d, "delay noise", "delay + noise");
        labels(k) = d;
    end
end

function s = latexEscape(s)
    s = replace(string(s), "_", "\_");
end

function exportBoth(fig, outDir, baseName)
    pdfPath = fullfile(outDir, baseName + ".pdf");
    pngPath = fullfile(outDir, baseName + ".png");
    exportgraphics(fig, pdfPath, 'ContentType', 'vector');
    exportgraphics(fig, pngPath, 'Resolution', 300);
    close(fig);
    fprintf('  wrote %s\n', pngPath);
end

function groupLegend(cmat)
    % One legend entry per element class, independent of the plotting order.
    h = gobjects(1, 3);
    for k = 1:3
        h(k) = scatter(NaN, NaN, 28, cmat(k,:), 'filled');
    end
    legend(h, {'$R$', '$L$', '$C$'}, 'Location', 'southwest', 'FontSize', 12);
end

function decadeTicks(ax)
    % Labelled decades on a logarithmic axis that spans many of them.
    lim = ylim(ax);
    lo = floor(log10(lim(1)));
    hi = ceil(log10(lim(2)));
    step = max(1, ceil((hi - lo) / 6));
    ylim(ax, 10.^[lo hi]);
    yticks(ax, 10.^(lo:step:hi));
end
