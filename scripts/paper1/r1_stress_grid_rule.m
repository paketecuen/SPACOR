function r1_stress_grid_rule()
%R1_STRESS_GRID_RULE The 144 configurations of the study behind Table IV.
%
% Same grid and same signals as run_three_wire_stress_campaign('full').  For
% each configuration the report also gives the result of the observable rule
% of Eq. (32): coverage >= 0.80, power residual <= 0.05, and median condition
% number <= kappa_max.
%
% Run from the repository root:
%   matlab -batch "run('scripts/paper1/r1_stress_grid_rule.m')"
% Report: results/paper1/r1_stress_grid_rule.txt

outDir = paper1_setup();
fid = fopen(fullfile(outDir, 'r1_stress_grid_rule.txt'), 'w');
cleanup = onCleanup(@() fclose(fid));
config = nv3_default_config();

emit(fid, '%-18s %-15s %-4s %-6s %-5s | %7s %9s %9s %9s %9s %7s | %s\n', 'model', 'scenario', ...
    'SNR', 'delay', 'cyc.', 'cover.', 'kappa', 'eq.res.', 'pow.res.', 'max.err', 'passive', 'rule');
for model = {'delta_parallel_gl', 'wye_series_rl'}
    for scenario = {'fundamental', 'weak_harmonics', 'rich_harmonics'}
        for snr = [Inf 60 40]
            for deg = {'none', 'current_delay_50us'}
                for wc = [0.25 0.5 1 2]
                    opts = scenario_options(model{1}, scenario{1});
                    opts.noiseSnrDb = snr;
                    if strcmp(model{1}, 'delta_parallel_gl')
                        data = nv3_synthetic_delta_parallel_case(config, opts);
                    else
                        data = nv3_synthetic_wye_series_case(config, opts);
                    end
                    if strcmp(deg{1}, 'current_delay_50us')
                        data = nv3_apply_measurement_degradation(data, struct('currentDelaySec', 50e-6));
                    end
                    r = nv3_identify_three_wire_windowed(data, config, struct('harmonics', 'adaptive', ...
                        'windowCycles', wc, 'hopCycles', min(0.1, wc / 2)));
                    u = r.summary.Properties.UserData;
                    e = r.summary.RelativeError(isfinite(r.summary.RelativeError));
                    if isempty(e), emax = NaN; else, emax = max(e); end
                    rule = u.ValidCoverage >= 0.80 && u.MedianPowerResidual <= 0.05 && u.MedianCondition <= 1e8;
                    txt = 'reject'; if rule, txt = 'accept'; end
                    emit(fid, '%-18s %-15s %-4g %-6s %-5g | %7.3f %9.2e %9.2e %9.2e %9.2e %7.3f | %s\n', ...
                        model{1}, scenario{1}, snr, ternary(strcmp(deg{1}, 'none'), 'no', '50us'), wc, ...
                        u.ValidCoverage, u.MedianCondition, u.MedianEquationResidual, u.MedianPowerResidual, ...
                        emax, mean(r.windows.Passive > 0), txt);
                end
            end
        end
    end
end
end

function s = ternary(c, a, b)
if c, s = a; else, s = b; end
end

function opts = scenario_options(model, scenario)
% Literal copy of scenario_options in run_three_wire_stress_campaign.m
opts = struct();
switch model
    case 'delta_parallel_gl'
        switch scenario
            case 'fundamental'
                opts.vabComponents = [100, 1, 0.00];
                opts.vbcComponents = [92, 1, -2.18];
            case 'weak_harmonics'
                opts.vabComponents = [100, 1, 0.00; 0.60, 5, 0.40; 0.30, 7, -1.00];
                opts.vbcComponents = [92, 1, -2.18; 0.45, 5, -0.75; 0.25, 7, 1.15];
            case 'rich_harmonics'
                opts.vabComponents = [100, 1, 0.00; 8, 5, 0.40; 4, 7, -1.00];
                opts.vbcComponents = [92, 1, -2.18; 6, 5, -0.75; 3, 7, 1.15];
        end
    case 'wye_series_rl'
        switch scenario
            case 'fundamental'
                opts.iaComponents = [10.0, 1, 0.10];
                opts.ibComponents = [8.0, 1, -2.05];
            case 'weak_harmonics'
                opts.iaComponents = [10.0, 1, 0.10; 0.10, 5, -0.30; 0.05, 7, 1.20];
                opts.ibComponents = [8.0, 1, -2.05; 0.08, 5, 0.85; 0.04, 7, -1.40];
            case 'rich_harmonics'
                opts.iaComponents = [10.0, 1, 0.10; 0.90, 5, -0.30; 0.45, 7, 1.20];
                opts.ibComponents = [8.0, 1, -2.05; 0.70, 5, 0.85; 0.25, 7, -1.40];
        end
end
end

function emit(fid, varargin)
fprintf(1, varargin{:});
fprintf(fid, varargin{:});
end
