function r1_window_dispersion()
%R1_WINDOW_DISPERSION Error, dispersion between windows, and window length.
%
% Weak-harmonics scenario of the study behind Table IV (fifth and seventh
% harmonics of 0.6 % and 0.3 % in the voltage for the delta load; 1 % and
% 0.5 % in the current for the wye load) and, as a reference, the
% rich-harmonics scenario.  Estimator without modification.  The report gives
% the error of the median parameters, the dispersion of the estimates between
% windows (interquartile range relative to the median), which is observable,
% and the result of the rule of Eq. (32) for windows of 0.5 to 10 cycles.
%
% Run from the repository root:
%   matlab -batch "run('scripts/paper1/r1_window_dispersion.m')"
% Report: results/paper1/r1_window_dispersion.txt

outDir = paper1_setup();
fid = fopen(fullfile(outDir, 'r1_window_dispersion.txt'), 'w');
cleanup = onCleanup(@() fclose(fid));
config = nv3_default_config();

emit(fid, 'max.err: maximum relative error of the median. rel. IQR: maximum of IQR/|median| over the parameters.\n');
emit(fid, '%-18s %-6s %-4s %-5s | %7s %9s %9s %9s %9s | %s\n', 'model', 'scen.', 'SNR', 'cyc.', ...
    'cover.', 'kappa', 'pow.res.', 'max.err', 'rel. IQR', 'rule (32)');
cases = {'delta_parallel_gl', 'weak'; 'wye_series_rl', 'weak'; 'delta_parallel_gl', 'rich'; 'wye_series_rl', 'rich'};
for c = 1:size(cases, 1)
    for snr = [60 40]
        for wc = [0.5 1 2 5 10]
            opts = scenario_options(cases{c, 1}, cases{c, 2});
            opts.noiseSnrDb = snr;
            if strcmp(cases{c, 1}, 'delta_parallel_gl')
                data = nv3_synthetic_delta_parallel_case(config, opts);
            else
                data = nv3_synthetic_wye_series_case(config, opts);
            end
            r = nv3_identify_three_wire_windowed(data, config, struct('harmonics', 'adaptive', ...
                'windowCycles', wc, 'hopCycles', 0.1));
            u = r.summary.Properties.UserData;
            ok = isfinite(r.summary.RelativeError);
            rule = u.ValidCoverage >= 0.80 && u.MedianPowerResidual <= 0.05 && u.MedianCondition <= 1e8;
            txt = 'reject'; if rule, txt = 'accept'; end
            emit(fid, '%-18s %-6s %-4g %-5g | %7.3f %9.2e %9.2e %9.2e %9.2e | %s\n', cases{c, 1}, cases{c, 2}, ...
                snr, wc, u.ValidCoverage, u.MedianCondition, u.MedianPowerResidual, ...
                max(r.summary.RelativeError(ok)), max(r.summary.IQR(ok) ./ abs(r.summary.Median(ok))), txt);
        end
    end
end
end

function opts = scenario_options(model, scenario)
% Literal copy of scenario_options in run_three_wire_stress_campaign.m
opts = struct();
switch model
    case 'delta_parallel_gl'
        switch scenario
            case 'weak'
                opts.vabComponents = [100, 1, 0.00; 0.60, 5, 0.40; 0.30, 7, -1.00];
                opts.vbcComponents = [92, 1, -2.18; 0.45, 5, -0.75; 0.25, 7, 1.15];
            case 'rich'
                opts.vabComponents = [100, 1, 0.00; 8, 5, 0.40; 4, 7, -1.00];
                opts.vbcComponents = [92, 1, -2.18; 6, 5, -0.75; 3, 7, 1.15];
        end
    case 'wye_series_rl'
        switch scenario
            case 'weak'
                opts.iaComponents = [10.0, 1, 0.10; 0.10, 5, -0.30; 0.05, 7, 1.20];
                opts.ibComponents = [8.0, 1, -2.05; 0.08, 5, 0.85; 0.04, 7, -1.40];
            case 'rich'
                opts.iaComponents = [10.0, 1, 0.10; 0.90, 5, -0.30; 0.45, 7, 1.20];
                opts.ibComponents = [8.0, 1, -2.05; 0.70, 5, 0.85; 0.25, 7, -1.40];
        end
end
end

function emit(fid, varargin)
fprintf(1, varargin{:});
fprintf(fid, varargin{:});
end
