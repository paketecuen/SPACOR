function r1_repeatable_components()
%R1_REPEATABLE_COMPONENTS Frequency components that repeat from cycle to cycle (Section III-B).
%
% For the 36 records of the study behind Table IV (two loads, three
% scenarios, three noise levels, with and without the 50 us delay), the
% harmonic content of the regressor signals is computed separately for the
% even and for the odd cycles of the record.  A harmonic order is counted
% when the joint amplitude of the half-sum of the two phasors exceeds five
% times that of their half-difference, which contains only noise.  Each
% counted component provides four real equations, and the two loads have six
% parameters.  The estimator is not used.
%
% Run from the repository root:
%   matlab -batch "run('scripts/paper1/r1_repeatable_components.m')"
% Report: results/paper1/r1_repeatable_components.txt

outDir = paper1_setup();
fid = fopen(fullfile(outDir, 'r1_repeatable_components.txt'), 'w');
cleanup = onCleanup(@() fclose(fid));
config = nv3_default_config();
hmax = 13;
threshold = 5;

emit(fid, '%-18s %-15s %-4s %-6s | %-10s %9s | %s\n', 'model', 'scenario', 'SNR', 'delay', ...
    'orders', 'equations', 'six parameters');
for model = {'delta_parallel_gl', 'wye_series_rl'}
    for scenario = {'fundamental', 'weak_harmonics', 'rich_harmonics'}
        for snr = [Inf 60 40]
            for deg = {'none', 'current_delay_50us'}
                opts = scenario_options(model{1}, scenario{1});
                opts.noiseSnrDb = snr;
                if strcmp(model{1}, 'delta_parallel_gl')
                    data = nv3_synthetic_delta_parallel_case(config, opts);
                    channels = {data.vab, data.vbc};
                else
                    data = nv3_synthetic_wye_series_case(config, opts);
                    channels = {data.ia, data.ib};
                end
                if strcmp(deg{1}, 'current_delay_50us')
                    data = nv3_apply_measurement_degradation(data, struct('currentDelaySec', 50e-6));
                    if strcmp(model{1}, 'wye_series_rl')
                        channels = {data.ia, data.ib};
                    end
                end
                orders = repeatable_orders(channels, round(config.fs / config.f0), hmax, threshold);
                equations = 4 * numel(orders);
                verdict = 'not determined'; if equations >= 6, verdict = 'determined'; end
                emit(fid, '%-18s %-15s %-4g %-6s | %-10s %9d | %s\n', model{1}, scenario{1}, snr, ...
                    ternary(strcmp(deg{1}, 'none'), 'no', '50us'), strjoin(string(orders), ','), ...
                    equations, verdict);
            end
        end
    end
end
end

function orders = repeatable_orders(channels, samplesPerCycle, hmax, threshold)
% Orders whose content is the same in the even and in the odd cycles.
amplitude = zeros(1, hmax);
noise = zeros(1, hmax);
for k = 1:numel(channels)
    x = channels{k}(:);
    cycles = floor(numel(x) / samplesPerCycle);
    blocks = reshape(x(1:cycles * samplesPerCycle), samplesPerCycle, cycles);
    even = fft(mean(blocks(:, 1:2:end), 2));
    odd = fft(mean(blocks(:, 2:2:end), 2));
    even = even(2:hmax + 1).';
    odd = odd(2:hmax + 1).';
    amplitude = amplitude + abs((even + odd) / 2) .^ 2;
    noise = noise + abs((even - odd) / 2) .^ 2;
end
amplitude = sqrt(amplitude);
noise = sqrt(noise);
orders = find(amplitude > threshold * noise & amplitude > 1e-9 * max(amplitude));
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
