function r1_degradation_rule_summary()
%R1_DEGRADATION_RULE_SUMMARY Rule of Eq. (32) and accuracy in the degradation study.
%
% Runs run_three_wire_geometric_degradation_campaign('full') (28
% configurations) and counts, for the practical windows of 0.5 to 2 cycles,
% the configurations accepted by the observable rule of Eq. (32) and,
% separately, those whose maximum error with respect to the simulated
% parameters is at most 5 %.
%
% Run from the repository root:
%   matlab -batch "run('scripts/paper1/r1_degradation_rule_summary.m')"
% Report: results/paper1/r1_degradation_rule_summary.txt
% The campaign also writes its own CSV files and figures in
% matlab/legacy/runtime/three_wire_validation/results/.

outDir = paper1_setup();
campaign = run_three_wire_geometric_degradation_campaign('full');
s = campaign.summary;
fid = fopen(fullfile(outDir, 'r1_degradation_rule_summary.txt'), 'w');
cleanup = onCleanup(@() fclose(fid));

emit(fid, 'Observable rule: coverage >= 0.80, kappa <= 1e8, power residual <= 0.05.\n');
emit(fid, '%-22s %5s %8s %8s %10s %10s %9s %7s %7s\n', 'degradation', 'cyc.', 'cover.', ...
    'kappa', 'eq.res.', 'pow.res.', 'max.err', 'rule', 'within');
for k = 1:height(s)
    emit(fid, '%-22s %5.2f %8.3f %8.1f %10.2e %10.2e %9.2e %7s %7s\n', s.Degradation{k}, ...
        s.WindowCycles(k), s.Coverage(k), s.MedianCondition(k), s.MedianEquationResidual(k), ...
        s.MedianPowerResidual(k), s.MaxRelativeError(k), yesno(s.RuleAccepted(k), 'accept', 'reject'), ...
        yesno(s.ErrorWithinBand(k), 'yes', 'no'));
end

p = s(s.WindowCycles >= 0.5, :);
emit(fid, '\nPractical windows (0.5-2 cycles): %d configurations.\n', height(p));
emit(fid, '  accepted by the observable rule (true values not used): %d\n', sum(p.RuleAccepted));
emit(fid, '  maximum error <= 5 %% with respect to the simulated values: %d\n', sum(p.ErrorWithinBand));
emit(fid, '  accepted and within 5 %%:                                 %d\n', sum(p.RuleAccepted & p.ErrorWithinBand));
delay = contains(p.Degradation, 'delay');
groups = {'without delay', ~delay; 'with 50 us delay', delay};
for g = 1:2
    q = p(groups{g, 2}, :);
    emit(fid, '  %-17s n=%2d  max. error: %.2e-%.2e   power res.: %.2e-%.2e   equation res.: %.2e-%.2e\n', ...
        groups{g, 1}, height(q), min(q.MaxRelativeError), max(q.MaxRelativeError), ...
        min(q.MedianPowerResidual), max(q.MedianPowerResidual), ...
        min(q.MedianEquationResidual), max(q.MedianEquationResidual));
end
q = p(strcmp(p.Degradation, 'noise_40db'), :);
emit(fid, '  power residual with 40 dB noise (no delay): %.2e-%.2e\n', ...
    min(q.MedianPowerResidual), max(q.MedianPowerResidual));
end

function s = yesno(c, a, b)
if c, s = a; else, s = b; end
end

function emit(fid, varargin)
fprintf(1, varargin{:});
fprintf(fid, varargin{:});
end
