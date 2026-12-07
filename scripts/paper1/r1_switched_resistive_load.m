function r1_switched_resistive_load()
%R1_SWITCHED_RESISTIVE_LOAD Switched resistive load with 1 ms windows (Discussion).
%
% Delta of resistors of 20, 30, and 15 ohm with an ideal TRIAC in series with
% each branch.  Each branch closes 60 degrees after every zero crossing of the
% fundamental of its voltage and opens when its current crosses zero.  The
% voltage is that of the studies of the paper.  The identification uses only
% v_ab, v_bc, i_a, i_b, and i_c, with the windowed estimator without
% modification and the family delta_parallel_g.
%
% Windows of 0.5, 1, and 2 cycles (those of the paper) and of 0.05 cycles
% (1 ms, 20 samples) with a hop of 0.01 cycles.  With the short windows the
% conductance of each branch alternates between 1/R and zero according to the
% state of its switch.
%
% Run from the repository root (about 8 min):
%   matlab -batch "run('scripts/paper1/r1_switched_resistive_load.m')"
% Report: results/paper1/r1_switched_resistive_load.txt

outDir = paper1_setup();
fid = fopen(fullfile(outDir, 'r1_switched_resistive_load.txt'), 'w');
say = @(varargin) emit(fid, varargin{:});

config = nv3_default_config();
config.duration = 0.8;
config.fs = 20000;
config.f0 = 50;
config.adaptiveHarmonics = true;
config.harmonicCandidates = [1 3 5 7 9 11 13];
config.activeThreshold = 1e-3;
config.conditionLimit = 1e8;

R = [20 30 15];
alpha = 60 * pi / 180;
vabC = [100, 1, 0.00; 8, 5, 0.40; 4, 7, -1.00];
vbcC = [92, 1, -2.18; 6, 5, -0.75; 3, 7, 1.15];
truth = struct('Rab', R(1), 'Rbc', R(2), 'Rca', R(3));
names = fieldnames(truth);
[cycle, states] = triac_cycle(R, alpha, vabC, vbcC, config);
spc = round(config.fs / config.f0);

say('Delta of resistors of 20, 30, and 15 ohm with a TRIAC per branch, firing angle of 60 degrees.\n');
say('Conduction of each branch: %.3f %.3f %.3f of the cycle. All three at once: %.3f.\n', mean(states, 2), mean(all(states, 1)));
say('\nFIRST PART. Windows of the paper (0.5 to 2 cycles, hop of 0.1 cycles).\n');
say('Valid: fraction of windows with the validity flag of the estimator. rho_E: median of the power residual.\n');
say('R err.: maximum relative error of the median of the three resistances.\n\n');
say('%5s %6s | %6s | %9s | %9s\n', 'SNR', 'cyc.', 'Valid', 'rho_E', 'R err.');
for wc = [0.5 1 2]
    for snr = [Inf 60 40]
        r = identify(cycle, vabC, vbcC, config, snr, 11, truth, wc, 0.1);
        w = r.windows;
        e = 0;
        for k = 1:3
            e = max(e, abs(median(w.(names{k}), 'omitnan') / truth.(names{k}) - 1));
        end
        say('%5g %6.2g | %6.3f | %9.2e | %9.2e\n', snr, wc, mean(w.Valid > 0), median(w.PowerResidual, 'omitnan'), e);
    end
end

say('\nSECOND PART. Windows of 0.05 cycles (1 ms, 20 samples), hop of 0.01 cycles.\n');
say('During most of the cycle two branches conduct and the third one is open, so the conductance of each branch\n');
say('alternates between 1/R and zero. An open branch gives a conductance that is zero except for the noise, of\n');
say('either sign, and for this reason positive elements are not required here.\n');
say('rho_E<=5%%: fraction of windows with full rank, condition number below the limit, and rho_E <= 5 %%.\n');
say('no change: fraction of those windows in which no switch changes state (known from the simulation).\n');
say('recov.: fraction of the windows without a change of state that satisfy rho_E <= 5 %%.\n');
say('closed G err.: for each branch, the selected windows with G above half of its 90th percentile; relative\n');
say('error of the median of G with respect to 1/R, maximum of the three branches. open G: median of |G| R in the others.\n');
say('hit: fraction of the windows classified as closed branch in which the branch conducts during the whole window.\n');
say('paper rule: error of R with the rule of the paper as it stands (Valid and rho_E <= 5 %%, median of R).\n');
say('With noise: median / maximum of 5 realizations.\n\n');
say('%5s %5s | %9s %9s %6s | %-21s | %-9s | %7s | %-21s\n', 'SNR', 'real.', 'rho_E<=5%', 'no change', 'recov.', ...
    'closed G err.', 'open G', 'hit', 'paper rule');
G = {'Gab', 'Gbc', 'Gca'};
for snr = [Inf 60 40]
    seeds = 11;
    if isfinite(snr)
        seeds = 11:15;
    end
    res = zeros(numel(seeds), 7);
    for s = 1:numel(seeds)
        r = identify(cycle, vabC, vbcC, config, snr, seeds(s), truth, 0.05, 0.01);
        w = r.windows;
        np_ = numel(r.details(1).theta);
        sel = w.Rank >= np_ & w.ConditionNumber <= config.conditionLimit & w.PowerResidual <= 0.05;
        nw = height(w);
        nochange = false(nw, 1);
        closed = false(nw, 3);
        for k = 1:nw
            e = states(:, mod(r.details(k).indices - 1, spc) + 1);
            nochange(k) = all(all(e == e(:, 1)));
            closed(k, :) = all(e, 2)';
        end
        eg = 0; ab = 0; ac = zeros(1, 3);
        for k = 1:3
            g = w.(G{k});
            gs = sort(g(sel));
            threshold = 0.5 * gs(ceil(0.9 * numel(gs)));
            on = sel & g > threshold;
            eg = max(eg, abs(median(g(on)) * R(k) - 1));
            ab = max(ab, median(abs(g(sel & ~on))) * R(k));
            ac(k) = mean(closed(on, k));
        end
        adm = w.Valid > 0 & w.PowerResidual <= 0.05;
        ea = 0;
        for k = 1:3
            ea = max(ea, abs(median(w.(names{k})(adm), 'omitnan') / truth.(names{k}) - 1));
        end
        res(s, :) = [mean(sel), mean(nochange(sel)), mean(sel(nochange)), eg, ab, min(ac), ea];
    end
    m = median(res, 1);
    if numel(seeds) == 1
        t1 = sprintf('%.2e', res(1, 4));
        t2 = sprintf('%.2e', res(1, 7));
    else
        t1 = sprintf('%.2e / %.2e', m(4), max(res(:, 4)));
        t2 = sprintf('%.2e / %.2e', m(7), max(res(:, 7)));
    end
    say('%5g %5d | %9.3f %9.3f %6.3f | %-21s | %-9.1e | %7.3f | %-21s\n', snr, numel(seeds), m(1), m(2), m(3), t1, m(5), m(6), t2);
end
say('\nend\n');
fclose(fid);
end

function r = identify(cycle, vabC, vbcC, config, snr, seed, truth, wc, hop)
data = make_record(cycle, vabC, vbcC, config, snr, seed);
data.model = 'delta_parallel_g';
data.truth = truth;
r = nv3_identify_three_wire_windowed(data, config, struct('model', 'delta_parallel_g', ...
    'windowCycles', wc, 'hopCycles', hop, 'adaptiveHarmonics', true, 'f0', 50));
end

function [cycle, states] = triac_cycle(R, alpha, vabC, vbcC, config)
% One cycle in periodic steady state: line currents (3 x samples) and state of each branch.
spc = round(config.fs / config.f0);
T = 1 / config.f0;
w = 2 * pi * config.f0;
over = 16;                                   % fine grid to locate firing and extinction
nf = over * spc;
dtf = T / nf;
tf = (0:nf - 1)' * dtf;
wave = @(c, t) sum(c(:, 1)' .* cos(w * t * c(:, 2)' + c(:, 3)'), 2);
v = [wave(vabC, tf), wave(vbcC, tf)];
v(:, 3) = -v(:, 1) - v(:, 2);
ib = zeros(2 * nf, 3);
on = false(2 * nf, 3);
for k = 1:3
    X = fft(v(:, k));
    psi = angle(X(2)) + pi / 2;              % fundamental: |V| sin(w t + psi)
    m0 = ceil((psi - alpha) / pi);
    tk = (alpha - psi + (m0:m0 + 5) * pi) / w;
    tk = tk(tk >= 0 & tk < 2 * T);
    for t0 = tk
        x = t0 / dtf;
        j = floor(x);
        f = x - j;
        s0 = sign(v(mod(j, nf) + 1, k) * (1 - f) + v(mod(j + 1, nf) + 1, k) * f);
        j = ceil(x - 1e-9);
        while j < 2 * nf && v(mod(j, nf) + 1, k) * s0 > 0
            on(j + 1, k) = true;
            j = j + 1;
        end
    end
    ib(:, k) = on(:, k) .* repmat(v(:, k), 2, 1) / R(k);
end
sel = nf + (1:over:nf);                      % second period, sampled at fs
iab = ib(sel, 1); ibc = ib(sel, 2); ica = ib(sel, 3);
cycle = [iab - ica, ibc - iab, ica - ibc]';
states = on(sel, :)';
end

function data = make_record(cycle, vabC, vbcC, config, snr, seed)
% Record in periodic steady state: analytical voltages and the currents of the cycle repeated.
n = round(config.duration * config.fs);
spc = round(config.fs / config.f0);
t = (0:n - 1)' / config.fs;
w = 2 * pi * config.f0;
wave = @(c) sum(c(:, 1)' .* cos(w * t * c(:, 2)' + c(:, 3)'), 2);
data = struct('t', t, 'fs', config.fs, 'f0', config.f0);
data.vab = wave(vabC);
data.vbc = wave(vbcC);
data.vca = -data.vab - data.vbc;
rep = n / spc;
data.ia = repmat(cycle(1, :)', rep, 1);
data.ib = repmat(cycle(2, :)', rep, 1);
data.ic = repmat(cycle(3, :)', rep, 1);
if isfinite(snr)
    rng(seed);
    for f = {'vab', 'vbc', 'vca', 'ia', 'ib', 'ic'}
        x = data.(f{1});
        data.(f{1}) = x + sqrt(mean(x .^ 2)) * 10 ^ (-snr / 20) * randn(size(x));
    end
end
end

function emit(fid, varargin)
fprintf(varargin{:});
fprintf(fid, varargin{:});
end
