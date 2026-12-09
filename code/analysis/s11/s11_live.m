function s11_live(logFile, tag, nStd, nRst, thr)
%S11_LIVE  Live per-cycle view of a Stage 11 run from its log only.
%
%   S11_LIVE(logFile, tag) reads the "pbit phase N check: ... read R = ..."
%   lines that the kit logs after every check of run TAG ('11a', '11a2'),
%   maps every check to its cycle and segment (the plan layout of
%   pbit_r4c5_stage11.m: one check, then per cycle nStd standard SET holds,
%   nRst RESET holds, the read hold, the test hold and the final read hold,
%   each followed by a check; defaults nStd 1, nRst 3) and prints one line
%   per cycle: test bias, R_std, RESET reads, R0, r1, q = r1 / R0 and the
%   final read; then switched / n per bias (q <= thr, default 0.75). The bias
%   order comes from the "STAGE11 plan <tag> bias order:" line. Raw CSV files
%   are not read, so it is safe while the run is in progress.
if nargin < 3 || isempty(nStd); nStd = 1; end
if nargin < 4 || isempty(nRst); nRst = 3; end
if nargin < 5 || isempty(thr); thr = 0.75; end
txt = fileread(logFile);
L = regexp(txt, '\r?\n', 'split');
iO = find(startsWith(L, ['STAGE11 plan ' tag ' bias order:']), 1, 'last');
iS = find(startsWith(L, ['STAGE11 run ' tag ' ']), 1, 'last');
if isempty(iO) || isempty(iS)
    fprintf('LIVE %s: run not started yet\n', tag);
    return;
end
Vs = sscanf(extractAfter(L{iO}, 'bias order:'), '%f').';
iE = numel(L);
for k = iS + 1:numel(L)
    if startsWith(L{k}, 'STAGE11 run ') || startsWith(L{k}, ['RESULT ' tag ' status'])
        iE = k;
        break;
    end
end
pat = 'pbit phase (\d+) check: (\w+) \(contact R = ([\d.eE+-]+) Ohm, read R = ([\d.eE+-]+) Ohm\)';
ph = zeros(0, 1);
rd = zeros(0, 1);
for k = iS:iE
    t = regexp(L{k}, pat, 'tokens', 'once');
    if ~isempty(t)
        ph(end + 1, 1) = str2double(t{1}); %#ok<AGROW>
        rd(end + 1, 1) = str2double(t{4}); %#ok<AGROW>
    end
end
nH = nStd + nRst + 3;                       % holds per cycle
read = nan(1, 1 + 2 * nH * numel(Vs) + 2);
read(ph) = rd;
fprintf('LIVE %s: %d cycles planned, last check phase %d, %d checks logged\n', tag, numel(Vs), max([ph; 0]), numel(ph));
Q = NaN(1, numel(Vs));
for c = 1:numel(Vs)
    j0 = nH * (c - 1);
    jS = j0 + (1:nStd);
    jR = jS(end) + (1:nRst);
    j0r = jR(end) + 1;
    jT = j0r + 1;
    j1r = jT + 1;
    if isnan(read(1 + 2 * jS(1)))
        break;                              % cycle not started
    end
    rS = read(1 + 2 * jS(end));
    rR = read(1 + 2 * jR);
    r0 = read(1 + 2 * j0r);
    r1 = read(1 + 2 * jT);
    rf = read(1 + 2 * j1r);
    Q(c) = r1 / r0;
    fprintf('LIVE %s CYC %d V %+.2f: R_std %.1f, RESET %s, R0 %.1f, r1 %.1f, q %.3f, final %.1f\n', tag, c, Vs(c), ...
            rS, sprintf('%.1f ', rR), r0, r1, Q(c), rf);
end
Vl = unique(Vs);
s = '';
for v = Vl
    g = abs(Vs - v) < 1e-9 & isfinite(Q);
    s = [s, sprintf('%+.2f: %d/%d  ', v, sum(Q(g) <= thr), sum(g))]; %#ok<AGROW>
end
fprintf('LIVE %s switched (q <= %.2f) per bias: %s\n', tag, thr, s);
end
