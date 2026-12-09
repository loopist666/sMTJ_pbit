function pv_rpre(dirs, names)
% PV_RPRE  P(switched up) of the RESET attempts of pv runs per |V| and per
% R_pre bin (the read after the SET hold), from write_holds.csv.
edges = [0 45 60 80 Inf];
for d = 1:numel(dirs)
    T = readtable(fullfile(dirs{d}, 'write_holds.csv'));
    a = T(T.bias_V < 0, :);
    sw = a.ratio > 1.15;
    v = round(abs(a.bias_V), 3);
    fprintf('== %s: %d attempts, R_pre median %.1f, quartiles %.1f / %.1f, range %.1f..%.1f Ohm\n', names{d}, ...
            height(a), median(a.R_pre_Ohm), prctile(a.R_pre_Ohm, 25), prctile(a.R_pre_Ohm, 75), ...
            min(a.R_pre_Ohm), max(a.R_pre_Ohm));
    fprintf('   fraction R_pre > 60 / 80 / 90 / 100 Ohm: %.2f / %.2f / %.2f / %.2f\n', mean(a.R_pre_Ohm > 60), ...
            mean(a.R_pre_Ohm > 80), mean(a.R_pre_Ohm > 90), mean(a.R_pre_Ohm > 100));
    uv = unique(v).';
    hdr = sprintf('%8s', 'R_pre');
    for x = uv; hdr = [hdr sprintf('  %7.2fV', x)]; end %#ok<AGROW>
    fprintf('   %s\n', hdr);
    for b = 1:numel(edges) - 1
        in = a.R_pre_Ohm >= edges(b) & a.R_pre_Ohm < edges(b + 1);
        row = sprintf('%3.0f-%-4.0f', edges(b), min(edges(b + 1), 999));
        for x = uv
            s = in & v == x;
            if any(s)
                row = [row sprintf('  %2d/%-2d   ', sum(sw(s)), sum(s))]; %#ok<AGROW>
            else
                row = [row sprintf('  %-8s', '-')]; %#ok<AGROW>
            end
        end
        fprintf('   %s\n', row);
    end
    k = a.R_pre_Ohm < 80;
    fprintf('   P(|V|) with R_pre < 80 Ohm:');
    for x = uv
        s = k & v == x;
        fprintf(' %.2f:%d/%d', x, sum(sw(s)), sum(s));
    end
    fprintf('\n');
    fprintf('   HRS read after a switch: median %.1f Ohm; ratio medians per |V|:', median(a.R_post_Ohm(sw)));
    for x = uv
        s = sw & v == x;
        fprintf(' %.2f:%.2f', x, median(a.ratio(s)));
    end
    fprintf('\n');
    p = T(T.bias_V > 0, :);
    fprintf('   SET holds: %d, read after median %.1f Ohm; SET from HRS (R_pre > 1.3 x the previous SET read) n/a\n', ...
            height(p), median(p.R_post_Ohm));
end
end
