function jpke_R3_export_latex_tables(Tscenario,Tchannels,outdir)
% Standalone journal-ready LaTeX tabulars; raw CSVs retain full precision.
if ~exist(outdir,'dir'),mkdir(outdir);end
fp=fopen(fullfile(outdir,'R3_tax_only_comparison.tex'),'w');
assert(fp>0,'Cannot open R3_tax_only_comparison.tex');
cleanup=onCleanup(@()fclose(fp));
fprintf(fp,'%% R3 tax-only results; generated from full-precision MATLAB values.\n');
fprintf(fp,'\\begin{tabular}{lrrrrrrl}\n\\hline\n');
fprintf(fp,'Scenario & $\\mu_\\theta$ & $\\theta^*$ & $u^*$ & $k^*$ & $e^*$ & $b^*$ & Type \\\\\n\\hline\n');
for i=1:height(Tscenario)
    if Tscenario.Admissible(i)
        row={Tscenario.Scenario{i},jpke_R3_format_number(Tscenario.Mu(i)), ...
            jpke_R3_format_number(Tscenario.Theta(i)),jpke_R3_format_number(Tscenario.U(i)), ...
            jpke_R3_format_number(Tscenario.K(i)),jpke_R3_format_number(Tscenario.Employment(i)), ...
            jpke_R3_format_number(Tscenario.Debt(i)),Tscenario.Classification{i}};
        fprintf(fp,'%s & %s & %s & %s & %s & %s & %s & %s \\\\\n',row{:});
    end
end
fprintf(fp,'\\hline\n\\end{tabular}\n');
clear cleanup;
fp=fopen(fullfile(outdir,'R3_four_channels.tex'),'w');
assert(fp>0,'Cannot open R3_four_channels.tex');
cleanup=onCleanup(@()fclose(fp));
fprintf(fp,'%% R3 LOCAL progressivity effects evaluated at the D1 reference state.\n');
fprintf(fp,'\\begin{tabular}{lrr}\n\\hline\n');
fprintf(fp,'Channel & Benchmark & Neutral average rate \\\\\n\\hline\n');
metrics={'Public investment/crowding-in','Saving redistribution', ...
    'Tax leakage','After-tax profitability','Total $u_\varepsilon^*$'};
cols={'PublicInvestment','SavingRedistribution','TaxLeakage','Profitability','Total'};
for j=1:numel(cols)
    a=jpke_R3_format_number(Tchannels.(cols{j})(1));
    b=jpke_R3_format_number(Tchannels.(cols{j})(2));
    fprintf(fp,'%s & $%s$ & $%s$ \\\\\n',metrics{j},a,b);
end
fprintf(fp,'\\hline\n\\end{tabular}\n');
end
