function plot_results(resultDir)
% Generate the four MATLAB plots from original CSVs or new simulation results.
% plot_results() reads the recovered outputs without running Python.
if nargin < 1
    resultDir = fullfile(fileparts(fileparts(mfilename('fullpath'))),'results');
end
figDir = fullfile(resultDir,'generated_figures');
if ~isfolder(figDir); mkdir(figDir); end
single = readtable(fullfile(resultDir,'single_knockout_MOMA.csv'));
doubleKO = readtable(fullfile(resultDir,'double_knockout_MOMA.csv'));
tradeoff = readtable(fullfile(resultDir,'FBA_production_growth_tradeoff.csv'));
maxValine = readtable(fullfile(resultDir,'maximum_valine_FBA.csv'));

figure('Color','w','Position',[100 100 1000 650]);
bar(single.Valine_secretion);
xticks(1:height(single)); xticklabels(single.Gene);
xlabel('Gene knockout'); ylabel('Valine secretion (mmol/gDW/h)');
title('Single Gene Knockout Screening using Linear MOMA');
yline(0.17,'r--','Assignment target'); grid on;
exportgraphics(gcf,fullfile(figDir,'Fig1_Single_Knockout_MOMA.png'),'Resolution',300);

idx = strcmp(string(doubleKO.Knockout),'lpd + tpiA');
assert(nnz(idx)==1,'Selected knockout not found.');
labels = [string(single.Gene); string(doubleKO.Knockout(idx))];
x = [single.Valine_secretion; doubleKO.Valine_secretion(idx)];
y = [single.Growth; doubleKO.Growth(idx)];
figure('Color','w','Position',[100 100 1100 700]);
scatter(x,y,90,'filled'); hold on;
xline(0.17,'r--','Valine target'); yline(0.35,'b--','Growth target');
for k = 1:numel(x)
    text(x(k)+0.012,y(k)+0.012,labels(k),'FontSize',9);
end
xlabel('L-valine secretion (mmol/gDW/h)'); ylabel('Growth rate (h^{-1})');
title('Growth-Production Trade-off: Linear MOMA'); grid on;
exportgraphics(gcf,fullfile(figDir,'Fig2_MOMA_Growth_Production.png'),'Resolution',300);

figure('Color','w','Position',[100 100 950 650]); hold on;
for label = ["Wild type","Delta lpd + Delta tpiA"]
    idx = strcmp(string(tradeoff.Strain),label);
    plot(tradeoff.Valine_target(idx),tradeoff.Growth(idx),'o-', ...
        'LineWidth',2,'DisplayName',char(label));
end
xlabel('Minimum valine secretion (mmol/gDW/h)'); ylabel('Maximum growth rate (h^{-1})');
title('FBA Production-Growth Trade-off'); legend('Location','best'); grid on;
exportgraphics(gcf,fullfile(figDir,'Fig3_FBA_Production_Growth.png'),'Resolution',300);

figure('Color','w','Position',[100 100 950 650]);
bar(maxValine.Maximum_valine);
xticks(1:height(maxValine)); xticklabels(maxValine.Strain);
ylabel('Maximum valine secretion (mmol/gDW/h)'); title('Maximum Valine Production: FBA');
grid on;
exportgraphics(gcf,fullfile(figDir,'Fig4_Maximum_Valine_FBA.png'),'Resolution',300);
end
