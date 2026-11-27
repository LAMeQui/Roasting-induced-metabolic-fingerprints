% Darcy Ribeiro State University of Northern Rio de Janeiro (PPGCN-UENF)
% Federal Institute of Fluminense  – ALEGRE CAMPUS (IFES)
% Analytical, Metabolomics and Chemometrics Laboratory (LAMeQUI)

% PHD Student: M.Sc.Tayná da Silva Picanço
% Advisor: Ph.D. Murilo de Oliveira Souza

% Routine 3 for Matlab version R2018a
% BOXPLOT Paired In Natura (class 1) vs. Roasted Coffee (class 2) 

clear all; close all; clc;

%% PATH AND FILE

cd('C:\Users\pican\OneDrive\04. QUIMIOMETRIA\MatLab\Artigo_Cafe_In_Torrado\Artigo_Ultima\Após a Curadoria\8. Boxplot pareado');

arquivo  = 'PCA_Data_Bio_Auto_Latest.xlsx';
aba      = 'Data';
rangeVar = 'B1:BN1';      % names of the metabolites
rangeX   = 'B2:BN55';     % data
rangeCl  = 'BO2:BO55';    % class (1 = in natura, 2 = torrado)
rangeNom = 'A2:A55';      % sample names

pareamentoPorOrdem = false;  % true = match based on the order of the rows (use only if there is no ID)

%% IMPORT

[~, varNames] = xlsread(arquivo, aba, rangeVar);
classe        = xlsread(arquivo, aba, rangeCl);
[~,~,raw]     = xlsread(arquivo, aba, rangeX);
[~,~,rawNom]  = xlsread(arquivo, aba, rangeNom);

samples = cellfun(@(s) num2str(s), rawNom, 'UniformOutput', false);

% Convert to numeric (accepts decimal commas and cells that are already numeric)
X = nan(size(raw));
for r = 1:size(raw,1)
    for c = 1:size(raw,2)
        v = raw{r,c};
        if isnumeric(v)
            X(r,c) = v;
        else
            X(r,c) = str2double(strrep(v, ',', '.'));
        end
    end
end

numVars = min(length(varNames), size(X,2));
varNames = varNames(1:numVars);
X = X(:,1:numVars);

%% IDENTIFICATION OF PAIRS
idx_nat = find(classe == 1);
idx_tor = find(classe == 2);

if pareamentoPorOrdem
    nPares = min(length(idx_nat), length(idx_tor));
    ia = (1:nPares)'; ib = (1:nPares)';
    id_pares = (1:nPares)';
else
    % Extracts only the digits from the name (ex.: G39 -> 39)
    id_nat = cellfun(@(s) str2double(regexprep(s,'\D','')), samples(idx_nat));
    id_tor = cellfun(@(s) str2double(regexprep(s,'\D','')), samples(idx_tor));

    if numel(unique(id_nat)) ~= numel(id_nat) || numel(unique(id_tor)) ~= numel(id_tor)
        warning('IDs repetidos dentro de uma classe: revise a regra de extracao do ID.');
    end
    [id_pares, ia, ib] = intersect(id_nat, id_tor);
    nPares = length(id_pares);
end

Xnat = X(idx_nat(ia), :);
Xtor = X(idx_tor(ib), :);

fprintf('Amostras in natura: %d | torradas: %d | PARES: %d\n', ...
    length(idx_nat), length(idx_tor), nPares);
if nPares ~= length(idx_nat) || nPares ~= length(idx_tor)
    warning('Nem todas as amostras formaram par. Confira os nomes!');
end

%% PRE-ALLOCATION
Variable     = cell(numVars,1);
Mean_natura  = nan(numVars,1);
Mean_roasted = nan(numVars,1);
Mean_diff    = nan(numVars,1);
Test_used    = cell(numVars,1);
P_value      = nan(numVars,1);
Significance = cell(numVars,1);

boxColors = [0.00 0.50 0.00;     % verde escuro = in natura
             0.84 0.15 0.16];    % vermelho     = torrado

%% PAIRED STATISTICAL TESTS
for i = 1:numVars
    g1 = Xnat(:,i);  g2 = Xtor(:,i);
    valid = ~isnan(g1) & ~isnan(g2);     % descarta apenas os pares incompletos
    g1 = g1(valid);  g2 = g2(valid);

    Variable{i} = varNames{i};
    if isempty(g1), Test_used{i}='insufficient'; Significance{i}='nd'; continue; end

    Mean_natura(i)  = mean(g1);
    Mean_roasted(i) = mean(g2);
    dif = g1 - g2;
    Mean_diff(i)    = mean(dif);

    if length(dif) < 3
        Test_used{i} = 'insufficient'; Significance{i} = 'nd'; continue;
    end

    try, [~,p_norm] = jbtest(dif); catch, p_norm = 0; end

    try
        if p_norm > 0.05
            [~,p] = ttest(g1, g2);  Test_used{i} = 'Paired t-test';
        else
            p = signrank(g1, g2);   Test_used{i} = 'Wilcoxon signed-rank';
        end
    catch
        p = NaN; Test_used{i} = 'error';
    end
    P_value(i) = p;

    if isnan(p),    Significance{i} = 'nd';
    elseif p<0.001, Significance{i} = '***';
    elseif p<0.01,  Significance{i} = '**';
    elseif p<0.05,  Significance{i} = '*';
    else,           Significance{i} = 'ns';
    end
end

%% CORRECTION FOR MULTIPLE TESTING (Benjamini-Hochberg, without a toolbox)
Q_value = nan(numVars,1);
ok = ~isnan(P_value);
pv = P_value(ok);
[ps, ord] = sort(pv);
m = numel(ps);
q = ps .* m ./ (1:m)';
q = flipud(cummin(flipud(q)));
q = min(q, 1);
qq = nan(size(pv)); qq(ord) = q;
Q_value(ok) = qq;

fprintf('\n--- Metabolitos significativos (p < 0.05) ---\n');
for i = 1:numVars
    if ~isnan(P_value(i)) && P_value(i) < 0.05
        fprintf('  [%2d] %-40s p=%.4f  q=%.4f  %s\n', i, varNames{i}, P_value(i), Q_value(i), Significance{i});
    end
end
fprintf('---------------------------------------------\n\n');

%% FIGURE 1 - ALL METABOLITES
nCols = 6;
nRows = ceil(numVars / nCols);
fig1 = figure('Units','normalized','Position',[0.01 0.01 0.98 0.94]);

for i = 1:numVars
    ax = subplot(nRows, nCols, i);
   fs = 5;  nome = varNames{i};  p = P_value(i);  sig = Significance{i};
    g1 = Xnat(:,i);  g2 = Xtor(:,i);
    valid = ~isnan(g1) & ~isnan(g2);
    g1 = g1(valid);  g2 = g2(valid);

    if ~isempty(g1)
        grp = [ones(length(g1),1); 2*ones(length(g2),1)];
        boxplot([g1; g2], grp, 'Labels',{'In Natura','Roasted'}, 'Symbol','o', ...
            'OutlierSize',3, 'Colors',boxColors, 'ColorGroup',grp);

        L = findobj(ax,'Type','line');
        for li = 1:length(L)
            xd = get(L(li),'XData');
            if ~isempty(xd)
                if mean(xd(~isnan(xd))) < 1.5, set(L(li),'Color',boxColors(1,:));
                else,                           set(L(li),'Color',boxColors(2,:));
                end
            end
        end

        
    end

    title(strrep(nome,'_',' '), 'FontSize',fs+0.5, 'Interpreter','none');
    set(ax, 'FontSize',fs, 'XTickLabel',{'In Natura','Roasted'});

    yl = ylim;  ypos = yl(2) - 0.05*(yl(2)-yl(1));
    if isnan(p)
        text(1.5,ypos,'nd','HorizontalAlignment','center','FontSize',fs,'FontWeight','bold');
    elseif strcmp(sig,'ns')
        text(1.5,ypos,sprintf('p=%.3f',p),'HorizontalAlignment','center','FontSize',fs,'FontWeight','bold');
    else
        text(1.5,ypos,sprintf('p=%.3f %s',p,sig),'HorizontalAlignment','center', ...
            'FontSize',fs+0.5,'FontWeight','bold','Color',[0.8 0 0]);
    end
end
annotation(fig1,'textbox',[0 0.97 1 0.03], ...
    'String','Coffee Metabolites — In Natura vs. Roasted (paired)', ...
    'HorizontalAlignment','center','FontSize',12,'FontWeight','bold', ...
    'EdgeColor','none','Interpreter','none');
print(fig1,'boxplot_pareado_all_metabolites','-dtiff','-r300');
fprintf('Figura 1 salva.\n');

%% FIGURE 2 - SIGNIFICANT ONLY
sigIdx = find(~isnan(P_value) & P_value < 0.05);
numSig = length(sigIdx);

if numSig == 0
    warning('Nenhum metabolito significativo (p < 0.05).');
else
    nCols2 = min(4, numSig);
    nRows2 = ceil(numSig / nCols2);
    fig2 = figure('Units','normalized', ...
        'Position',[0.05 0.05 min(0.95,0.26*nCols2) min(0.90,0.40*nRows2+0.12)]);

    for s = 1:numSig
        iv  = sigIdx(s);
        ax2 = subplot(nRows2, nCols2, s);
       fs = 6;  nome = varNames{iv};  p = P_value(iv);  sig = Significance{iv};
    g1 = Xnat(:,iv);  g2 = Xtor(:,iv);
    valid = ~isnan(g1) & ~isnan(g2);
    g1 = g1(valid);  g2 = g2(valid);

    if ~isempty(g1)
        grp = [ones(length(g1),1); 2*ones(length(g2),1)];
        boxplot([g1; g2], grp, 'Labels',{'In Natura','Roasted'}, 'Symbol','o', ...
            'OutlierSize',3, 'Colors',boxColors, 'ColorGroup',grp);

        L = findobj(ax2,'Type','line');
        for li = 1:length(L)
            xd = get(L(li),'XData');
            if ~isempty(xd)
                if mean(xd(~isnan(xd))) < 1.5, set(L(li),'Color',boxColors(1,:));
                else,                           set(L(li),'Color',boxColors(2,:));
                end
            end
        end

        
    end

    title(strrep(nome,'_',' '), 'FontSize',fs+0.5, 'Interpreter','none');
    set(ax2, 'FontSize',fs, 'XTickLabel',{'In Natura','Roasted'});

    yl = ylim;  ypos = yl(2) - 0.05*(yl(2)-yl(1));
    if isnan(p)
        text(1.5,ypos,'nd','HorizontalAlignment','center','FontSize',fs,'FontWeight','bold');
    elseif strcmp(sig,'ns')
        text(1.5,ypos,sprintf('p=%.3f',p),'HorizontalAlignment','center','FontSize',fs,'FontWeight','bold');
    else
        text(1.5,ypos,sprintf('p=%.3f %s',p,sig),'HorizontalAlignment','center', ...
            'FontSize',fs+0.5,'FontWeight','bold','Color',[0.8 0 0]);
    end
        ylabel('RI','FontSize',5);
    end
    annotation(fig2,'textbox',[0 0.95 1 0.05], ...
        'String','Significant Coffee Metabolites — In Natura vs. Roasted (paired)', ...
        'HorizontalAlignment','center','FontSize',12,'FontWeight','bold', ...
        'EdgeColor','none','Interpreter','none');
    print(fig2,'boxplot_pareado_significant_metabolites','-dtiff','-r300');
    fprintf('Figura 2 salva.\n');
end

%% EXPORT THE TABLE
T = table(Variable, Mean_natura, Mean_roasted, Mean_diff, Test_used, P_value, Q_value, Significance, ...
    'VariableNames',{'Metabolite','Mean_natura','Mean_roasted','Mean_diff', ...
                     'Test','p_value','q_value_BH','Significance'});
disp(T);
writetable(T,'results_metabolite_tests_pareados_ultima.xlsx');
fprintf('Tabela salva.\n');

