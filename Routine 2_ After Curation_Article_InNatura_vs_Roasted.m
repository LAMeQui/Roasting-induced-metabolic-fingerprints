% Darcy Ribeiro State University of Northern Rio de Janeiro (PPGCN-UENF)
% Federal Institute of Fluminense  – ALEGRE CAMPUS (IFES)
% Analytical, Metabolomics and Chemometrics Laboratory (LAMeQUI)

% PHD Student: M.Sc.Tayná da Silva Picanço
% Advisor: Ph.D. Murilo de Oliveira Souza

% Routine 2 for Matlab version R2018a - In Natura vs. Roasted Coffee
% LAMeQUI Library
% After Curation

%% Workflow:

% 1) Read the table exported from MS-DIAL
% 2) Create the X matrix: features × samples
% 3) Filter features based on presence, blanks, and QCs
% 4) Remove manually curated features
% 5) Remove samples, recreating all masks
% 6) Apply LOWESS using QCs
% 7) Correct for inter-batch effects
% 8) Normalize using TPA
% 9) Perform PCA including biological samples and QCs
% 10) Perform PCA and PLS-DA using C and T classes

%% ========================================================================
% 0. INITIAL SETTINGS
% ========================================================================

clear all; close all; clc;

% ------------------------------------------------------------------------
% ATTENTION: Adjust the paths below before running.
% ------------------------------------------------------------------------

basePath        = 'C:\Users\pican\OneDrive\04. QUIMIOMETRIA\MatLab\Artigo_Cafe_In_Torrado\Artigo_Ultima\Após a Curadoria';
msdialFile      = 'Area_0_20267131511.txt';
injOrderFile    = 'injection order _ Coffees.xlsx';
injOrderSheet   = 'Planilha1';

pretratPath     = 'C:\Users\pican\OneDrive\04. QUIMIOMETRIA\MatLab\1. Pacotes\Tutorial-PLS-DA-Quimiometria-master';
pcaGuiPath      = 'C:\Users\pican\OneDrive\04. QUIMIOMETRIA\MatLab\1. Pacotes\pca_toolbox\pca_toolbox_1.5';
classGuiPath    = 'C:\Users\pican\OneDrive\04. QUIMIOMETRIA\MatLab\1. Pacotes\classification_toolbox_6.0\classification_toolbox_6.0';
bootstrapPath   = 'C:\Users\pican\OneDrive\04. QUIMIOMETRIA\MatLab\1. Pacotes\cluster-toolbox-v2.0-master\cluster-toolbox-v2.0-master\cluster-toolbox-v2.0-master\cluster_toolbox';

% ------------------------------------------------------------------------
% Table exported by MS-DIAL.
% Adjust if the file structure changes.
% ------------------------------------------------------------------------

featureRows = 6:184;
sampleCols  = 29:113;

sampleNameRow = 5;
classRow      = 1;
fileTypeRow   = 2;

featureCol = 5;
massCol    = 4;
rtCol      = 2;

% ------------------------------------------------------------------------
% Manual curation
% IMPORTANT:
% - rowsToRemove_curated must refer to the matrix after the initial filtering.
% - colsToRemove must refer to the original sample matrix after loading.
% ------------------------------------------------------------------------

rowsToRemove_curated = [ ...
    1 5 6 8 9 12 26 36 38 43 73 77];

colsToRemove = [5 9 50 57 72];

% If you would like a second round of curation after TPA, please indicate it here.
% I recommend avoiding a second round of curation after the correction step, as it may cause a misalignment between X_tpa, features, mass, and rt if not carefully managed.

rowsToRemove_afterTPA = [];

% Filter parameters

presenceCutoffBio = 0.70;
presenceCutoffQC  = 0.50;
blankFactor       = 3;
defaultThreshold  = 100;

% LOWESS
lowessSpan = 0.40;

%% ========================================================================
% 1. READING THE MS-DIAL TABLE
% ========================================================================

cd(basePath);
T = readtable(msdialFile, 'Delimiter', '\t');

% Raw matrix: features x samples
Xraw = T{featureRows, sampleCols};
X = localCellToDouble(Xraw);

% Sample names
SamplesName = T{sampleNameRow, sampleCols};
SamplesName = localToCellstrRow(SamplesName);

% Numeric class or identifier exported by MS-DIAL
classRaw = T{classRow, sampleCols};
class = localCellToDouble(classRaw);
class = class(:)';

% File type: Sample, Blank etc.
fileType = T{fileTypeRow, sampleCols};
fileType = localToCellstrRow(fileType);

% Feature metadata
features = T{featureRows, featureCol};
features = localToCellstrColumn(features);

mass = T{featureRows, massCol};
rt   = T{featureRows, rtCol};

mass = localCellToDouble(mass);
rt   = localCellToDouble(rt);

fprintf('\nArquivo MS-DIAL lido com sucesso.\n');
fprintf('Matriz inicial: %d features x %d amostras\n', size(X,1), size(X,2));

%% ========================================================================
% 2. CREATE INITIAL MASKS
% ========================================================================

sampleNames = upper(strtrim(string(SamplesName)));
fileTypeStr = upper(strtrim(string(fileType)));

% QC and Blank Masks
qcMask = contains(sampleNames, "QC") | contains(fileTypeStr, "QC");

blankMask = contains(sampleNames, "BLANK") | ...
            contains(sampleNames, "BRANCO") | ...
            contains(fileTypeStr, "BLANK") | ...
            contains(fileTypeStr, "BRANCO");

% Biological classes
% Class A = C
% Class B = T
classA_mask = startsWith(sampleNames, "C") & ~qcMask & ~blankMask;
classB_mask = startsWith(sampleNames, "T") & ~qcMask & ~blankMask;

localCheckAlignment(X, SamplesName, qcMask, classA_mask, classB_mask, blankMask, ...
    'Apos leitura inicial');

fprintf('\nResumo inicial das amostras:\n');
fprintf('Classe A (C): %d\n', sum(classA_mask));
fprintf('Classe B (T): %d\n', sum(classB_mask));
fprintf('QC:           %d\n', sum(qcMask));
fprintf('Blank:        %d\n', sum(blankMask));

%% ========================================================================
% 3. INITIAL FEATURE FILTERING
% ========================================================================

classA  = X(:, classA_mask);
classB  = X(:, classB_mask);
X_QC    = X(:, qcMask);
X_blank = X(:, blankMask);

% Protection against the absence of white areas
if isempty(X_blank)
    error('Nenhum branco foi identificado. Verifique fileType ou nomes das amostras.');
end

blankMean = nanmean(X_blank, 2);

presenceThreshold = blankFactor * blankMean;
presenceThreshold(presenceThreshold == 0 | isnan(presenceThreshold)) = defaultThreshold;

presenceA = sum(classA > repmat(presenceThreshold, 1, size(classA,2)), 2) ./ size(classA,2);
presenceB = sum(classB > repmat(presenceThreshold, 1, size(classB,2)), 2) ./ size(classB,2);

keep_presence = (presenceA >= presenceCutoffBio) | (presenceB >= presenceCutoffBio);

sampleMean = nanmean([classA classB], 2);
keep_blank = sampleMean > blankFactor * blankMean;

presenceQC = sum(X_QC > repmat(presenceThreshold, 1, size(X_QC,2)), 2) ./ size(X_QC,2);
keep_qc = presenceQC >= presenceCutoffQC;

keep = keep_presence & keep_blank & keep_qc;

X_filtered        = X(keep, :);
features_filtered = features(keep);
mass_filtered     = mass(keep);
rt_filtered       = rt(keep);

fprintf('\nResumo da filtragem inicial:\n');
fprintf('Features originais:               %d\n', size(X,1));
fprintf('Aprovadas no filtro de presenÃ§a:  %d\n', sum(keep_presence));
fprintf('Aprovadas no filtro de branco:    %d\n', sum(keep_blank));
fprintf('Aprovadas no filtro de QC:        %d\n', sum(keep_qc));
fprintf('Features apos todos os filtros:   %d\n', size(X_filtered,1));

%% ========================================================================
% 4. MANUAL CURATION OF FEATURES
% ========================================================================

rowsToRemove_curated = unique(rowsToRemove_curated);
rowsToRemove_curated(rowsToRemove_curated < 1) = [];
rowsToRemove_curated(rowsToRemove_curated > size(X_filtered,1)) = [];

if ~isempty(rowsToRemove_curated)
    X_filtered(rowsToRemove_curated, :) = [];
    features_filtered(rowsToRemove_curated) = [];
    mass_filtered(rowsToRemove_curated) = [];
    rt_filtered(rowsToRemove_curated) = [];
end

fprintf('\nApos curadoria manual de features: %d features\n', size(X_filtered,1));

%% ========================================================================
% 5. REMOVAL OF SAMPLES AND RECREATION OF MASKS
% ========================================================================

colsToRemove = unique(colsToRemove);
colsToRemove(colsToRemove < 1) = [];
colsToRemove(colsToRemove > size(X_filtered,2)) = [];

if ~isempty(colsToRemove)
    fprintf('\nAmostras removidas manualmente:\n');
    disp(SamplesName(colsToRemove)');

    X_filtered(:, colsToRemove) = [];
    SamplesName(colsToRemove) = [];
    class(colsToRemove) = [];
    fileType(colsToRemove) = [];
end

%% Recreate masks after removal
sampleNames = upper(strtrim(string(SamplesName)));
fileTypeStr = upper(strtrim(string(fileType)));

qcMask = contains(sampleNames, "QC") | ...
         contains(fileTypeStr, "QC");

blankMask = contains(sampleNames, "BLANK") | ...
            contains(sampleNames, "BRANCO") | ...
            contains(fileTypeStr, "BLANK") | ...
            contains(fileTypeStr, "BRANCO");

% Class A = C
% Class B = T
classA_mask = startsWith(sampleNames, "C") & ~qcMask & ~blankMask;
classB_mask = startsWith(sampleNames, "T") & ~qcMask & ~blankMask;

localCheckAlignment(X_filtered, SamplesName, qcMask, classA_mask, classB_mask, blankMask, ...
    'Apos remocao de amostras');

fprintf('\nResumo apos remocao de amostras:\n');
fprintf('Matriz:       %d features x %d amostras\n', size(X_filtered,1), size(X_filtered,2));
fprintf('Classe A (C): %d\n', sum(classA_mask));
fprintf('Classe B (T): %d\n', sum(classB_mask));
fprintf('QC:           %d\n', sum(qcMask));
fprintf('Blank:        %d\n', sum(blankMask));

%% ========================================================================
% 6. READING OF THE ANALYTICAL ORDER AND MATCHING WITH THE SAMPLES
% ========================================================================

cd(basePath);

injTable = readtable(injOrderFile, 'Sheet', injOrderSheet);
injTable.Properties.VariableNames = matlab.lang.makeValidName(injTable.Properties.VariableNames);

requiredColumns = {'Nome', 'Ordem', 'Batch'};
for c = 1:numel(requiredColumns)
    if ~ismember(requiredColumns{c}, injTable.Properties.VariableNames)
        disp('Colunas encontradas no arquivo de ordem analÃ­tica:');
        disp(injTable.Properties.VariableNames');
        error(['Coluna obrigatÃ³ria ausente: ' requiredColumns{c}]);
    end
end

excelNames  = localToCellstrColumn(injTable.Nome);
injOrderAll = localVectorToDouble(injTable.Ordem);
batchAll    = localVectorToDouble(injTable.Batch);

[tf, loc] = ismember(SamplesName(:), excelNames(:));

if ~all(tf)
    disp('Amostras nao encontradas no arquivo de ordem analitica:');
    disp(SamplesName(~tf)');
    error('Erro de correspondencia: algumas amostras nao foram encontradas na ordem analitica.');
end

injOrder = injOrderAll(loc);
batchID  = batchAll(loc);

injOrder = double(injOrder(:)');
batchID  = double(batchID(:)');

fprintf('\nOrdem analitica pareada com sucesso.\n');

%% ========================================================================
% 7. MATRIX FOR LOWESS: BIOLOGICALS + QCs
% ========================================================================

bioQCmask = classA_mask | classB_mask | qcMask;
bioQCmask = bioQCmask(:)';

X_lowess_input     = X_filtered(:, bioQCmask);
SamplesName_lowess = SamplesName(bioQCmask);
injOrder_lowess    = injOrder(bioQCmask);
batchID_lowess     = batchID(bioQCmask);
qcMask_lowess      = qcMask(bioQCmask);

% Remove samples without an order or batch
validMask = ~isnan(batchID_lowess) & ~isnan(injOrder_lowess);

X_lowess_input     = X_lowess_input(:, validMask);
SamplesName_lowess = SamplesName_lowess(validMask);
injOrder_lowess    = injOrder_lowess(validMask);
batchID_lowess     = batchID_lowess(validMask);
qcMask_lowess      = qcMask_lowess(validMask);

% Sort by batch and injection order
nLowess = numel(SamplesName_lowess);

sortTable = table((1:nLowess)', batchID_lowess', injOrder_lowess', ...
    'VariableNames', {'OrigIdx', 'Batch', 'Order'});

sortTable = sortrows(sortTable, {'Batch', 'Order'});
ord = sortTable.OrigIdx';

X_lowess_input     = X_lowess_input(:, ord);
SamplesName_lowess = SamplesName_lowess(ord);
injOrder_lowess    = injOrder_lowess(ord);
batchID_lowess     = batchID_lowess(ord);
qcMask_lowess      = qcMask_lowess(ord);

globalOrder = 1:numel(SamplesName_lowess);

localCheckAlignment(X_lowess_input, SamplesName_lowess, qcMask_lowess, ...
    false(1,numel(SamplesName_lowess)), false(1,numel(SamplesName_lowess)), ...
    false(1,numel(SamplesName_lowess)), 'Antes do LOWESS');

fprintf('\nMatriz para LOWESS: %d features x %d injeções biologicas/QC\n', ...
    size(X_lowess_input,1), size(X_lowess_input,2));
fprintf('Numero de QCs usados no LOWESS: %d\n', sum(qcMask_lowess));

%% ========================================================================
% 8. LOWESS CORRECTION BASED ON QCs (INTER-BATCH)
% ========================================================================

X_lowess = X_lowess_input;
X_fit    = nan(size(X_lowess_input));

for i = 1:size(X_lowess_input, 1)

    y_all = X_lowess_input(i, :);

    x_qc = globalOrder(qcMask_lowess);
    y_qc = X_lowess_input(i, qcMask_lowess);

    validQC = ~isnan(y_qc) & y_qc > 0;

    if sum(validQC) >= 3

        x_qc_valid = x_qc(validQC);
        y_qc_valid = y_qc(validQC);

        [x_qc_valid, sortIdx] = sort(x_qc_valid);
        y_qc_valid = y_qc_valid(sortIdx);

        y_fit_qc = smooth(x_qc_valid, y_qc_valid, lowessSpan, 'loess');
        y_fit_all = interp1(x_qc_valid, y_fit_qc, globalOrder, 'linear', 'extrap');

        minFit = 0.1 * nanmedian(y_qc_valid);
        y_fit_all(y_fit_all < minFit) = minFit;

        qc_ref = nanmedian(y_qc_valid);

        X_lowess(i, :) = (y_all ./ y_fit_all) * qc_ref;
        X_fit(i, :) = y_fit_all;

    elseif sum(validQC) == 2

        x_qc_valid = x_qc(validQC);
        y_qc_valid = y_qc(validQC);

        [x_qc_valid, sortIdx] = sort(x_qc_valid);
        y_qc_valid = y_qc_valid(sortIdx);

        y_fit_all = interp1(x_qc_valid, y_qc_valid, globalOrder, 'linear', 'extrap');

        minFit = 0.1 * nanmedian(y_qc_valid);
        y_fit_all(y_fit_all < minFit) = minFit;

        qc_ref = nanmedian(y_qc_valid);

        X_lowess(i, :) = (y_all ./ y_fit_all) * qc_ref;
        X_fit(i, :) = y_fit_all;

    else

        X_lowess(i, :) = y_all;
        X_fit(i, :) = nan;

    end
end

fprintf('\nCorreção LOWESS baseada em QCs conclui­da.\n');

correctionOrderTable = table(SamplesName_lowess', batchID_lowess', ...
    injOrder_lowess', globalOrder', qcMask_lowess', ...
    'VariableNames', {'Sample', 'Batch', 'OriginalOrder', 'GlobalOrder', 'IsQC'});

disp('Ordem final usada no LOWESS:');
disp(correctionOrderTable);

%% ========================================================================
% 9. Inter-batch correction after LOWESS
% ========================================================================

X_interbatch = X_lowess;

qcMask_lowess  = qcMask_lowess(:)';
batchID_lowess = batchID_lowess(:)';

validBatchMask = ~isnan(batchID_lowess);
uniqueBatches = unique(batchID_lowess(validBatchMask));

for i = 1:size(X_lowess, 1)

    qc_feature = X_lowess(i, qcMask_lowess);
    validQC = ~isnan(qc_feature) & qc_feature > 0;

    if sum(validQC) >= 2

        qc_feature_valid = qc_feature(validQC);
        global_ref = nanmedian(qc_feature_valid);

        for k = 1:numel(uniqueBatches)

            b = uniqueBatches(k);
            batchMask = (batchID_lowess == b);

            if sum(batchMask) == 0
                continue
            end

            qcBatchMask = qcMask_lowess & batchMask;

            qc_batch_values = X_lowess(i, qcBatchMask);
            qc_batch_values = qc_batch_values(~isnan(qc_batch_values) & qc_batch_values > 0);

            if ~isempty(qc_batch_values)

                batch_ref = nanmedian(qc_batch_values);

                if batch_ref > 0

                    correctionFactor = global_ref / batch_ref;

                   % Optional protection against extreme factors:
                   % correction Factor = max(min(correctionFactor, 5), 0.2);

                    X_interbatch(i, batchMask) = X_lowess(i, batchMask) * correctionFactor;

                end
            end
        end
    end
end

fprintf('\nCorreção intra-batch concluí­da.\n');

diff_matrix = X_interbatch - X_lowess;
fprintf('Diferença máxima LOWESS vs intra-batch: %.6g\n', max(abs(diff_matrix(:))));
fprintf('Diferença média LOWESS vs intra-batch: %.6g\n', nanmean(abs(diff_matrix(:))));

%% ========================================================================
% 10. NORMALIZATION VIA TPA
% ========================================================================

TPA = nansum(X_interbatch, 1);
TPA(TPA == 0 | isnan(TPA)) = eps;

X_tpa = bsxfun(@rdivide, X_interbatch, TPA);

fprintf('\nNormalizaçãopor TPA concluí­da.\n');
fprintf('Soma mínima apos TPA: %.6f\n', min(nansum(X_tpa,1)));
fprintf('Soma máxima apos TPA: %.6f\n', max(nansum(X_tpa,1)));


%% ========================================================================
% 11. QC DIAGNOSTICS
% ========================================================================

featureExample = 1;

if featureExample <= size(X_lowess_input,1)

    qc_values_before = X_lowess_input(featureExample, qcMask_lowess);
    qc_values_after  = X_lowess(featureExample, qcMask_lowess);

    fprintf('\nDiagnostico da feature %d:\n', featureExample);
    fprintf('STD dos QCs antes do LOWESS: %.6g\n', std(qc_values_before));
    fprintf('STD dos QCs apos LOWESS:    %.6g\n', std(qc_values_after));

    figure;
    plot(globalOrder(qcMask_lowess), X_lowess_input(featureExample, qcMask_lowess), 'o');
    hold on;
    plot(globalOrder, X_fit(featureExample,:), '-');
    xlabel('Global injection order');
    ylabel('Intensity');
    title('QC-based LOWESS correction');
end

qcMeanBefore = nanmean(X_lowess_input(:, qcMask_lowess), 2);
qcStdBefore  = nanstd(X_lowess_input(:, qcMask_lowess), 0, 2);
qcRsdBefore  = 100 * qcStdBefore ./ qcMeanBefore;

qcMeanAfter = nanmean(X_lowess(:, qcMask_lowess), 2);
qcStdAfter  = nanstd(X_lowess(:, qcMask_lowess), 0, 2);
qcRsdAfter  = 100 * qcStdAfter ./ qcMeanAfter;

qcMeanTPA = nanmean(X_tpa(:, qcMask_lowess), 2);
qcStdTPA  = nanstd(X_tpa(:, qcMask_lowess), 0, 2);
qcRsdTPA  = 100 * qcStdTPA ./ qcMeanTPA;

fprintf('\nQC RSD mediano antes do LOWESS: %.2f %%\n', nanmedian(qcRsdBefore));
fprintf('QC RSD mediano apos LOWESS:  %.2f %%\n', nanmedian(qcRsdAfter));
fprintf('QC RSD mediano apos TPA:     %.2f %%\n', nanmedian(qcRsdTPA));

%% ========================================================================
% 12. FEATURES WITH QC RSD > 50% AND MATRIX CURATED AFTER TPA
% ========================================================================

rsdLimit = 50;

% Avoid infinite values
qcRsdTPA(isinf(qcRsdTPA)) = NaN;

% Features ruined: QC RSD above the limit
badFeatureMask = qcRsdTPA > rsdLimit;
badFeatureIdx  = find(badFeatureMask);
badFeatureIdx_col = badFeatureIdx(:);

% Good features: QC RSD less than or equal to the limit, or NaN
% If you also want to remove NaNs, change to:
% goodFeatureMask = qcRsdTPA <= rsdLimit;

goodFeatureMask = ~badFeatureMask;

fprintf('\nFeatures com QC RSD > %.1f %% apos TPA: %d\n', ...
    rsdLimit, numel(badFeatureIdx));

badQC_RSD_Table = table( ...
    badFeatureIdx_col, ...
    features_filtered(badFeatureIdx_col), ...
    mass_filtered(badFeatureIdx_col), ...
    rt_filtered(badFeatureIdx_col), ...
    qcRsdBefore(badFeatureIdx_col), ...
    qcRsdAfter(badFeatureIdx_col), ...
    qcRsdTPA(badFeatureIdx_col), ...
    'VariableNames', {'FeatureIndex_CurrentMatrix', 'FeatureName', 'Mass', 'RT', ...
    'RSD_Before_LOWESS', 'RSD_After_LOWESS', 'RSD_After_TPA'});

disp(badQC_RSD_Table)

nFeaturesCurrent = size(X_tpa,1);
nFeaturesRemoved = numel(badFeatureIdx);
nFeaturesRemaining = sum(goodFeatureMask);

fprintf('\n=====================================================\n');
fprintf('Features atuais: %d\n', nFeaturesCurrent);
fprintf('Features removidas (QC RSD > %.1f%%): %d\n', rsdLimit, nFeaturesRemoved);
fprintf('Features restantes na matriz curada: %d\n', nFeaturesRemaining);
fprintf('=====================================================\n');

%% Generate new matrices excluding features with QC RSD > 50%

X_tpa_curated          = X_tpa(goodFeatureMask, :);
X_interbatch_curated   = X_interbatch(goodFeatureMask, :);
X_lowess_curated       = X_lowess(goodFeatureMask, :);
X_lowess_input_curated = X_lowess_input(goodFeatureMask, :);

features_curated = features_filtered(goodFeatureMask);
mass_curated     = mass_filtered(goodFeatureMask);
rt_curated       = rt_filtered(goodFeatureMask);

qcRsdBefore_curated = qcRsdBefore(goodFeatureMask);
qcRsdAfter_curated  = qcRsdAfter(goodFeatureMask);
qcRsdTPA_curated    = qcRsdTPA(goodFeatureMask);

fprintf('\nNova matriz X_tpa_curated criada: %d features x %d amostras\n', ...
    size(X_tpa_curated,1), size(X_tpa_curated,2));

%% ========================================================================
% 13. PCA: Biological samples + QCs after curation based on QC RSD
% ========================================================================

X_pca_all = double(X_tpa_curated');

sample_names_pca_all = cellstr(SamplesName_lowess(:));
feature_names_pca_all = features_curated(:);

nSamplesAll = numel(sample_names_pca_all);
group_pca_all = nan(nSamplesAll, 1);

for i = 1:nSamplesAll

    name = sample_names_pca_all{i};

    if qcMask_lowess(i)
        group_pca_all(i) = 3; % QC
    elseif strncmpi(name, 'C', 1)
        group_pca_all(i) = 1; % Classe A
    elseif strncmpi(name, 'T', 1)
        group_pca_all(i) = 2; % Classe B
    end
end

fprintf('\nPCA geral apos curadoria QC RSD: %d amostras x %d features\n', ...
    size(X_pca_all,1), size(X_pca_all,2));
fprintf('Nomes de amostras: %d\n', numel(sample_names_pca_all));
fprintf('Features:          %d\n', numel(feature_names_pca_all));
fprintf('Grupos PCA:         %d\n', numel(group_pca_all));%y class

cd(pretratPath);
[Xauto_all, ~] = pretrat(X_pca_all, [], {'auto'});

cd(pcaGuiPath);
pca_gui;

%% ========================================================================
% 14. PCA to evaluate batch effect after curation via QC RSD
% ========================================================================
% Objective:
% To evaluate whether a batch effect still exists after:
% LOWESS + inter-batch + TPA + curation via QC RSD.

% Important:
% For exploratory PCA of batches, do NOT use Xcal_auto or Xtest_auto.
% Here, autoscaling is recalculated using the complete matrix specific to this PCA.

%% ------------------------------------------------------------------------
% 14.1 Batch PCA with biological samples + QCs
% ------------------------------------------------------------------------
X_batch_all = double(X_tpa_curated');

sample_names_batch_all = cellstr(SamplesName_lowess(:));
feature_names_batch_all = features_curated(:);
y_batch_all = batchID_lowess(:);

% Alignment checks
if size(X_batch_all,1) ~= numel(sample_names_batch_all)
    error('Erro: X_batch_all e sample_names_batch_all estão desalinhados.');
end

if size(X_batch_all,1) ~= numel(y_batch_all)
    error('Erro: X_batch_all e y_batch_all estão desalinhados.');
end

% Batch labels
batch_labels_all = cell(numel(y_batch_all),1);

for i = 1:numel(y_batch_all)

    if isnan(y_batch_all(i))
        batch_labels_all{i} = 'UnknownBatch';
    else
        batch_labels_all{i} = ['Batch' num2str(y_batch_all(i))];
    end

end

fprintf('\nPCA batch com biologicas + QCs apos curadoria QC RSD:\n');
fprintf('Matriz:          %d amostras/QCs x %d features\n', ...
    size(X_batch_all,1), size(X_batch_all,2));
fprintf('Nomes amostras:  %d\n', numel(sample_names_batch_all));
fprintf('Valores batch:   %d\n', numel(y_batch_all));
fprintf('Features:        %d\n', numel(feature_names_batch_all));

disp('Resumo dos batches - biologicas + QCs:')
disp(table(sample_names_batch_all, y_batch_all, batch_labels_all, ...
    'VariableNames', {'Sample', 'BatchNum', 'BatchLabel'}));

% Autoscaling specific to this PCA
cd(pretratPath);
[Xauto_batch_all, ~] = pretrat(X_batch_all, [], {'auto'});

% Run PCA GUI
cd(pcaGuiPath);
pca_gui;


%% ------------------------------------------------------------------------
% 14.2 BATCH PCA USING ONLY BIOLOGICAL SAMPLES
% ------------------------------------------------------------------------

% Remove QCs
bioMask_batch = ~qcMask_lowess(:)';

% Ensure that samples A and B are included.
bioMask_batch = bioMask_batch & ...
    (strncmpi(SamplesName_lowess, 'C', 1) | strncmpi(SamplesName_lowess, 'T', 1));

X_batch_bio = double(X_tpa_curated(:, bioMask_batch)');

sample_names_batch_bio = cellstr(SamplesName_lowess(bioMask_batch)');
feature_names_batch_bio = features_curated(:);
y_batch_bio = batchID_lowess(bioMask_batch)';

% Alignment checks
if size(X_batch_bio,1) ~= numel(sample_names_batch_bio)
    error('Erro: X_batch_bio e sample_names_batch_bio estão desalinhados.');
end

if size(X_batch_bio,1) ~= numel(y_batch_bio)
    error('Erro: X_batch_bio e y_batch_bio estão desalinhados.');
end

% Batch labels
batch_labels_bio = cell(numel(y_batch_bio),1);

for i = 1:numel(y_batch_bio)

    if isnan(y_batch_bio(i))
        batch_labels_bio{i} = 'UnknownBatch';
    else
        batch_labels_bio{i} = ['Batch' num2str(y_batch_bio(i))];
    end

end

fprintf('\nPCA batch somente com amostras biologicas apos curadoria QC RSD:\n');
fprintf('Matriz:          %d amostras biologicas x %d features\n', ...
    size(X_batch_bio,1), size(X_batch_bio,2));
fprintf('Nomes amostras:  %d\n', numel(sample_names_batch_bio));
fprintf('Valores batch:   %d\n', numel(y_batch_bio));
fprintf('Features:        %d\n', numel(feature_names_batch_bio));

disp('Resumo dos batches - somente biologicas:')
disp(table(sample_names_batch_bio, y_batch_bio, batch_labels_bio, ...
    'VariableNames', {'Sample', 'BatchNum', 'BatchLabel'}));

% Autoscaling specific to this PCA
cd(pretratPath);
[Xauto_batch_bio, ~] = pretrat(X_batch_bio, [], {'auto'});

% Run PCA GUI
cd(pcaGuiPath);
pca_gui;

%% ========================================================================
% 15. PCA USING ONLY BIOLOGICAL SAMPLES AFTER QC RSD CURATION
% ========================================================================
% Remove QCs and keep only classes A and B
bioMask_only = ~qcMask_lowess(:)' & ...
    (strncmpi(SamplesName_lowess, 'C', 1) | strncmpi(SamplesName_lowess, 'T', 1));

% Matrix containing only biological samples
X_pca_bio = double(X_tpa_curated(:, bioMask_only)');

sample_names_pca_bio = cellstr(SamplesName_lowess(bioMask_only)');
feature_names_pca_bio = features_curated(:);

% Vector of biological classes
y_pca_bio = nan(numel(sample_names_pca_bio), 1);

for i = 1:numel(sample_names_pca_bio)

    name = sample_names_pca_bio{i};

    if strncmpi(name, 'C', 1)
        y_pca_bio(i) = 1;
    elseif strncmpi(name, 'T', 1)
        y_pca_bio(i) = 2;
    end

end

% Checks
if size(X_pca_bio,1) ~= numel(sample_names_pca_bio)
    error('Erro: X_pca_bio e sample_names_pca_bio desalinhados.');
end

if size(X_pca_bio,1) ~= numel(y_pca_bio)
    error('Erro: X_pca_bio e y_pca_bio desalinhados.');
end

fprintf('\nPCA somente com amostras biologicas:\n');
fprintf('Matriz:   %d amostras biologicas x %d features\n', ...
    size(X_pca_bio,1), size(X_pca_bio,2));
fprintf('Amostras: %d\n', numel(sample_names_pca_bio));
fprintf('Features: %d\n', numel(feature_names_pca_bio));
fprintf('Classe A: %d\n', sum(y_pca_bio == 1));
fprintf('Classe B: %d\n', sum(y_pca_bio == 2));

% Autoscaling
cd(pretratPath);
[Xauto_bio, ~] = pretrat(X_pca_bio, [], {'auto'});

% PCA GUI
cd(pcaGuiPath);
pca_gui;

%% ========================================================================
% 16. PREPARE DATA FOR PLS-DA AFTER CURATION BASED ON QC RSD
% ========================================================================
% Use the matrix containing only biological samples:
% X_pca_bio          = biological samples x features
% y_pca_bio          = biological classes: 1 = A; 2 = B
% sample_names_pca_bio = names of the biological samples

X_plsda = X_pca_bio;
y_plsda = y_pca_bio;
sample_names_plsda = sample_names_pca_bio;

% Security check
if size(X_plsda,1) ~= numel(y_plsda)
    error('Erro: X_plsda e y_plsda estão desalinhados.');
end

if size(X_plsda,1) ~= numel(sample_names_plsda)
    error('Erro: X_plsda e sample_names_plsda estão desalinhados.');
end

% Separate classes
Xclass1 = X_plsda(y_plsda == 1, :);
Xclass2 = X_plsda(y_plsda == 2, :);

y1 = y_plsda(y_plsda == 1);
y2 = y_plsda(y_plsda == 2);

names1 = sample_names_plsda(y_plsda == 1);
names2 = sample_names_plsda(y_plsda == 2);

fprintf('\nPreparação PLS-DA:\n');
fprintf('Classe A: %d amostras\n', size(Xclass1,1));
fprintf('Classe B: %d amostras\n', size(Xclass2,1));
fprintf('Features: %d\n', size(X_plsda,2));

%% Calibration/test split using KS within each class

cd(pretratPath);

[objects1, Xcal1, Xtest1, ycal1, ytest1] = ...
    caltestda(Xclass1, y1, 70, 'k', [], {'none'});

[objects2, Xcal2, Xtest2, ycal2, ytest2] = ...
    caltestda(Xclass2, y2, 70, 'k', [], {'none'});

%% Retrieve sample names after KS

idxcal1  = ismember(Xclass1, Xcal1, 'rows');
idxtest1 = ismember(Xclass1, Xtest1, 'rows');

idxcal2  = ismember(Xclass2, Xcal2, 'rows');
idxtest2 = ismember(Xclass2, Xtest2, 'rows');

names_cal1  = names1(idxcal1);
names_test1 = names1(idxtest1);

names_cal2  = names2(idxcal2);
names_test2 = names2(idxtest2);

%% Final sets

Xcal  = [Xcal1; Xcal2];
ycal  = [ycal1; ycal2];

Xtest = [Xtest1; Xtest2];
ytest = [ytest1; ytest2];

sample_names_cal  = [names_cal1; names_cal2];
sample_names_test = [names_test1; names_test2];

% Final checks
if size(Xcal,1) ~= numel(ycal)
    error('Erro: Xcal e ycal desalinhados.');
end

if size(Xtest,1) ~= numel(ytest)
    error('Erro: Xtest e ytest desalinhados.');
end

fprintf('\nAmostras de calibração:\n');
disp(table(sample_names_cal, ycal));

fprintf('\nAmostras de teste:\n');
disp(table(sample_names_test, ytest));

fprintf('\nResumo da divisão:\n');
fprintf('Calibração: %d amostras\n', size(Xcal,1));
fprintf('Teste:      %d amostras\n', size(Xtest,1));
fprintf('Features:   %d\n', size(Xcal,2));

%% ========================================================================
% 17. AUTOSCALING AFTER KS
% ========================================================================

% Calculate mean and standard deviation only on the calibration set
mean_cal = mean(Xcal, 1);
std_cal  = std(Xcal, 0, 1);

std_cal(std_cal == 0 | isnan(std_cal)) = 1;

% Apply the same parameters during calibration and testing
Xcal_auto  = bsxfun(@rdivide, bsxfun(@minus, Xcal,  mean_cal), std_cal);
Xtest_auto = bsxfun(@rdivide, bsxfun(@minus, Xtest, mean_cal), std_cal);

fprintf('\nAutoscaling aplicado com parâmetros calculados somente no conjunto de calibração.\n');

%% ========================================================================
% 18. PLS-DA
% ========================================================================

cd(classGuiPath);

% Use in class_gui:
% Xcal_auto = calibration matrix
% ycal      = calibration classes
% Xtest_auto = test matrix
% ytest       = test classes

class_gui;

%% ========================================================================
% 19. BOOTSTRAP PLS-DA
% ========================================================================

cd(bootstrapPath);

Xtotal = [Xcal_auto; Xtest_auto];
ytotal = [ycal; ytest];
sample_names_total = [sample_names_cal; sample_names_test];

nLV = 4;
nBoot = 1000;

% Run only after defining the correct number of LVs
output = plsda_boots(Xtotal, ytotal, 1:size(Xtotal,1), nLV, nBoot, 1);

fprintf('\nDados preparados para PLS-DA e bootstrap.\n');

