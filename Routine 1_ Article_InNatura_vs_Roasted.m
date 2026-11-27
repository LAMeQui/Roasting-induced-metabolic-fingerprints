% Darcy Ribeiro State University of Northern Rio de Janeiro (PPGCN-UENF)
% Federal Institute of Fluminense  – ALEGRE CAMPUS (IFES)
% Analytical, Metabolomics and Chemometrics Laboratory (LAMeQUI)

% PHD Student: M.Sc.Tayná da Silva Picanço
% Advisor: Ph.D. Murilo de Oliveira Souza

% Routine 1 for Matlab version R2018a - In Natura vs. Roasted Coffee
% LAMeQUI Library
% Before curation (exploration)

%% Initial settings
% Clear workspace, close figures, and clear command window
clear all; close all; clc;

%% 1. Raw GC-MS data in MS-DIAL
% Chromatographic files were first processed in MS-DIAL.

%% 2. Feature extraction in MS-DIAL
% Peak detection, deconvolution, and alignment across samples were performed in MS-DIAL before exporting the aligned peak table.

%% 3. Build the data matrix in MS-DIAL
% Data structure used in this script:
% Rows    = features
% Columns = samples
% Values  = peak areas or intensities

%% 4. Feature filtering in Matlab

% Load the aligned data table exported from MS-DIAL
cd('C:\Users\pican\OneDrive\04. QUIMIOMETRIA\MatLab')
T = readtable('Area_0_20267131127.txt', 'Delimiter', '\t');

% Extract the numerical data block (features x samples)
Xraw = T{6:184, 29:113}; 
X = nan(size(Xraw));

for i = 1:size(Xraw,1)    
    for j = 1:size(Xraw,2)
        if isnumeric(Xraw{i,j})
            X(i,j) = Xraw{i,j};
        elseif ischar(Xraw{i,j})
            X(i,j) = str2double(Xraw{i,j});
        else
            X(i,j) = NaN;
        end
    end
end

% Sample names
SamplesName = T{5, 29:113};

for j = 1:numel(SamplesName)
    if isnumeric(SamplesName{j})
        SamplesName{j} = num2str(SamplesName{j});
    end
end

SamplesName = cellstr(SamplesName);
SamplesName = SamplesName(:)';

% Class
classRaw = T{1, 29:113};
class = nan(1, numel(classRaw));

for j = 1:numel(classRaw)
    if isnumeric(classRaw{j})
        class(j) = classRaw{j};
    elseif ischar(classRaw{j})
        class(j) = str2double(classRaw{j});
    else
        class(j) = NaN;
    end
end

% Feature names
features = T{6:184, 5};
mass = T{6:184, 4}; 
rt = T{6:184, 2}; 

%% REMOVE COLUMN 

colsToRemove = [54];

% Remove from the main matrix
X(:, colsToRemove) = [];

% Remove sample names
SamplesName(colsToRemove) = [];

% Remove class
class(colsToRemove) = [];

% atualizar dimensões
SamplesName = SamplesName(:)';

%% %% Feature filtering

% Read file type information (sample, blank, etc.)
fileType = T{2, 29:113}; %

% Convert everything to char 
for j = 1:numel(fileType)
    if isnumeric(fileType{j})
        fileType{j} = num2str(fileType{j});
    end
end

% Create logical masks for blanks and QCs
blankMask = strcmpi(fileType, 'Blank');

% QC mask 
qcMask = false(1, numel(SamplesName));
for j = 1:numel(SamplesName)
    qcMask(j) = strncmpi(SamplesName{j}, 'QC', 2);
end

% Create logical masks for biological classes
classA_mask = false(1, numel(SamplesName));
classB_mask = false(1, numel(SamplesName));

% Create logical masks for biological classes
for j = 1:numel(SamplesName)
    classA_mask(j) = strncmpi(SamplesName{j}, 'C', 1) && ~qcMask(j) && ~blankMask(j);
    classB_mask(j) = strncmpi(SamplesName{j}, 'T', 1) && ~qcMask(j) && ~blankMask(j);
end

% Split the matrix according to sample type
classA   = X(:, classA_mask);
classB   = X(:, classB_mask);
X_QC     = X(:, qcMask);
X_blank  = X(:, blankMask);

%% 4.1 Threshold based on blank samples
% A feature is considered present only if its intensity exceeds the blank-based threshold
blankMean = nanmean(X_blank, 2); 
presenceThreshold = 3 * blankMean;
presenceThreshold(presenceThreshold == 0) = 100;

%% 4.2 Presence in at least 70% of one biological group
presenceA = sum(classA > repmat(presenceThreshold,1,size(classA,2)), 2) ./ size(classA, 2);
presenceB = sum(classB > repmat(presenceThreshold,1,size(classB,2)), 2) ./ size(classB, 2);
keep_presence = (presenceA >= 0.70) | (presenceB >= 0.70);

%% 4.3 Blank/sample ratio filter
% Keep only features whose average signal in biological samples is higher than the blank background
sampleMean = nanmean([classA classB], 2);
keep_blank = sampleMean > 3 * blankMean;

%% 4.4 QC presence >= 50%
% Keep only features detected in at least 50% of QC injections
presenceQC = sum(X_QC > repmat(presenceThreshold,1,size(X_QC,2)), 2) ./ size(X_QC, 2);
keep_qc = presenceQC >= 0.50;

%% 4.5 Final filtering rule
% A feature is retained only if it passes all filtering criteria
keep = keep_presence & keep_blank & keep_qc;

% Apply filtering
X_filtered = X(keep, :);
features_filtered = features(keep);

mass_filtered = mass(keep); 
rt_filtered = rt(keep); 


%% Remove rows (features) 

rowsToRemove = [1 5 17 27 52 61 67]; % features that do not exist in the café and are duplicated

X_filtered(rowsToRemove, :) = [];
features_filtered(rowsToRemove) = [];
mass_filtered(rowsToRemove, :) = [];
rt_filtered (rowsToRemove, :) = [];

%% Print filtering summary
fprintf('Original number of features: %d\n', size(X,1));
fprintf('After presence filtering: %d\n', sum(keep_presence));
fprintf('After blank filtering: %d\n', sum(keep_blank));
fprintf('After QC filtering: %d\n', sum(keep_qc));
fprintf('Final number of features: %d\n', sum(keep));

disp('CHECK FINAL:')
disp(size(X_filtered,2))
disp(length(SamplesName))
disp(length(qcMask))
disp(length(classA_mask))

%% 5. QC-BASED LOWESS CORRECTION - MS-DIAL-like
% This version does NOT correct each batch separately.
% It uses all QCs across the full sequence and applies one global LOWESS trend.

cd('C:\Users\pican\OneDrive\04. QUIMIOMETRIA\MatLab\Artigo_Cafe_In_Torrado\Artigo_Ultima')

injTable = readtable('injection order _ Coffees.xlsx', 'Sheet', 'Planilha1');

% Make column names valid for MATLAB R2018a
injTable.Properties.VariableNames = matlab.lang.makeValidName(injTable.Properties.VariableNames);

disp('Column names found in injection order file:')
disp(injTable.Properties.VariableNames')

% Expected columns after makeValidName: Nome, Ordem, Batch
excelNames  = injTable.Nome;
injOrderAll = injTable.Ordem;
batchAll    = injTable.Batch;

% Convert names to cell array of char
if isnumeric(excelNames)
    excelNames = cellstr(num2str(excelNames));
elseif ischar(excelNames)
    excelNames = cellstr(excelNames);
elseif iscell(excelNames)
    for j = 1:numel(excelNames)
        if isnumeric(excelNames{j})
            excelNames{j} = num2str(excelNames{j});
        end
    end
    excelNames = cellstr(excelNames);
else
    excelNames = cellstr(excelNames);
end

excelNames = excelNames(:);

% Convert injection order and batch to numeric
if iscell(injOrderAll)
    injOrderAll = cellfun(@(x) str2double(num2str(x)), injOrderAll);
end
if iscell(batchAll)
    batchAll = cellfun(@(x) str2double(num2str(x)), batchAll);
end

injOrderAll = double(injOrderAll(:));
batchAll    = double(batchAll(:));

% Match sample names with Excel metadata
SamplesName = cellstr(SamplesName);
SamplesName = SamplesName(:)';

[tf, loc] = ismember(SamplesName(:), excelNames(:));

if ~all(tf)
    disp('Samples not found in Excel file:')
    disp(SamplesName(~tf)')
    error('Matching error: some samples were not found in the injection order file.')
end

injOrder = injOrderAll(loc);
batchID  = batchAll(loc);

injOrder = double(injOrder(:)');
batchID  = double(batchID(:)');

%% 5.1 Build correction matrix: biological samples + QCs only

bioQCmask = classA_mask | classB_mask | qcMask;
bioQCmask = bioQCmask(:)';

X_lowess_input     = X_filtered(:, bioQCmask);
SamplesName_lowess = SamplesName(bioQCmask);
injOrder_lowess    = injOrder(bioQCmask);
batchID_lowess     = batchID(bioQCmask);
qcMask_lowess      = qcMask(bioQCmask);

% Remove samples with missing injection order or batch
validMask = ~isnan(batchID_lowess) & ~isnan(injOrder_lowess);

X_lowess_input     = X_lowess_input(:, validMask);
SamplesName_lowess = SamplesName_lowess(validMask);
injOrder_lowess    = injOrder_lowess(validMask);
batchID_lowess     = batchID_lowess(validMask);
qcMask_lowess      = qcMask_lowess(validMask);

%% 5.2 Sort by batch and injection order, then create global injection order
% This creates a single sequence from the first injection to the last injection across the 3 batches.

n = length(SamplesName_lowess);

sortTable = table((1:n)', batchID_lowess', injOrder_lowess', ...
    'VariableNames', {'OrigIdx','Batch','Order'});

sortTable = sortrows(sortTable, {'Batch','Order'});
ord = sortTable.OrigIdx';

X_lowess_input     = X_lowess_input(:, ord);
SamplesName_lowess = SamplesName_lowess(ord);
injOrder_lowess    = injOrder_lowess(ord);
batchID_lowess     = batchID_lowess(ord);
qcMask_lowess      = qcMask_lowess(ord);

% Global analytical sequence
% This is the x-axis used for LOWESS.
globalOrder = 1:length(SamplesName_lowess);

%% 5.3 LOWESS correction using all QCs together

X_lowess = X_lowess_input;
X_fit = nan(size(X_lowess_input));

span = 0.4;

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

        % LOWESS trend fitted only on QC injections
        y_fit_qc = smooth(x_qc_valid, y_qc_valid, span, 'loess');

        % Interpolate the LOWESS trend for all injections
        y_fit_all = interp1(x_qc_valid, y_fit_qc, globalOrder, 'linear', 'extrap');

        % Protection against unrealistically low fitted values
        minFit = 0.1 * nanmedian(y_qc_valid);
        y_fit_all(y_fit_all < minFit) = minFit;

        % QC reference to preserve the original intensity scale
        qc_ref = nanmedian(y_qc_valid);

        % MS-DIAL-like QC-based correction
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

        % If not enough QCs, keep the original values
        X_lowess(i, :) = y_all;
        X_fit(i, :) = nan;

    end
end

fprintf('MS-DIAL-like QC-based LOWESS correction completed.\n');

%% 5.4 Display final order used for correction

correctionOrderTable = table(SamplesName_lowess', batchID_lowess', injOrder_lowess', globalOrder', qcMask_lowess', ...
    'VariableNames', {'Sample','Batch','OriginalOrder','GlobalOrder','IsQC'});

disp(correctionOrderTable)

%% 5.5 Diagnostic plot for one feature

featureExample = 1;

qc_values_before = X_lowess_input(featureExample, qcMask_lowess);
qc_values_after  = X_lowess(featureExample, qcMask_lowess);

format long g

disp('QC values before LOWESS:')
disp(qc_values_before)

disp('QC values after LOWESS:')
disp(qc_values_after)

disp('STD of QCs before LOWESS:')
disp(std(qc_values_before))

disp('STD of QCs after LOWESS:')
disp(std(qc_values_after))

figure;
plot(globalOrder(qcMask_lowess), X_lowess_input(featureExample, qcMask_lowess), 'o')
hold on
plot(globalOrder, X_fit(featureExample,:), '-')
xlabel('Global injection order')
ylabel('Intensity')
title('MS-DIAL-like LOWESS correction using all QCs')

%% 5.6 Optional: check QC RSD before and after correction

qcMeanBefore = nanmean(X_lowess_input(:, qcMask_lowess), 2);
qcStdBefore  = nanstd(X_lowess_input(:, qcMask_lowess), 0, 2);
qcRsdBefore  = 100 * qcStdBefore ./ qcMeanBefore;

qcMeanAfter = nanmean(X_lowess(:, qcMask_lowess), 2);
qcStdAfter  = nanstd(X_lowess(:, qcMask_lowess), 0, 2);
qcRsdAfter  = 100 * qcStdAfter ./ qcMeanAfter;

fprintf('\nMedian QC RSD before LOWESS: %.2f %%\n', nanmedian(qcRsdBefore));
fprintf('Median QC RSD after LOWESS: %.2f %%\n', nanmedian(qcRsdAfter));

%% (OPTIONAL) SENSITIVITY TEST FOR THE LOWESS SPAN
% ========================================================================
% Not part of the main pipeline flow.
% Run this section manually to choose the lowessSpan for Section 5.3.


spans_test = [0.3 0.4 0.5 0.6 0.7 0.8 0.9 0.95 0.99];
rsdBySpan  = nan(size(spans_test));

for s_idx = 1:numel(spans_test)

    span_i = spans_test(s_idx);

    X_lowess_test = X_lowess_input;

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

            y_fit_qc = smooth(x_qc_valid, y_qc_valid, span_i, 'loess');
            y_fit_all = interp1(x_qc_valid, y_fit_qc, globalOrder, 'linear', 'extrap');

            minFit = 0.1 * nanmedian(y_qc_valid);
            y_fit_all(y_fit_all < minFit) = minFit;

            qc_ref = nanmedian(y_qc_valid);

            X_lowess_test(i, :) = (y_all ./ y_fit_all) * qc_ref;

        elseif sum(validQC) == 2

            x_qc_valid = x_qc(validQC);
            y_qc_valid = y_qc(validQC);

            [x_qc_valid, sortIdx] = sort(x_qc_valid);
            y_qc_valid = y_qc_valid(sortIdx);

            y_fit_all = interp1(x_qc_valid, y_qc_valid, globalOrder, 'linear', 'extrap');

            minFit = 0.1 * nanmedian(y_qc_valid);
            y_fit_all(y_fit_all < minFit) = minFit;

            qc_ref = nanmedian(y_qc_valid);

            X_lowess_test(i, :) = (y_all ./ y_fit_all) * qc_ref;

        else

            X_lowess_test(i, :) = y_all;

        end
    end

    qcMean_test = nanmean(X_lowess_test(:, qcMask_lowess), 2);
    qcStd_test  = nanstd(X_lowess_test(:, qcMask_lowess), 0, 2);
    qcRsd_test  = 100 * qcStd_test ./ qcMean_test;

    rsdBySpan(s_idx) = nanmedian(qcRsd_test);

    fprintf('Span = %.2f | QC RSD mediano apos LOWESS = %.2f %%\n', ...
        span_i, rsdBySpan(s_idx));
end

figure;
plot(spans_test, rsdBySpan, '-o');
xlabel('lowessSpan');
ylabel('QC RSD mediano apos LOWESS (%)');
title('Sensibilidade do LOWESS ao parametro span');
grid on;

clear X_lowess_test qcMean_test qcStd_test qcRsd_test span_i s_idx


%% ========================================================================
% (OPTIONAL) LEAVE-ONE-OUT CROSS-VALIDATION (LOOCV) OF THE LOWESS SPAN
% ========================================================================
% Not part of the main pipeline workflow.
% For each candidate span, remove one QC sample at a time, fit a LOWESS model using the remaining QC samples, and predict the value of the removed QC sample.
% Unlike the in-sample RSD, this error metric does not favor small spans due to overfitting, as the point being tested is never included in the model fitting process itself.

spans_test = [0.3 0.4 0.5 0.6 0.7 0.8 0.9 0.95 0.99];
x_qc_all   = globalOrder(qcMask_lowess);

loocvErrPctBySpan = nan(size(spans_test));

for s_idx = 1:numel(spans_test)

    span_i = spans_test(s_idx);
    featureErrPct = nan(size(X_lowess_input,1), 1);

    for i = 1:size(X_lowess_input, 1)

        y_qc = X_lowess_input(i, qcMask_lowess);
        validQC = ~isnan(y_qc) & y_qc > 0;

        if sum(validQC) < 4
            % LOOCV requires at least 3 points remaining after removing 1.
            continue
        end

        x_valid = x_qc_all(validQC);
        y_valid = y_qc(validQC);

        [x_valid, sortIdx] = sort(x_valid);
        y_valid = y_valid(sortIdx);

        nValid = numel(x_valid);
        predErrPct = nan(1, nValid);

        for k = 1:nValid

            x_train = x_valid([1:k-1, k+1:end]);
            y_train = y_valid([1:k-1, k+1:end]);

            x_test = x_valid(k);
            y_test = y_valid(k);

            try
                y_fit_train = smooth(x_train, y_train, span_i, 'loess');
                y_pred = interp1(x_train, y_fit_train, x_test, 'linear', 'extrap');
                predErrPct(k) = 100 * abs(y_test - y_pred) / y_test;
            catch
                predErrPct(k) = nan;
            end

        end

        featureErrPct(i) = nanmedian(predErrPct);

    end

    loocvErrPctBySpan(s_idx) = nanmedian(featureErrPct);

    fprintf('Span = %.2f | LOOCV erro mediano de predicao = %.2f %%\n', ...
        span_i, loocvErrPctBySpan(s_idx));

end

figure;
plot(spans_test, loocvErrPctBySpan, '-o');
xlabel('lowessSpan');
ylabel('LOOCV erro mediano de predicao (%)');
title('Validacao leave-one-out do LOWESS span');
grid on;

[~, bestIdx] = min(loocvErrPctBySpan);
fprintf('\nSpan recomendado pelo LOOCV: %.2f (menor erro de predicao)\n', ...
    spans_test(bestIdx));

clear x_qc_all featureErrPct predErrPct x_valid y_valid x_train y_train ...
    x_test y_test y_fit_train y_pred sortIdx nValid span_i s_idx i k

%% Output of this section
% X_lowess contains the corrected matrix: features x samples/QCs
% SamplesName_lowess contains sample names in the corrected order
% batchID_lowess contains batch IDs in the corrected order
% qcMask_lowess identifies QCs in the corrected matrix
% globalOrder is the injection order used for LOWESS

%% 6. INTER-BATCH ALIGNMENT AFTER LOWESS


% Initialize inter-batch corrected matrix
X_interbatch = X_lowess;

% Ensure correct format
qcMask_lowess    = qcMask_lowess(:)';
batchID_lowess   = batchID_lowess(:)';

% Remove NaNs from the batches
validBatchMask = ~isnan(batchID_lowess);
uniqueBatches = unique(batchID_lowess(validBatchMask));

for i = 1:size(X_lowess, 1)

    % Global QC for the feature
    qc_feature = X_lowess(i, qcMask_lowess);
    validQC = ~isnan(qc_feature) & qc_feature > 0;

    if sum(validQC) >= 2

        qc_feature_valid = qc_feature(validQC);

        % Global QC reference for this feature 
        global_ref = nanmedian(qc_feature_valid);

        for k = 1:length(uniqueBatches)

            b = uniqueBatches(k);

            batchMask = (batchID_lowess == b);

            % Protection (prevents logical error)
            if sum(batchMask) == 0
                continue
            end

            qcBatchMask = qcMask_lowess & batchMask;

            if length(qcBatchMask) ~= length(batchMask)
                error('Mask size mismatch (inter-batch)')
            end

            qc_batch_values = X_lowess(i, qcBatchMask);
            qc_batch_values = qc_batch_values(~isnan(qc_batch_values) & qc_batch_values > 0);

            if ~isempty(qc_batch_values)

                batch_ref = nanmedian(qc_batch_values);

                if batch_ref > 0

                    correctionFactor = global_ref / batch_ref;

                    % (optional) limit extremes
                    % correctionFactor = max(min(correctionFactor, 5), 0.2);
                    

                    X_interbatch(i, batchMask) = ...
                        X_lowess(i, batchMask) * correctionFactor;
                end
            end
        end
    end
end

fprintf('Inter-batch alignment completed.\n');

%% % Simple numerical check of inter-batch correction effect 

diff_matrix = X_interbatch - X_lowess;

disp('Max difference:')
disp(max(abs(diff_matrix(:))))

disp('Mean difference:')
disp(nanmean(abs(diff_matrix(:))))

%% 7. TPA NORMALIZATION AFTER LOWESS + INTER-BATCH

% Normalize each sample by its total peak area
% Soma total por amostra (ignorando NaN)
TPA = nansum(X_interbatch, 1);

% Avoid division by zero
TPA(TPA == 0) = eps;

% Normalization
X_tpa = bsxfun(@rdivide, X_interbatch, TPA);

fprintf('TPA normalization completed.\n');

% Verification
sum_after = nansum(X_tpa, 1);

fprintf('Minimum column sum after TPA: %.6f\n', min(sum_after));
fprintf('Maximum column sum after TPA: %.6f\n', max(sum_after));


%% PCA AFTER TPA NORMALIZATION
% X_tpa = features x samples
% For PCA, the matrix must be transposed to samples x features

% 1. Transpose matrix (samples x features)
X_pca = X_tpa';


% 2. Keep sample names in the same injection order
sample_names_pca = cellstr(SamplesName_lowess(:));

% 3. Feature names 
feature_names_pca = features_filtered(:);

for i = 1:numel(feature_names_pca)
    if isnumeric(feature_names_pca{i})
        feature_names_pca{i} = num2str(feature_names_pca{i});
    end
end

feature_names_pca = cellstr(feature_names_pca);

% 4.  Create numeric class vector in the same injection order
nSamples = numel(SamplesName_lowess);
y_pca = nan(nSamples,1);

for i = 1:nSamples
    
    name = sample_names_pca{i};
    
    if qcMask_lowess(i)
        y_pca(i) = 3;
        
    elseif strncmpi(name,'C',1)
        y_pca(i) = 1;
        
    elseif strncmpi(name,'T',1)
        y_pca(i) = 2;
        
    end
end

% 5. Optional string labels 
class_labels_pca = cell(nSamples,1);

for i = 1:nSamples
    if y_pca(i) == 1
        class_labels_pca{i} = 'ClassA';
    elseif y_pca(i) == 2
        class_labels_pca{i} = 'ClassB';
    elseif y_pca(i) == 3
        class_labels_pca{i} = 'QC';
    else
        class_labels_pca{i} = 'Unknown';
    end
end

% 6. Convert to double
X_pca = double(X_pca);


%% Selection of pre-treatment. Run items 8 and PCA for each pre-treatment method to evaluate which one works best for your dataset.

% 8. Autoscaling 
cd('C:\Users\pican\OneDrive\04. QUIMIOMETRIA\MatLab\1. Pacotes\Tutorial-PLS-DA-Quimiometria-master')


[Xauto, ~] = pretrat(X_pca, [], {'auto'});

% Check dimensions

fprintf('PCA matrix size: %d samples x %d features\n', size(Xauto,1), size(Xauto,2));
fprintf('Number of sample names: %d\n', numel(sample_names_pca));
fprintf('Number of feature names: %d\n', numel(feature_names_pca));
fprintf('Number of class values: %d\n', numel(y_pca));


% 8. Pareto
cd('C:\Users\pican\OneDrive\04. QUIMIOMETRIA\MatLab\1. Pacotes\Tutorial-PLS-DA-Quimiometria-master')


[Xpareto, ~] = pretrat(X_pca, [], {'pareto'});

% Check dimensions

fprintf('PCA matrix size: %d samples x %d features\n', size(Xpareto,1), size(Xpareto,2));
fprintf('Number of sample names: %d\n', numel(sample_names_pca));
fprintf('Number of feature names: %d\n', numel(feature_names_pca));
fprintf('Number of class values: %d\n', numel(y_pca));


% 8. Center
cd('C:\Users\pican\OneDrive\04. QUIMIOMETRIA\MatLab\1. Pacotes\Tutorial-PLS-DA-Quimiometria-master')


[Xcenter, ~] = pretrat(X_pca, [], {'center'});

% Check dimensions

fprintf('PCA matrix size: %d samples x %d features\n', size(Xcenter,1), size(Xcenter,2));
fprintf('Number of sample names: %d\n', numel(sample_names_pca));
fprintf('Number of feature names: %d\n', numel(feature_names_pca));
fprintf('Number of class values: %d\n', numel(y_pca));

% 8. Pareto scaling (R2018a compatível)
cd('C:\Users\pican\OneDrive\04. QUIMIOMETRIA\MatLab\1. Pacotes\Tutorial-PLS-DA-Quimiometria-master')

X_pca(X_pca <= 0) = eps;
Xlog = log10(X_pca);

[Xlogpareto, ~] = pretrat(Xlog, [], {'pareto'});

% Check dimensions
fprintf('PCA matrix size: %d samples x %d features\n', size(Xlogpareto,1), size(Xlogpareto,2));
fprintf('Number of sample names: %d\n', numel(sample_names_pca));
fprintf('Number of feature names: %d\n', numel(feature_names_pca));
fprintf('Number of class values: %d\n', numel(y_pca));

%%  PCA using PCA GUI
cd('C:\Users\pican\OneDrive\04. QUIMIOMETRIA\MatLab\1. Pacotes\pca_toolbox\pca_toolbox_1.5')
pca_gui;

%% PCA using PLS Toolbox / Eigenvector 

dataSet = dataset;
dataSet.data = Xaut;
dataSet.class{1,1} = y_pca;
dataSet.label{1,1} = sample_names_pca;
XQC = dataSet(y_pca == 3, :);
pca


%% 9. PCA TO VISUALIZE BATCH EFFECT
% This PCA uses the same corrected and normalized matrix, but colors samples by batch

% 1. Transpose matrix for PCA
X_pca = X_tpa';

% 2. Keep sample names in the same injection order
sample_names_pca = cellstr(SamplesName_lowess(:));

% 3. Feature names
feature_names_pca = cellstr(features_filtered(:));

% 4. Batch vector in the same injection order
y_batch = batchID_lowess(:);

% 5. Optional string labels for batches
batch_labels_pca = cell(numel(y_batch),1);
batch_labels_pca(y_batch == 1) = {'Batch1'};
batch_labels_pca(y_batch == 2) = {'Batch2'};
batch_labels_pca(y_batch == 3) = {'Batch3'};

% 6. Convert to double
X_pca = double(X_pca);

% 7. Autoscaling
cd('C:\Users\pican\OneDrive\04. QUIMIOMETRIA\MatLab\1. Pacotes\Tutorial-PLS-DA-Quimiometria-master')
[Xaut,~] = pretrat(X_pca, [], {'auto'});


% 8. Check dimensions
fprintf('PCA matrix size: %d samples x %d features\n', size(Xaut,1), size(Xaut,2));
fprintf('Number of sample names: %d\n', numel(sample_names_pca));
fprintf('Number of feature names: %d\n', numel(feature_names_pca));
fprintf('Number of batch values: %d\n', numel(y_batch));

% 9. Check alignment
table(sample_names_pca, y_batch, batch_labels_pca, ...
    'VariableNames', {'Sample','BatchNum','BatchLabel'})

% PCA using PCA GUI
cd('C:\Users\pican\OneDrive\04. QUIMIOMETRIA\MatLab\1. Pacotes\pca_toolbox\pca_toolbox_1.5')
pca_gui;

%% PCA using PLS Toolbox / Eigenvector (Para versões para atuais, R2018a usa somente PCA_gui)
dataSet = dataset;
dataSet.data = Xaut;
dataSet.class{1,1} = y_batch;
dataSet.label{1,1} = sample_names_pca;

pca

%% 10. SELECT ONLY CLASS A AND CLASS B AFTER LOWESS + INTER/INTRA-BATCH

% SamplesName_lowess is already in batch + injection order

SamplesName_lowess = cellstr(SamplesName_lowess);

% Class A = starts with "C"
classA_mask_lowess = strncmpi(SamplesName_lowess, 'C', 1);

% Class B = starts with "T"
classB_mask_lowess = strncmpi(SamplesName_lowess, 'T', 1);

bioMask_lowess = classA_mask_lowess | classB_mask_lowess;

X_corrected_bio = X_interbatch(:, bioMask_lowess);
SamplesName_bio = SamplesName_lowess(bioMask_lowess);
features_corrected_bio = features_filtered;

fprintf('Number of biological samples selected after correction: %d\n', size(X_corrected_bio,2));
disp(SamplesName_bio')

%% 11. EXPORT CORRECTED BIOLOGICAL SAMPLES TO EXCEL (TO TUPA)

X_corrected_bio = double(X_corrected_bio);

% Ensures valid names
varNames = matlab.lang.makeValidName(SamplesName_bio);
varNames = matlab.lang.makeUniqueStrings(varNames);

% Create a table (samples as columns)
T_export = array2table(X_corrected_bio, 'VariableNames', varNames);

features_corrected_bio = features_corrected_bio(:);

for i = 1:numel(features_corrected_bio)
    if isnumeric(features_corrected_bio{i})
        features_corrected_bio{i} = num2str(features_corrected_bio{i});
    elseif isempty(features_corrected_bio{i})
        features_corrected_bio{i} = '';
    end
end

features_corrected_bio = cellstr(features_corrected_bio);

T_export = addvars(T_export, features_corrected_bio, ...
    'Before', 1, 'NewVariableNames', 'Feature');

T_info = table((1:numel(SamplesName_bio))', SamplesName_bio(:), ...
    'VariableNames', {'InjectionPosition','SampleName'});

cd('C:\Users\pican\OneDrive\04. QUIMIOMETRIA\MatLab\Artigo_Cafe_In_Torrado\Artigo_Ultima\Antes da Curadoria\3. CLASS C AND T')

fileName = 'LOWESS_corrected_bio_4.xlsx';

if exist(fileName, 'file')
    delete(fileName);
end

writetable(T_export, 'LOWESS_corrected_bio_4.xlsx', 'Sheet', 'LOWESS_Bio');
writetable(T_info, 'LOWESS_corrected_bio_4.xlsx', 'Sheet', 'Sample_Info');

%% 12. TUPA MATRIX 

% Read back the Excel file after external TUPA normalization
cd('C:\Users\pican\OneDrive\04. QUIMIOMETRIA\MatLab\Artigo_Cafe_In_Torrado\Artigo_Ultima\Antes da Curadoria\3. CLASS C AND T')

% Reading 
T_final = readtable('LOWESS_corrected_bio_4.xlsx', ...
    'Sheet', 'LOWESS_Bio_final');

% Feature names 
features_final = T_final{:,1};

% Sample names
SamplesName_final = T_final.Properties.VariableNames(2:end);
SamplesName_final = cellstr(SamplesName_final);

% TUPA-normalized matrix: features x samples
X_final = T_final{:,2:end};
X_final = double(X_final);

%  Create class masks
nSamples = numel(SamplesName_final);

classA_mask_final = false(1, nSamples);
classB_mask_final = false(1, nSamples);


for i = 1:nSamples
    name = SamplesName_final{i};
    
    if strncmpi(name, 'C', 1)
        classA_mask_final(i) = true;
    elseif strncmpi(name, 'T', 1)
        classB_mask_final(i) = true;
    end
end

% Numeric class vector
y_final = nan(1, nSamples);

y_final(classA_mask_final) = 1;
y_final(classB_mask_final) = 2;

% Reorder: Class A first, then Class B
ord_final = [find(classA_mask_final), find(classB_mask_final)];

X_final_ordered = X_final(:, ord_final);
SamplesName_final_ordered = SamplesName_final(ord_final);
y_final_ordered = y_final(ord_final);

fprintf('TUPA matrix loaded and ordered successfully.\n');

%% REMOVE SAMPLE C1 (Outlier Removal)

SamplesName_final_ordered = cellstr(SamplesName_final_ordered);

% Create mask 
removeMask = strcmpi(SamplesName_final_ordered, 'C1');

% Verification 
disp('Removendo amostra:')
disp(SamplesName_final_ordered(removeMask))

% Apply removal
X_final_ordered(:, removeMask) = [];
SamplesName_final_ordered(removeMask) = [];
y_final_ordered(removeMask) = [];

%% Transpose matrix: samples x features

X_pca = X_final_ordered';

% Sample names in the same order as X_pca rows
sample_names_pca = cellstr(SamplesName_final_ordered(:));

% Number of samples
nSamples = numel(SamplesName_final_ordered);

% Class labels 
class_labels_pca = cell(nSamples,1);

for i = 1:nSamples
    if y_final_ordered(i) == 1
        class_labels_pca{i} = 'ClassA';
    elseif y_final_ordered(i) == 2
        class_labels_pca{i} = 'ClassB';
    else
        class_labels_pca{i} = 'Unknown';
    end
end

% Numeric response vector
y_pca = y_final_ordered(:);

% Feature names in the same order as X_pca columns
feature_names_pca = features_final(:);

for i = 1:numel(feature_names_pca)
    if isnumeric(feature_names_pca{i})
        feature_names_pca{i} = num2str(feature_names_pca{i});
    elseif isempty(feature_names_pca{i})
        feature_names_pca{i} = '';
    end
end

feature_names_pca = cellstr(feature_names_pca);

% Convert to double 
X_pca = double(X_pca);

% Check dimensions
fprintf('PCA matrix size: %d samples x %d features\n', size(X_pca,1), size(X_pca,2));
fprintf('Number of sample names: %d\n', numel(sample_names_pca));
fprintf('Number of class labels: %d\n', numel(class_labels_pca));
fprintf('Number of feature names: %d\n', numel(feature_names_pca));
fprintf('Number of y values: %d\n', numel(y_pca));

%% PCA GUI (CLASS A VERSUS CLASS B) USING TUPA-NORMALIZED DATA

% Autoscaling
cd('C:\Users\pican\OneDrive\04. QUIMIOMETRIA\MatLab\1. Pacotes\Tutorial-PLS-DA-Quimiometria-master')


[Xauto, ~] = pretrat(X_pca, [], {'auto'});


%% Apply PCA using pca_toolbox_1.5
cd('C:\Users\pican\OneDrive\04. QUIMIOMETRIA\MatLab\1. Pacotes\pca_toolbox\pca_toolbox_1.5')

pca_gui;

%% PLS Toolbox / Eigenvector dataset (Para versões para atuais, R2018a usa somente PCA_gui)

dataSet = dataset;
dataSet.data = Xaut;
dataSet.class{1,1} = y_pca;
dataSet.label{1,1} = sample_names_pca;
pca

%% 13. PREPARING DATA FOR PLS-DA
% IMPORTANT:
% - TUPA matrix is already loaded
% - samples were already reordered by class
% - now the goal is to prepare training and test sets
% - Kennard-Stone (KS) must be applied BEFORE autoscaling

%% Separation by classes
% X_pca is already in samples x features format
Xclass1 = X_pca(y_pca == 1, :);
Xclass2 = X_pca(y_pca == 2, :);

y1 = y_pca(y_pca == 1);
y2 = y_pca(y_pca == 2);

% Sample names for each class
names1 = sample_names_pca(y_pca == 1);
names2 = sample_names_pca(y_pca == 2);

%% Training and test sets using KS
cd('C:\Users\pican\OneDrive\04. QUIMIOMETRIA\MatLab\1. Pacotes\Tutorial-PLS-DA-Quimiometria-master')

[objects1, Xcal1, Xtest1, ycal1, ytest1] = caltestda(Xclass1, y1, 70, 'k', [], {'none'});
[objects2, Xcal2, Xtest2, ycal2, ytest2] = caltestda(Xclass2, y2, 70, 'k', [], {'none'});

%% Recover sample names after KS
idxcal1 = ismember(Xclass1, Xcal1, 'rows');
idxtest1 = ismember(Xclass1, Xtest1, 'rows');

idxcal2 = ismember(Xclass2, Xcal2, 'rows');
idxtest2 = ismember(Xclass2, Xtest2, 'rows');

names_cal1  = names1(idxcal1);
names_test1 = names1(idxtest1);

names_cal2  = names2(idxcal2);
names_test2 = names2(idxtest2);

%% Final training and test sets
Xcal = [Xcal1; Xcal2];
ycal = [ycal1; ycal2];
Xtest = [Xtest1; Xtest2];
ytest = [ytest1; ytest2];

sample_names_cal  = [names_cal1; names_cal2];
sample_names_test = [names_test1; names_test2];

%% Check sample tracking
disp('Calibration samples:')
table(sample_names_cal, ycal)

disp('Test samples:')
table(sample_names_test, ytest)

%% Autoscaling AFTER KS
mean_cal = mean(Xcal, 1);
std_cal  = std(Xcal, 0, 1);
std_cal(std_cal == 0) = 1;

Xcal_auto  = (Xcal  - mean_cal) ./ std_cal;
Xtest_auto = (Xtest - mean_cal) ./ std_cal;

%% PLS-DA
cd('C:\Users\pican\OneDrive\04. QUIMIOMETRIA\MatLab\1. Pacotes\classification_toolbox_6.0\classification_toolbox_6.0')
class_gui;

%% Bootstrap PLS-DA 
cd('C:\Users\pican\OneDrive\04. QUIMIOMETRIA\MatLab\1. Pacotes\cluster-toolbox-v2.0-master\cluster-toolbox-v2.0-master\cluster-toolbox-v2.0-master\cluster_toolbox')

Xtotal = [Xcal_auto; Xtest_auto];
ytotal = [ycal; ytest];
sample_names_total = [sample_names_cal; sample_names_test];

output = plsda_boots(Xtotal, ytotal, 1:size(Xtotal,1), 10, 1000, 1);
help plsda_boots