function runPaperAlignedTranslationSweep
% MATLAB correlation kernels under the Figure 2d zero-margin geometry.
% Source: QuickPIV Evaluation/src/EvaluationNotebooks/PIV3Devaluation.ipynb.
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root, fullfile(root, 'Examples'));
outputDir = fileparts(mfilename('fullpath'));
checkpointDir = fullfile(outputDir, 'figure2d-checkpoints');
if ~isfolder(checkpointDir)
    mkdir(checkpointDir);
end

width = 16;
volumeSize = [100 100 100];
starts = 1:width:volumeSize(1)-width+1;
[rowStarts, colStarts, depthStarts] = ndgrid(starts);
origins = [rowStarts(:), colStarts(:), depthStarts(:)];
shiftLevels = (0:35) / 10;
seeds = [1 2];
methods = ["none", "gaussian"];
rows = cell(numel(shiftLevels)*numel(methods), 13);
for level = 1:numel(shiftLevels)
    truth = shiftLevels(level);
    checkpoint = fullfile(checkpointDir, sprintf('shift-%02d.mat', level-1));
    if isfile(checkpoint)
        saved = load(checkpoint, 'vectors');
        vectors = saved.vectors;
    else
        vectors = zeros(size(origins,1), 3, numel(seeds), numel(methods));
        for trial = 1:numel(seeds)
            [a, b] = generateQuickPIVPair(volumeSize, [truth truth truth], ...
                Count=10, BlockSize=[width width width], Diameter=2, Seed=seeds(trial));
            for box = 1:size(origins,1)
                block = origins(box,:) + (0:width-1).';
                first = a(block(:,1), block(:,2), block(:,3));
                second = b(block(:,1), block(:,2), block(:,3));
                for m = 1:numel(methods)
                    [r,c,d] = piv3d.internal.xcorr3fftSP(first, second, char(methods(m)));
                    vectors(box,:,trial,m) = [r c d];
                end
            end
        end
        guardSize(outputDir);
        pending = fullfile(checkpointDir, 'pending.mat');
        save(pending, 'vectors', 'truth', 'seeds', 'origins', 'methods');
        movefile(pending, checkpoint, 'f');
        fprintf('Saved shift %.1f / 3.5 voxels.\n', truth);
    end

    for m = 1:numel(methods)
        predicted = reshape(permute(vectors(:,:,:,m), [1 3 2]), [], 3);
        nonfinite = any(~isfinite(predicted), 2);
        nonreal = any(imag(predicted) ~= 0, 2);
        valid = real(predicted(~nonfinite & ~nonreal, :));
        mae = mean(abs(valid-truth),1);
        spread = sqrt(mean((valid-mean(valid,1)).^2,1));
        row = (level-1)*numel(methods)+m;
        rows(row,:) = {truth, methods(m), size(predicted,1), sum(nonfinite), ...
            sum(nonreal & ~nonfinite), mae(1), mae(2), mae(3), mean(mae), ...
            spread(1), spread(2), spread(3), mean(spread)};
    end
end

summary = cell2table(rows, 'VariableNames', ...
    {'ShiftVoxels','Method','TotalVectors','Nonfinite','Complex','MAERow','MAEColumn', ...
    'MAEDepth','MeanComponentMAE','SpreadRow','SpreadColumn','SpreadDepth','MeanComponentSpread'});
guardSize(outputDir);
pending = fullfile(outputDir, 'figure2d-zero-margin-pending.csv');
writetable(summary, pending);
movefile(pending, fullfile(outputDir, 'figure2d-zero-margin.csv'), 'f');
end

function guardSize(outputDir)
files = dir(fullfile(outputDir,'**','*'));
assert(sum([files.bytes])+1e6 <= 2e9, 'Stopping before the 2 GB artifact limit.');
end
