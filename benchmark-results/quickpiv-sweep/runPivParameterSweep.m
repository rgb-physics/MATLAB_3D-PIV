addpath(pwd, fullfile(pwd,'Examples'));
ps=parallel.Settings;
ps.Pool.AutoCreate=false;
sz=[32 32 32];
widths=[7 11 15];
pitches=[4 8];
diameters=[1 2 4];
counts=[500 2000 8000];
translations=[0 0 0; .25 -.35 .45; 1.2 -1.6 .55; 2 2 2; 3.3 -2.7 1.4];
methods={'none','centroid','gaussian'};
out=cell(3*3*5*3*3*2*3,16);
n=0;
caseNumber=0;
byteLimit=2e9;
writeReserve=1e6;
outputDir=fileparts(mfilename('fullpath'));
checkpointDir=fullfile(outputDir,'checkpoints');
if ~isfolder(checkpointDir)
    mkdir(checkpointDir);
end
for diameter=diameters
    for count=counts
        for shift=translations.'
            shift=shift.';
            truth=shift([2 1 3]);
            for seed=1:3
                caseNumber=caseNumber+1;
                checkpoint=fullfile(checkpointDir,sprintf('case-%03d.mat',caseNumber));
                rowsPerCase=numel(widths)*numel(pitches)*numel(methods);
                if isfile(checkpoint)
                    saved=load(checkpoint,'caseRows');
                    out(n+(1:rowsPerCase),:)=saved.caseRows;
                    n=n+rowsPerCase;
                    continue
                end
                firstRow=n+1;
                [a,b]=generateQuickPIVPair(sz,shift,Count=count,Diameter=diameter,Seed=seed);
                for width=widths
                    half=(width-1)/2;
                    keep=false(sz);
                    keep(1+half:end-half,1+half:end-half,1+half:end-half)=true;
                    for pitch=pitches
                        for method=methods
                            r=piv3d.estimateSparse(a,b,keep,keep,[pitch pitch pitch],half,method{1});
                            finite=all(isfinite(r.shiftsXYZ),2);
                            realRow=all(imag(r.shiftsXYZ)==0,2);
                            good=finite & realRow;
                            err=real(r.shiftsXYZ(good,:))-truth;
                            mag=sqrt(sum(err.^2,2));
                            out(n+1,:)={diameter,count,shift(1),shift(2),shift(3),seed,width,pitch, ...
                                method{1},size(r.shiftsXYZ,1),sum(~finite),sum(finite & ~realRow), ...
                                sum(abs(err),'all'),sum(sum(err.^2,2)),sum(mag>1),max([0;mag])};
                            n=n+1;
                        end
                    end
                end
                caseRows=out(firstRow:n,:);
                temporary=fullfile(checkpointDir,'pending.mat');
                savedFiles=dir(fullfile(outputDir,'**','*'));
                assert(sum([savedFiles.bytes])+writeReserve<=byteLimit, 'Stopping before the 2 GB artifact limit.');
                save(temporary,'caseRows');
                movefile(temporary,checkpoint,'f');
                if mod(caseNumber,15)==0
                    fprintf('Checkpointed %d of 135 volume pairs.\n',caseNumber);
                end
            end
        end
    end
end
t=cell2table(out(1:n,:),'VariableNames',{'Diameter','ParticleCount','ShiftRow','ShiftColumn', ...
    'ShiftDepth','Seed','WindowWidth','Pitch','Method','Vectors','Nonfinite','Complex', ...
    'AbsoluteComponentErrorSum','SquaredVectorErrorSum','VectorsOver1Voxel','MaxVectorError'});
savedFiles=dir(fullfile(outputDir,'**','*'));
assert(sum([savedFiles.bytes])+writeReserve<=byteLimit, 'Stopping before the 2 GB artifact limit.');
writetable(t,fullfile(fileparts(mfilename('fullpath')),'piv-parameter-sweep.csv'));
disp(groupsummary(t,'Method','sum',{'Vectors','Nonfinite','Complex','AbsoluteComponentErrorSum', ...
    'SquaredVectorErrorSum','VectorsOver1Voxel'}));
