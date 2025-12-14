%% Scripts to calculate spectral entropy in different frequency bands
% Eline Schaft, 2025
% Code corresponding to Schaft et al. - Spectral Entropy Variability of
% intra-operative electrocorticography predicts outcome after epilepsy
% surgery in people with focal cortical dysplasia.

%% Set paths
addpath('\path\to\fieldtrip');
addpath('\path\to\fieldtrip_private');
ft_defaults

%% Set data path
cfg.dataPath = '\path\to\data';
cfg.savePath = '\path\to\save';

%% Load ioECoG file with epochs
load(fullfile(cfg.dataPath,'ioECoG_epochs.mat'));

%% Calculate spectral entropy
tableSpectralEn = table;        % Table to save all data
row = 1;
for ii = 1:height(patients)
    RESPnr = patients.RESPnr{ii};
    fprintf('... Running %s ... \n', RESPnr)
    positionspre = strsplit(patients.Preresection{ii},',');     % All positions pre-resection
    positionspost = strsplit(patients.Postresection{ii},',');   % All positions post-resection
    positions = [positionspre,positionspost];                   % All positions
    for jj = 1:length(positions)
        pos = ['SITUATION' positions{jj}];
        fprintf('Running %s \n', pos)

        fs = dataioECoG(ii).Fs;

        epochs = dataioECoG(ii).(pos).epochs;
        for kk = 1:size(epochs,1)
            channelname = dataioECoG(ii).(pos).ch{kk};
            curepochmatrix = squeeze(epochs(kk,:,:));
            Spectral = zeros(size(curepochmatrix,1),8);
            for ss = 1:size(curepochmatrix,1)
                [Spectral(ss,1)] = SpecEn(curepochmatrix(ss,:));         % Broadband
                [~,Spectral(ss,2)] = SpecEn(curepochmatrix(ss,:),'Freqs', [1/(fs/2), 4/(fs/2)]);
                [~,Spectral(ss,3)] = SpecEn(curepochmatrix(ss,:),'Freqs', [4/(fs/2), 8/(fs/2)]);
                [~,Spectral(ss,4)] = SpecEn(curepochmatrix(ss,:),'Freqs', [8/(fs/2), 12/(fs/2)]);
                [~,Spectral(ss,5)] = SpecEn(curepochmatrix(ss,:),'Freqs', [12/(fs/2), 20/(fs/2)]);
                [~,Spectral(ss,6)] = SpecEn(curepochmatrix(ss,:),'Freqs', [20/(fs/2), 80/(fs/2)]);
                [~,Spectral(ss,7)] = SpecEn(curepochmatrix(ss,:),'Freqs', [80/(fs/2), 250/(fs/2)]);
                [~,Spectral(ss,8)] = SpecEn(curepochmatrix(ss,:),'Freqs', [250/(fs/2), 500/(fs/2)]);
            end
            % Fill table with all data
            tableSpectralEn.RESPnr{row} = RESPnr;
            tableSpectralEn.Situation{row} = pos;
            tableSpectralEn.SampleFrequency(row) = fs;
            tableSpectralEn.Channelname{row} = channelname;
            tableSpectralEn.Broadband{row} = Spectral(:,1);
            tableSpectralEn.Frequencyband1{row} = Spectral(:,2);
            tableSpectralEn.Frequencyband2{row} = Spectral(:,3);
            tableSpectralEn.Frequencyband3{row} = Spectral(:,4);
            tableSpectralEn.Frequencyband4{row} = Spectral(:,5);
            tableSpectralEn.Frequencyband5{row} = Spectral(:,6);
            tableSpectralEn.Frequencyband6{row} = Spectral(:,7);
            tableSpectralEn.Frequencyband7{row} = Spectral(:,8);
            row = row + 1;
        end
    end
end

%% Save data
save(fullfile(cfg.savePath,'SpectralEntropy'),'tableSpectralEn','-v7.3')