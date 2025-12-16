%% this is for resampling of PET2Par scale for PET from 1 GCMs = [CNRM]
clearvars -except PET_hist_fut_merged
%% load the his and fut GCM PET
load('PET_hist_fut_merged.mat','PET_hist_fut_merged')
%% For resampling :
% - Then carry out resampling
PET_ReSampled = cell(4,7); % in the 1st row copy 5 gcm names
PET_ReSampled{1,1} = {'RCM'};
PET_ReSampled{2,1} = PET_hist_fut_merged{2,5};% load PET data from 115 yrs  = hist+fut
PET_ReSampled{2,2} = {'hist+fut'};
%% ReSampling 4*4 to 8*8 scale
% clearvars -except PET_hist_fut_merged PET_ReSampled
a = cell(1,4);
for i=1:4 % i is number of grid cell
    a{1,i} = ones(1,2).*i;
end
m = cell2mat(a);
n = m';
% P is a 4*4 data
data = PET_ReSampled{2,1};
depth=size(data,3);
pet_Resampled01 = nan(8,8,depth); % GCM pcp reSampled

for g=1 % gcm number
    pet_Resampled01 = nan(8,8,depth); % GCM pcp reSampled
    PET = PET_ReSampled{2,g};
    for k=1:depth % depth of 3D
        for i=1:8
            for j=1:8
                pet_Resampled01(i,j,k) = PET(n(i),m(j),k);
            end
        end
    end
    PET_ReSampled{3,g} = pet_Resampled01;
end
PET_ReSampled{3,2} = {'resampled PET'};
%%
save('PET_ReSampled.mat','PET_ReSampled')
%% Now split his and fut separatly
for i=1
    a = PET_ReSampled{3,i};
    PET_ReSampled{5,i} = a(:,:,1:913);
    PET_ReSampled{5,2} = {'hist resampled PET'};
    % future
    PET_ReSampled{6,i} = a(:,:,9132:end);
    PET_ReSampled{6,2} = {'fut resampled PET'};
end
%%
