%%
clearvars; close all force
addpath(genpath('/local_scratch/tmp/MRecon-5.5.17'))
addpath(genpath('/smb/user/pdomingu/DS-Data/Radiotherapie/Research/User/pdomingu/localMATLAB/Bart/bart4matlab_local'))
addpath(genpath('/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/tools/ReconCodeMATLAB/'))

target_mrstat_size = [224 224 240];
target_folder = '/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/experiments/pablo/ReconAngio/MRSTAT_MRA_003/juliaRecon/volRec/';
qmaps_3d{2} = CombineMRSTAT_ReconData(target_folder,target_mrstat_size);
target_folder = '/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/studies/angiography/recons/MRSTAT_MRA_001/parameter_maps';
% target_folder = '/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/studies/angiography/prototypes/MRSTAT_MRA_003/Julia/volRec/';
% qmaps_3d(1) = CombineMRSTAT_ReconData(target_folder,target_mrstat_size);
qmaps_3d{1} = double(niftiread(target_folder));

%%
% as({qmaps_3d(:).T1},'colormap','miha_t1','windowing',[1.5 3],'select','65,:,:,1')
% as({qmaps_3d(:).T2},'colormap','miha_t2','windowing',[0.1 0.2],'select','65,:,:,1')
%% compare data
mask_data = abs(qmaps_3d(2).PD)>0.15 ;
i_cor_pd ={};
for iter_vol = 1:2
    i_cor_pd{iter_vol} = 1./(mask_data.*abs(qmaps_3d(iter_vol).PD));
    med_val = median(i_cor_pd{iter_vol}(mask_data(:)==1));
    i_cor_pd{iter_vol}(isnan(i_cor_pd{iter_vol})) =med_val;
    i_cor_pd{iter_vol}(isinf(i_cor_pd{iter_vol})) =med_val;
    i_cor_pd{iter_vol} = imgaussfilt3(i_cor_pd{iter_vol},15);
end

%%
slice2check_tra = 65;
figure(99);clf
%plot T1
cell_str = {'uncorrected','corrected'};
for iter_vol = 1:2
subaxis(2,3,1+(iter_vol-1)*3); MRSTAT_qmapPlot(abs(squeeze(qmaps_3d(iter_vol).T1(slice2check_tra,:,:).*mask_data(slice2check_tra,:,:))),'T1',[0 3]); axis ij
ylabel(cell_str{iter_vol})
end
%plot T2
for iter_vol = 1:2
subaxis(2,3,2+(iter_vol-1)*3); MRSTAT_qmapPlot(abs(squeeze(qmaps_3d(iter_vol).T2(slice2check_tra,:,:).*mask_data(slice2check_tra,:,:))),'T2',[0 0.2]); axis ij

end

for iter_vol = 1:2
subaxis(2,3,3+(iter_vol-1)*3); MRSTAT_qmapPlot(abs(squeeze(qmaps_3d(iter_vol).PD(slice2check_tra,:,:).*mask_data(slice2check_tra,:,:).*i_cor_pd{iter_vol}(slice2check_tra,:,:))),'PD',[0 2]);; axis ij

end
%
slice2check_cor = 120;
figure(101);clf
%plot T1
cell_str = {'uncorrected','corrected'};
for iter_vol = 1:2
subaxis(2,3,1+(iter_vol-1)*3,'SV',0); MRSTAT_qmapPlot(abs(squeeze(qmaps_3d(iter_vol).T1(:,slice2check_cor,:).*mask_data(:,slice2check_cor,:))),'T1',[0 3]); %axis ij
ylabel(cell_str{iter_vol})
end
%plot T2
for iter_vol = 1:2
subaxis(2,3,2+(iter_vol-1)*3); MRSTAT_qmapPlot(abs(squeeze(qmaps_3d(iter_vol).T2(:,slice2check_cor,:).*mask_data(:,slice2check_cor,:))),'T2',[0 0.2]); %axis ij

end

for iter_vol = 1:2
subaxis(2,3,3+(iter_vol-1)*3); MRSTAT_qmapPlot(abs(squeeze(qmaps_3d(iter_vol).PD(:,slice2check_cor,:).*mask_data(:,slice2check_cor,:).*i_cor_pd{iter_vol}(:,slice2check_cor,:))),'PD',[0 2]);;% axis ij

end
