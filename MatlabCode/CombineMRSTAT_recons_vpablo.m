%%
clearvars; clc; close all force
addpath(genpath('/local_scratch/tmp/MRecon-5.5.17'))
addpath(genpath('/smb/user/pdomingu/DS-Data/Radiotherapie/Research/User/everste5/localMATLAB/Bart/bart4matlab_local'))
addpath(genpath('/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/tools/ReconCodeMATLAB/'))

%%

basepath = "/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/experiments/pablo/";
% patientNum=input("Patient number: ");
patients = [1 2 3 4 7 8 9 10 11];

target_mrstat_size = [224 224 240];

for patientNum = patients

    % baseData = fullfile(basepath, sprintf("Scans/MRSTAT_MRA_%03d/mrstatSense_recon_large5fista_75.mat",patientNum));
    %
    % originalData = load(baseData);
    % kspace_images = originalData.kspace_images;

    folder_recon = fullfile(basepath, sprintf("ReconAngio/MRSTAT_MRA_%03d/volRec/",patientNum));
    folder_recon = char(folder_recon);
    qmaps_3d = CombineMRSTAT_ReconData(folder_recon,target_mrstat_size);

    mask_data = imgaussfilt3(abs(qmaps_3d.PD),1)>0.25;
    for iter_points = 1:size(mask_data,1)
        mask_data(iter_points,:,:) = imfill(squeeze(mask_data(iter_points,:,:)),'holes');
    end

    masked_qmaps_3d = struct();
    masked_qmaps_3d.T1 = (qmaps_3d.T1) .*mask_data;
    masked_qmaps_3d.T2 = (qmaps_3d.T2) .*mask_data;
    masked_qmaps_3d.PD = (qmaps_3d.PD) .*mask_data;

    folder_orig = sprintf("/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/studies/angiography/recons/MRSTAT_MRA_%03d/parameter_maps.nii",patientNum);
    test = double(niftiread(folder_orig));

    % %%
    % as({test(:,:,:,1) qmaps_3d.T1 },'colormap','miha_t1','windowing',[1.5 3],'select','65,:,:,1')
    % as({test(:,:,:,2) qmaps_3d.T2 },'colormap','miha_t2','windowing',[0.1 0.2],'select','65,:,:,1')

    % masking code

    % corrected(:,:,:,1)=corr.T1;
    % corrected(:,:,:,2)=corr.T2;
    % corrected(:,:,:,3)=test(:,:,:,3); % Replace the generated one with the old
    % corrected(:,:,:,4)=corr.PD;

    masked_qmaps_3d.B1 = (test(:,:,:,3)) .*mask_data;

    original= struct();
    corrected=qmaps_3d;
    msk_corrected = masked_qmaps_3d;

    original.T1 = test(:,:,:,1);
    original.T2 = test(:,:,:,2);
    original.PD = test(:,:,:,5);
    original.B1 = test(:,:,:,3);

    corrected.B1 = original.B1;

    writePathOriginal = sprintf("/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/experiments/pablo/ReconsMatlabData/P%03d/original.mat", patientNum);
    writePathCorrected = sprintf("/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/experiments/pablo/ReconsMatlabData/P%03d/corrected.mat", patientNum);
    writePathMasked = sprintf("/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/experiments/pablo/ReconsMatlabData/P%03d/maskedCorr.mat", patientNum);

    save(writePathOriginal, "original");
    save(writePathCorrected, "corrected") ;
    save(writePathMasked, "msk_corrected");

end
