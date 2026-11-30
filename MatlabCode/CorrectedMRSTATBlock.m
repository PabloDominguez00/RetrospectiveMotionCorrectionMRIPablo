%% New Version after Edwin revision:
%Replace corrupted MR for their corrected versions for MR-STAT
clear; clc; close all;

basepath="/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/experiments/pablo/Scans";

patients = [1 2 3 4 6 7 8 9 10 11];
for patientNum = patients
    % while true
    %     patientNum=input("Patient number (0 to exit):");
    %     if patientNum==0
    %         fprintf("Exiting\n");
    %         break;
    %     end

    fprintf("Patient: MRSTAT_MRA_%03d\n", patientNum)
    patientFolder = sprintf("MRSTAT_MRA_%03d", patientNum);
    patientPath = fullfile(basepath, patientFolder);

    correctedPath = fullfile(patientPath, "corrected/");
    originalBlock = fullfile(patientPath, "mrstatSense_recon_large5fista_75.mat");
    correctedBlock = fullfile(patientPath, sprintf("corrected_mrstatSense_5_%03d.mat", patientNum));

    % Pre-checks
    if ~exist(patientPath,"dir")
        error("No folder for patient %s\n", patientFolder);
    end

    if ~exist(correctedPath, "dir")
        warning("%s not found\n",correctedPath);
        continue;
    end

    if ~exist(originalBlock,"file")
        error("mrstatSense_recon_large5fista_75.mat not found at %s", originalBlock);
    end

    %----------------------------------------------------------------------

    % Load original data directly
    fprintf("Loading original data...\n");

    data = load(originalBlock, 'kspace_images', 'intensity_cor');
    kspace_images = data.kspace_images;
    intensity_cor=data.intensity_cor;

    fprintf("Original data loaded\n");

    % Select indices to replace:
    % rmIndex=input("Select which index should be replaced (ej: [2 3]):");

    rmIndex = [2 3];

    if any(rmIndex < 1) || any(rmIndex > size(kspace_images,4))
        error("Invalid rmIndex values");
    end

    for i =1:length(rmIndex)
        rmId=rmIndex(i);

        L_val  = sprintf('%.1f', 1.0);
        L2_val = sprintf('%.1f', 0.8);

        % correctedFiles=dir(fullfile(correctedPath, sprintf("correctedImage%dL_%s-L2_%s_ti_128.mat", rmId, L_val,L2_val)));
        correctedFiles=dir(fullfile(correctedPath, sprintf("correctedImage%dL_%s-L2_%s_ti_128.mat", rmId, L_val,L2_val)));
        if isempty(correctedFiles)
            warning("No file found for slice %d with L=%s y L2=%s", rmId, L_val, L2_val);
            continue;
        else
            filePath = fullfile(correctedPath, correctedFiles(1).name);
            correctedData = load(filePath);

            afterVar = fieldnames(correctedData);
            motionPars=afterVar(contains(afterVar,"motion"));
            motionParameters=correctedData.(motionPars{1}); %Obtain calculated motion parameters
            afterVar = afterVar(contains(afterVar,"after"));

            if isempty(afterVar)
                warning("Error while loading var corrected_image%d_after_%03d\n", rmId, patientNum);
                continue;
            else
                % Replace corrupted with normal
                kspace_images(:,:,:,rmId)=correctedData.(afterVar{1});
                fprintf("MR %d replaced with %s\n", rmId, correctedFiles(1).name);
            end
        end
    end

    movedImage=load(originalBlock,"kspace_images");
    kspace_images_old_gibbs=movedImage.kspace_images; % originalImg
    % Correcting the Gibbs ringing
    kspace_images_old=ApplyRieszFilter(kspace_images_old_gibbs,[0.65,0.65,0.65],[0.2,0.2,0.2]);

    % Mask:
    mask_small = imerode((abs(intensity_cor)>0),strel('sphere',11));

    scalingImages = abs(kspace_images./kspace_images_old).*(intensity_cor>0);
    numK = size(scalingImages,4);
    scalingFactor = zeros(1, numK);

    for iter_k = 1:size(scalingImages,4)
        tmp = scalingImages(:,:,:,iter_k);
        tmp(isnan(tmp)) = 0;
        tmp(isinf(tmp)) = 0;
        scalingFactor(iter_k) = 1./median(nonzeros(tmp(:)));
    end

    aux_kspace_images=kspace_images_old;

    for idx = 1:length(rmIndex)
        movedFrame=rmIndex(idx);

        kspace_images(:,:,:,movedFrame) = kspace_images(:,:,:,movedFrame).*scalingFactor(movedFrame);

        spatial_scaling = (abs(kspace_images_old(:,:,:,movedFrame))./abs(kspace_images(:,:,:,movedFrame)).*(mask_small));
        spatial_scaling(spatial_scaling==0) = 1;
        spatial_scaling = imgaussfilt3(spatial_scaling,15,'filterdomain','spatial');

        kspace_images(:,:,:,movedFrame) = kspace_images(:,:,:,movedFrame).*spatial_scaling;

        contrastCorrected=kspace_images(:,:,:,movedFrame);

        aux_kspace_images(:,:,:,movedFrame)=contrastCorrected;

        fprintf("Corrected frame %d (global & local): %.4f\n", ...
            movedFrame, scalingFactor(movedFrame));

    end

    if exist(correctedBlock, "file")
        warning("Overwriting existing file: %s", correctedBlock);
    end

    % Saved updated copy
    save(correctedBlock,'kspace_images', 'intensity_cor', "rmIndex", "motionParameters");
    fprintf("Updated file saved on: %s\n\n", correctedBlock);

end
