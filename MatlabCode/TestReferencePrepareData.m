%V1.1
%% Takes the data from mrstatSense_recon_large5fista_75, generates a file 
% called normalized_mrstatSense_recon_large5fista_75 and normalizes it. 
% Store the values used to the normalization in p1 & p99 in a matlab file.
% Generates a new reference with the normalized data storing it in
% normalized_inputReference. 
% This is made to exec the motion correction algorithm whith all the data at
% a similar level of contrast, improving the results. 
% After the motion correction, and repackaging in the corrected figure, it 
% has to be renormalized, so there isn't any data lost 

clear; clc; close all;

addpath('/nfs/rtfs03/storage/home/pdomingu/MatlabFunctions/ScriptsMatlab/')

% basepath="/nfs/rtfs03/storage/home/pdomingu/scans/";

% FOR TESTING
basepath="/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/experiments/pablo/TestReferenceScan"; 

folders = dir(basepath);
folders = folders([folders.isdir]);
folders = folders(~ismember({folders.name},{'.','..'})); % Delete . and ..

while true
    patientNum=input("Enter the number of the patient to normalize their data (0 to exit):");
    if patientNum==0
        fprintf("Exiting\n");
        break;
    end
    
    fprintf("Patient: MRSTAT_MRA_%03d\n", patientNum)
    patientFolder = sprintf("MRSTAT_MRA_%03d", patientNum);
    patientPath = fullfile(basepath, patientFolder);
    dataPath = fullfile(patientPath, "mrstatSense_recon_large5fista_75.mat");

    originalReferencePath = fullfile(patientPath, "OriginalReference.mat");
    contrastedReferencePath = fullfile(patientPath, "contrastedReference.mat");
    oneReferencePath = fullfile(patientPath, "oneReference.mat");

    try
        S = load(dataPath);
        kspace_images_gibbs = S.kspace_images;
        intensity_cor = S.intensity_cor;
    catch ME
        error("No data loaded")
    end

    % Perform Gibbs correction b4 everything
    % kspace_images_gibbs=kspace_images_intensity_orig.*intensity_cor; We
    % do it on the correction code
    kspace_images=ApplyRieszFilter(kspace_images_gibbs,[0.65,0.65,0.65],[0.2,0.2,0.2]);

    % Choosing the corrupted images
    index_moved = input("Enter the number/s of the motion corrupted image/s ex [2 3]: ");
    if all(index_moved <= size(kspace_images,4))

        index_notmoved = 1:size(kspace_images,4);
        index_notmoved(index_moved) = [];
        
        % Original
        motionless_ref = mean(kspace_images(:,:,:,index_notmoved),4);

        disp("Saving original reference in: " + originalReferencePath);
        save(originalReferencePath, "motionless_ref");

        % More contrast
        mask_data = imgaussfilt3(abs(mean((kspace_images),4)),1)>3;
        for iter_points = 1:size(mask_data,1)
            mask_data(iter_points,:,:) = imfill(squeeze(mask_data(iter_points,:,:)),'holes');
        end

        contrast_motionless_ref =(abs(kspace_images(:,:,:,5))-abs(kspace_images(:,:,:,1))).*mask_data;
        contrast_motionless_ref=complex(contrast_motionless_ref);

        disp("Saving contrast reference in: " + contrastedReferencePath);
        save(contrastedReferencePath, "contrast_motionless_ref");

        % One reference
        one_motionless_ref = kspace_images(:,:,:,1);

        disp("Saving one reference in: " + oneReferencePath);
        save(oneReferencePath, "one_motionless_ref");


    else
        error("Index of the moved image out of bounds")
    end
    fprintf("\n")

end




