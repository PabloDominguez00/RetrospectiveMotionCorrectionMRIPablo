%% PrepareToBET
clear; clc;
% Step 1
baseDir = "/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/experiments/pablo/ReconsMatlabData/";

patients = [1 2 3 4 7 8 9 10 11];
% patients = 1;

for patientNum = patients
    dataPath = fullfile(baseDir, sprintf("P%03d/maskedCorr.mat", patientNum));
    niftiDir = fullfile(baseDir, sprintf("P%03d/nifti/", patientNum));

    fprintf("Preparing patient %03d\n",patientNum)

    if ~exist(niftiDir, 'dir')
        mkdir(niftiDir);
    end

    data=load(dataPath);

    T1Write = "T1.nii";
    T2Write = "T2.nii";
    WT1Write = "T1_W.nii";
    WT2Write = "T2_W.nii";

    T1=data.msk_corrected.T1;
    T2=data.msk_corrected.T2;

    T1_W=1./T1;
    T1_W(isinf(T1_W)) = 0;
    T1_W(isnan(T1_W)) = 0;

    T2_W=1./T2;
    T2_W(isinf(T2_W)) = 0;
    T2_W(isnan(T2_W)) = 0;

    niftiwrite(T1_W, fullfile(niftiDir, WT1Write));
    niftiwrite(T2_W, fullfile(niftiDir, WT2Write));
end

%% USE hd-bet
%   hd-bet -i T1_W.nii -o Brain_T1.nii.gz --save_bet_mask -device cpu
%

%%

baseDir = "/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/experiments/pablo/ReconsMatlabData/";

patients = [1 2 3 4 7 8 9 10 11];

for patientNum = patients
    dataPath = fullfile(baseDir, sprintf("P%03d/maskedCorr.mat", patientNum));
    OriginalPath = fullfile(baseDir, sprintf("P%03d/original.mat", patientNum));

    niftiDir = fullfile(baseDir, sprintf("P%03d/nifti/", patientNum));

    brainPath = fullfile(baseDir, sprintf("P%03d/brain.mat", patientNum));
    OrigBrainPath = fullfile(baseDir, sprintf("P%03d/OriginalBrain.mat", patientNum));

    betPath = fullfile(baseDir, sprintf("P%03d/bet.mat", patientNum));
    maskPath = fullfile(baseDir, sprintf("P%03d/mask.mat", patientNum));
    
    data=load(dataPath);
    original = load(OriginalPath);

    % if ~isfile(maskPath)
    %     warning("Mask not found for patient %03d",patientNum);
    %     continue
    % end

    path2bet = fullfile(niftiDir, "Brain_T1.nii.gz");
    bet = niftiread(path2bet);
    fprintf("Saving P%03d BET results \n",patientNum);
    save(betPath, "bet");

    mask = struct();
    path2mask = fullfile(niftiDir, "Brain_T1_bet.nii.gz");
    mask.uint8 = niftiread(path2mask);
    mask.bool = logical(niftiread(path2mask));
    fprintf("Saving P%03d Mask\n",patientNum);
    save(maskPath, "mask");

    brain = struct();
    brain.T1 = data.msk_corrected.T1.*mask.bool;
    brain.T2 = data.msk_corrected.T2.*mask.bool;
    brain.PD = data.msk_corrected.PD.*mask.bool;
    brain.B1 = data.msk_corrected.B1.*mask.bool;
    fprintf("Saving P%03d Brain \n",patientNum);
    save(brainPath, "brain");

    OriginalBrain = struct();
    OriginalBrain.T1 = original.original.T1.*mask.bool;
    OriginalBrain.T2 = original.original.T2.*mask.bool;
    OriginalBrain.PD = original.original.PD.*mask.bool;
    OriginalBrain.B1 = original.original.B1.*mask.bool;
    fprintf("Saving P%03d Original Brain \n",patientNum);
    save(OrigBrainPath, "OriginalBrain");

end