%%
% while true
%     patientNum=input("Patient number (0 to exit):");
%     if patientNum == 0
%         fprintf("Exiting...\n")
%         break;
%     end
% 
%     baseDir = "/nfs/rtfs03/storage/home/pdomingu/scans/";
%     baseDir_nifti = "/nfs/rtfs03/storage/home/pdomingu/scans/niftiRecon/";
% 
%     outDir_nifti = fullfile(baseDir, sprintf("P%d", patientNum));
% 
%     vol2load=fullfile(baseDir, sprintf("volumesP%d.mat", patientNum));
%     T1Write = fullfile([''], sprintf("P%dcorrectedT1_2.nii", patientNum));
%     T2Write = fullfile([''], sprintf("P%dcorrectedT2_2.nii", patientNum));
% 
%     data=load(vol2load);
%     PreMask = abs(data.corrected.PD)>0.15;
%     CorrT1=data.corrected.T1;
% 
%     CorrT1_weighted = 1/CorrT1;
%     CorrT1_weighted(isinf(CorrT1_weighted)) = 0;
%     CorrT1_weighted(isnan(CorrT1_weighted)) = 0;
%     CorrT1_weighted = CorrT1_weighted.*PreMask;
%     datacrop = find(squeeze(sum(sum(PreMask,2),3))~=0);
%     CorrT1_weighted = CorrT1_weighted(datacrop,:,:);
%     CorrT2_weighted = 1/CorrT2;
%     CorrT2_weighted(isinf(CorrT2_weighted)) = 0;
%     CorrT2_weighted(isnan(CorrT2_weighted)) = 0;
%     CorrT2_weighted = CorrT2_weighted.*PreMask;
% 
%     CorrT2=data.corrected.T2;
%     % infoHeader=niftiinfo(T1Write);
%     infoHeader.PixelDimensions = [1 1 1]; % correct pixel dimensions
%     % infoHeader.DisplayIntensityRange =[0 2];
%     % infoHeader.SpatialDimension = 3;
%     % infoHeader.FrequencyDimension = 2;
%     % infoHeader.PhaseDimension = 1;
%     niftiwrite((flip(permute(imgaussfilt3(CorrT1_weighted,0.5).*PreMask(datacrop,:,:),[3 2 1]),2)), T1Write);
%     niftiwrite(CorrT2, T2Write);
% 
%     % gzip(T1Write);
%     % gzip(T2Write);
% 
% 
% end
%%


% % target_folder = '/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/studies/angiography/recons/MRSTAT_MRA_001/parameter_maps.nii';
% P11_01=gunzip("TestP11Seg_mixeltype.nii.gz");
% P11_0=gunzip("TestP11Seg_pveseg.nii.gz");
% P11_1=gunzip("TestP11Seg_pve_0.nii.gz");
% P11_2=gunzip("TestP11Seg_pve_1.nii.gz");
% P11_3=gunzip("TestP11Seg_pve_2.nii.gz");
% % P11_4=gunzip("TestP11Seg_pve_3.nii.gz");
% 
% Z = double(niftiread(P11_01{1}));
% A = double(niftiread(P11_0{1}));
% B = double(niftiread(P11_1{1}));
% C = double(niftiread(P11_2{1}));
% D = double(niftiread(P11_3{1}));
% % E = double(niftiread(P11_4{1}));
% 
% as({Z A B C D E})
%%
clear; clc;
%fast -t 1 -n 3 -H 0.1 -I 6 -l 20.0 -g -b -o
%fast -t 1 -n 4 -H 0.1 -I 6 -l 20.0 -g -b -o

baseDir = "/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/experiments/pablo/Recons";

while true
    patientNum=input("Patient number (0 to exit):");
    if patientNum == 0
        fprintf("Exiting...\n")
        break;
    end
    patientFolder=fullfile(baseDir, sprintf("P%03d/",patientNum));
    vol2load=fullfile(patientFolder, sprintf("VolumesP%d.mat", patientNum));
    data=load(vol2load);

    outDir_nifti = fullfile(patientFolder, "nifti");

    if ~exist(outDir_nifti, 'dir')
        mkdir(outDir_nifti);
    end

    T1Write = sprintf("P%dcorrectedT1.nii", patientNum);
    T2Write = sprintf("P%dcorrectedT2.nii", patientNum);
    WT1Write = sprintf("WeightedP%dcorrectedT1.nii", patientNum);
    WT2Write = sprintf("WeightedP%dcorrectedT2.nii", patientNum);

    CorrT1=data.corrected.T1;
    CorrT2=data.corrected.T2;

    CorrT1_weighted=1./CorrT1;
    CorrT1_weighted(isinf(CorrT1_weighted)) = 0;
    CorrT1_weighted(isnan(CorrT1_weighted)) = 0;

    CorrT2_weighted=1./CorrT2;
    CorrT2_weighted(isinf(CorrT2_weighted)) = 0;
    CorrT2_weighted(isnan(CorrT2_weighted)) = 0;

    %--------------Original---------------

    OWT1Write = sprintf("WeightedP%doriginalT1.nii", patientNum);
    OWT2Write = sprintf("WeightedP%doriginalT2.nii", patientNum);

    OrigT1=data.original(:,:,:,1);
    OrigT2=data.original(:,:,:,2);

    OrigT1_weighted=1./OrigT1;
    OrigT1_weighted(isinf(OrigT1_weighted)) = 0;
    OrigT1_weighted(isnan(OrigT1_weighted)) = 0;

    OrigT2_weighted=1./OrigT2;
    OrigT2_weighted(isinf(OrigT2_weighted)) = 0;
    OrigT2_weighted(isnan(OrigT2_weighted)) = 0;

    % niftiwrite(CorrT1, T1Write);
    % niftiwrite(CorrT2, T2Write);
    niftiwrite(CorrT1_weighted, fullfile(outDir_nifti, WT1Write));
    niftiwrite(CorrT2_weighted, fullfile(outDir_nifti, WT2Write));

    niftiwrite(OrigT1_weighted, fullfile(outDir_nifti, OWT1Write));
    niftiwrite(OrigT2_weighted, fullfile(outDir_nifti, OWT2Write));

    % gzip(T1Write);
    % gzip(T2Write);
    gzip(fullfile(outDir_nifti, WT1Write));
    gzip(fullfile(outDir_nifti, WT2Write));

    gzip(fullfile(outDir_nifti, OWT1Write));
    gzip(fullfile(outDir_nifti, OWT2Write));


end
%% USE hd-bet
% hd-bet -i WeightedP3correctedT2.nii.gz -o BRAIN/WeightedP3correctedT2_BRAIN.nii.gz -device cpu

%% See the segmentations 

for patientNum = 3  %[1 2 3 4 7 8 9 11]
    patientFolder = fullfile(baseDir, sprintf("P%03d/",patientNum));
    outDir_nifti = fullfile(patientFolder, "nifti");
    BrainFolder = fullfile(outDir_nifti, "BRAIN");

    if ~exist(BrainFolder, 'dir')
        mkdir(BrainFolder);
    end
    
    gzFiles = dir(fullfile(BrainFolder, "*BRAIN*.gz"));
    
    BRAINS=struct("T1W", "", "T2W", "");

    for k = 1:length(gzFiles)
        filePath = fullfile(BrainFolder, gzFiles(k).name);
        brain_unzip=gunzip(filePath);
        if contains(gzFiles(k).name, "T1")
            BRAINS.T1W=niftiread(brain_unzip{1});
        elseif contains(gzFiles(k).name, "T2")
            BRAINS.T2W=niftiread(brain_unzip{1});
        end
    end

    as({BRAINS.T1W}, 'colormap','miha_t1','windowing',[1.5 3],'select','65,:,:');
    as({BRAINS.T2W}, 'colormap','miha_t2','windowing',[0.1 0.2],'select','65,:,:');


end

%%
% P11_0=gunzip("FAIR/FAIR_pveseg.nii.gz");
% P11_1=gunzip("FAIR/FAIR_pve_0.nii.gz");
% P11_2=gunzip("FAIR/FAIR_pve_1.nii.gz");
% P11_3=gunzip("FAIR/FAIR_pve_2.nii.gz");
% P11_4=gunzip("FAIR/FAIR_mixeltype.nii.gz");
% P11_5=gunzip("FAIR/FAIR_seg.nii.gz");
% 
% % P11_4=gunzip("TestP11Seg_pve_3.nii.gz");
% 
% A = double(niftiread(P11_0{1}));
% B = double(niftiread(P11_1{1}));
% C = double(niftiread(P11_2{1}));
% D = double(niftiread(P11_3{1}));
% E = double(niftiread(P11_4{1}));
% F = double(niftiread(P11_5{1}));
% 
% as({A B C D E F})

path="/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/experiments/pablo/Recons/P003/nifti/BRAIN/";
T1BET=gunzip(path+"P3correctedT1_BRAIN.nii.gz");
T2BET=gunzip(path+"P3correctedT2_BRAIN.nii.gz");

nT1BET=niftiread(T1BET{1});
nT2BET=niftiread(T2BET{1});
nWT1BET=niftiread(path+"WeightedP3correctedT1_BRAIN.nii");
nWT2BET=niftiread(path+"WeightedP3correctedT2_BRAIN.nii");

as({1./nT1BET nWT1BET}, 'colormap','miha_t1','windowing',[1.5 3],'select','65,:,:');
as({1./nT2BET nWT2BET}, 'colormap','miha_t2','windowing',[0.1 0.2],'select','65,:,:');


