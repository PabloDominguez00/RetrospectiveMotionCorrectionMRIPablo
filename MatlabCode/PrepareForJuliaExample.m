%% REMEMBER PATIENTS 1 & 6 HAVE DIFERENT SIZES AND THAT SOMEWHERE IN THE CODE THE SIZES ARE HARD CODED SO WE CANNOT LOAD IT DINAMICALLY
% SAME PROBLEM FOR OTHER SCRIPTS
clear; clc; close all force
yourname = 'pdomingu'; % fill in your short username
addpath(genpath(['/smb/user/' yourname '´/DS-Data/Radiotherapie/Research/User/everste5/localMATLAB/Bart/bart4matlab_local']))
addpath(genpath(['/smb/user/' yourname '/DS-Data/Radiotherapie/Research/Project/MRSTAT/tools/ReconCodeMATLAB/']))

patientList = [1 2 3 4 6 7 8 9 10 11];
for patient = patientList
    % patient2use = '002'; % patient number to use

    patient2use = sprintf('%03d', patient);

    % paths to the data basefolderData = folder containing motion corrected
    % data
    basefolderData = ['/smb/user/' yourname '/DS-Data/Radiotherapie/Research/Project/MRSTAT/experiments/pablo/motionAngio/MRSTAT_MRA_' patient2use '/goal_workspace_export/'];


    % paths to the data basePatientFolder = folder containing original
    % patientdata
    basePatientFolder = ['/smb/user/' yourname '/DS-Data/Radiotherapie/Research/Project/MRSTAT/studies/angiography/prototypes/MRSTAT_MRA_' patient2use '/goal_workspace_export/'];

    % path to a text file describing the flip-angles that were used during the
    % MR-STAT scan
    path2RF  = ['/smb/user/' yourname '/DS-Data/Radiotherapie/Research/Project/MRSTAT/rf_trains/TempoRT/rf_phase_list192.txt'];

    % get subfolders
    directoriesWithData = dir(basefolderData); directoriesWithData(~contains({directoriesWithData(:).name},'_')) = [];
    directoriesWithData_corrected = dir(basePatientFolder); directoriesWithData(~contains({directoriesWithData(:).name},'_')) = [];

    % names of the subfolders in goal_workspace_export folder (scan names)
    target_mrstatname = 'MRSTAT_ang';
    target_refscanname = 'referenceScan';
    target_b1name = 'B1_';

    % this path/variable can be used if you want to save the .mat files
    % somewhere else than a subfolder of baseFolderData
    local_bool = false;
    local_path = '/local_scratch/tmp/tmp_bart_edwin/';
    julia_id_extra = '/Data2Julia'; %here you can add another statement you want to include

    % get datapaths to different datatypes
    [datapath_mrstat,datapath_refscan,datapath_b1] = GetDataPathsMRSTAT_pablo(directoriesWithData_corrected,directoriesWithData,target_mrstatname,target_refscanname,target_b1name);
    kspace2rec = 1:5; %used in another script, but don't remove


    %% set target scans for recon
    % sensedatapath = "/nfs/rtfs03/storage/home/pdomingu/scans/MRSTAT_MRA_" + patient2use + "/mrstatSense_recon_large5fista_75.mat"; %"/corrected_mrstatSense_5_" + patient2use + ".mat";
    % sense=load(sensedatapath);
    % target_mrstat_size = [size(sense.kspace_images,1) size(sense.kspace_images,2) size(sense.kspace_images,3)];
    target_mrstat_size = [224 224 240];
    id_refscan = 1;         % in case there are multiple scans we can use this to loop through the data
    id_b1 = 1;              % in case there are multiple scans we can use this to loop through the data

    for id_mrstat  = [1] % in case there are multiple scans we can use this to loop through the data

        %%  create output folders
        juliapath = GenerateJuliaOutputPaths(basefolderData,datapath_mrstat(id_mrstat),julia_id_extra,local_bool,local_path);
        %% stuff to do
        steps2do.convert2julia = 1;
        %% the function that is called here will do the conversion to a .mat file that can be read using the MRSTAT-recon in Julia
        if    steps2do.convert2julia

            %sensedatapath @PABLO --> this should point towards the MR-STAT
            %input data with motion corrected
            sensedatapath = "/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/experiments/pablo/Scans/MRSTAT_MRA_" + patient2use + "/corrected_mrstatSense_5_" + patient2use + ".mat";
            % sensedatapath = strrep(datapath_mrstat(id_mrstat).out,'.mat',[num2str(length(kspace2rec)) 'fista_75.mat']);

            GenerateInputJuliaRecon(sensedatapath,datapath_b1(id_b1).interpolated,datapath_mrstat(id_mrstat).workspace,path2RF,juliapath,1:target_mrstat_size(3),target_mrstat_size)
            findslash = strfind(juliapath,'/');
        end

    end

end

%% My attempt

% clear; clc; close all force
%
% addpath(genpath('/smb/user/pdomingu/DS-Data/Radiotherapie/Research/User/everste5/localMATLAB/Bart/bart4matlab_local'));
% addpath(genpath('/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/tools/ReconCodeMATLAB/'));
%
% yourname = 'pdomingu'; % fill in your short username
% patient2use = '003'; % patient number to use
%
% % paths to the data basefolderData = folder containing motion corrected
% % data
% basefolderData = ['/smb/user/' yourname '/DS-Data/Radiotherapie/Research/Project/MRSTAT/experiments/pablo/Scans/MRSTAT_MRA_' patient2use '/'];
%
% % paths to the data basePatientFolder = folder containing original
% % patientdata
% basePatientFolder = ['/smb/user/' yourname '/DS-Data/Radiotherapie/Research/Project/MRSTAT/studies/angiography/prototypes/MRSTAT_MRA_' patient2use '/goal_workspace_export/'];
%
% % path to a text file describing the flip-angles that were used during the
% % MR-STAT scan
% path2RF  = ['/smb/user/' yourname '/DS-Data/Radiotherapie/Research/Project/MRSTAT/rf_trains/TempoRT/rf_phase_list192.txt'];
%
% % get subfolders
% directoriesWithData = dir(basePatientFolder);
% directoriesWithData(~contains({directoriesWithData(:).name},'_')) = [];
%
% directoriesWithData_corrected = dir(basefolderData);
% directoriesWithData(~contains({directoriesWithData(:).name},'_')) = [];
%
% % names of the subfolders in goal_workspace_export folder (scan names)
% target_mrstatname = 'MRSTAT_ang';
% target_refscanname = 'referenceScan';
% target_b1name = 'B1_';
%
% % this path/variable can be used if you want to save the .mat files
% % somewhere else than a subfolder of baseFolderData
% local_bool = false;
% local_path = '/local_scratch/tmp/tmp_bart_edwin/'
% julia_id_extra = '/tst_folder'; %here you can add another statement you want to include
%
% % get datapaths to different datatypes
% [datapath_mrstat,datapath_refscan,datapath_b1] = GetDataPathsMRSTAT_pablo(directoriesWithData,directoriesWithData_corrected,target_mrstatname,target_refscanname,target_b1name);
% kspace2rec = 1:5; %used in another script, but don't remove
%
%
% %% set target scans for recon
% % sensedatapath = "/nfs/rtfs03/storage/home/pdomingu/scans/MRSTAT_MRA_" + patient2use + "/mrstatSense_recon_large5fista_75.mat"; %"/corrected_mrstatSense_5_" + patient2use + ".mat";
% % sense=load(sensedatapath);
% % target_mrstat_size = [size(sense.kspace_images,1) size(sense.kspace_images,2) size(sense.kspace_images,3)];
% target_mrstat_size = [224 224 240];
% id_refscan = 1;         % in case there are multiple scans we can use this to loop through the data
% id_b1 = 1;              % in case there are multiple scans we can use this to loop through the data
%
% for id_mrstat  = [1] % in case there are multiple scans we can use this to loop through the data
%
%     %%  create output folders
%     % This is the destination folder:
%     juliapath = GenerateJuliaOutputPaths(basefolderData,datapath_mrstat(id_mrstat),julia_id_extra,local_bool,local_path);
%     %% stuff to do
%     steps2do.convert2julia = 1;
%     %% the function that is called here will do the conversion to a .mat file that can be read using the MRSTAT-recon in Julia
%     if    steps2do.convert2julia
%
%         %sensedatapath @PABLO --> this should point towards the MR-STAT
%         %input data with motion corrected applied
%
%         % Local at pdomingu user
%         % sensedatapath = "/nfs/rtfs03/storage/home/pdomingu/scans/MRSTAT_MRA_" + patient2use + "/corrected_mrstatSense_5_" + patient2use + ".mat";
%
%         % New in MRSTAT/experiments/pablo
%         sensedatapath = "/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/experiments/pablo/Scans/MRSTAT_MRA_" + patient2use + "/corrected_mrstatSense_5_" + patient2use + ".mat";
%
%         GenerateInputJuliaRecon(sensedatapath,datapath_b1(id_b1).interpolated,datapath_mrstat(id_mrstat).workspace,path2RF,juliapath,1:target_mrstat_size(3),target_mrstat_size)
%         findslash = strfind(juliapath,'/');
%     end
%
% end