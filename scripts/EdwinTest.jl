    using RetrospectiveMotionCorrectionMRI, LinearAlgebra, PythonPlot
    using ImagePhantoms
    using Plots
    using MIRTjim
    using ImageGeoms
    using Unitful
    using FFTW


    path2data = "/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/studies/angiography/prototypes/MRSTAT_MRA_001/goal_workspace_export/20250311_161607_MRSTAT_angio3D/mrstatSense_recon_large5fista_75.mat"
    basepath = "/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/studies/angiography/prototypes/MRSTAT_MRA_001/MOCO/edwin/"
    using MAT, Statistics
    tst = MAT.matread(path2data);
    tst2 = MAT.matread("/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/studies/angiography/prototypes/MRSTAT_MRA_001/MOCO/edwin/inputReference.mat");
    crop_vec = collect(1:448);
    crop_vec_read = collect(1:224);

    local string_out = "";

    for iter_kspace = 3
    local string_out = "correctedkspace" * string(iter_kspace) * "_";
    kspace_motion = tst["kspace_images"][crop_vec_read,crop_vec,:,iter_kspace]./1000;
    # kspace_nomotion = dropdims(sum(tst["kspace_images"][crop_vec_read,crop_vec,:,[1,4:5]],dims=4)./2,dims =4)./1000;
    kspace_motion .= kspace_motion.*tst["intensity_cor"][crop_vec_read,crop_vec,:,:];;
    kspace_nomotion = tst2["tst_ref"][crop_vec_read,crop_vec,:].*tst["intensity_cor"][crop_vec_read,crop_vec,:];;
    kspace_nomotion .= kspace_nomotion./1000;
    @info "Edwin: " size(kspace_motion) 
    @info "Edwin: " size(kspace_nomotion)
    
    # end
    # Spatial geometry
    fov = (1, 1, 1)
    n = (64,64, 64)
    o = (0f0, 0f0, 0f0)
    X = spatial_geometry(fov, n; origin=o)
    @info "hallo"
    # k-space trajectory (Cartesian dense sampling)
    phase_encoding = (2,3)
    K = kspace_sampling(X, phase_encoding)
    nt, nk = size(K)

    # Fourier operator
    F = nfft_linop(X, K)

    # Setting image ground-truth (= not motion corrupted)
    # ground_truth = zeros(ComplexF32, n)
    # ground_truth[33-10:33+10, 33-10:33+10, 33-10:33+10] .= 1

    # Setting simple rigid motion parameters
    nt, _ = size(K)
    θ_true = zeros(Float32, nt, 6)
    # θ_true[div(nt,2)+51:end,:] .= reshape([0.0f0, 0.0f0, 0.0f0, Float32(pi)/180*10, 0f0, 0f0], 1, 6)
    global ground_truth = kspace_nomotion;

    u = fov#(1, 1, 1)   # Create the FOV in 3D
    fovs = n#(64, 64, 64)        # Create the 3D space dimensions
    params = ellipsoid_parameters( ; fovs, u)
    ob = ellipsoid(params); # Vector of Ellipsoid objects

    dims = n #(64,64,128)
    ig = ImageGeom( ; dims, deltas = fovs ./ dims )
    global ground_truth2=ComplexF32.(phantom(axes(ig)..., ob, 2))
    @info "Pablo: " size(ground_truth2) 
end
