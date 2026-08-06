using RetrospectiveMotionCorrectionMRI, LinearAlgebra, PythonPlot
import PythonPlot as pp
# using ImagePhantoms, Plots, MIRTjim, ImageGeoms, FFTW
using MAT, Statistics

function main()
    
    # Data load
    # path2data = "/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/studies/angiography/prototypes/MRSTAT_MRA_"/"goal_workspace_export/"202"50311_161607_MRSTAT_angio3D/"mrstatSense_recon_large5fista_75".m"at""
    # path2ref = "/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/studies/angiography/prototypes/MRSTAT_MRA_001/MOCO/edwin/inputReference.mat"
    
    # New routes
    # path2data ="/nfs/rtfs03/storage/home/pdomingu/scans/MRSTAT_MRA_001/mrstatSense_recon_large5fista_75.mat"
    # path2ref = "/nfs/rtfs03/storage/home/pdomingu/scans/MRSTAT_MRA_001/inputReference.mat"
    # basepath = "/nfs/rtfs03/storage/home/pdomingu/scans/MRSTAT_MRA_001/corrected/"

    # number = ["001", "002", "003", "004", "005", "006", "007", "008", "009", "010", "011", "012"]
    number=["002", "003", "004", "006", "007"]
    base = "/nfs/rtfs03/storage/home/pdomingu/scans/"
    moved_image=[3,2,2,3,1,3,5,1,2,3,4]

    for num in number
        matlabId=1  # To add an identificator to the matlab variable name

        folder="MRSTAT_MRA_$num"
        path2data = joinpath(base, folder, "mrstatSense_recon_large5fista_75.mat")
        path2ref  = joinpath(base, folder, "inputReference.mat")
        basepath  = joinpath(base, folder, "corrected/")

        tst = MAT.matread(path2data)
        ref = MAT.matread(path2ref)

        @info "Archive $num: "
        # ROI
        # For each volumen in the k-space crops the data  and normalices it, for   
        # the corrupted with movement and for the reference
        # crop_vec = collect(113:336);     # Columnas
        # crop_vec_read = collect(80:224); # Filas
        crop_vec = collect(1:448);
        crop_vec_read = collect(1:224);
        
        string_out = ""

        @info "Data loaded"
        
        # Selects one of the 5 images from the MR-STAT image
        # Migth be needed to be changed, because we want here to get the moved MR
        iter_kspace = 3 

        kspace_motion = tst["kspace_images"][crop_vec_read,crop_vec,:,iter_kspace]./1000;
        kspace_motion .= kspace_motion.*tst["intensity_cor"][crop_vec_read,crop_vec,:,:]

        # "tst_ref can change name dependign on the save in matlab. I whink i will use motionless_ref
        kspace_nomotion = ref["tst_ref"][crop_vec_read,crop_vec,:]
        kspace_nomotion .= kspace_nomotion.*tst["intensity_cor"][crop_vec_read,crop_vec,:]
        kspace_nomotion .= kspace_nomotion./1000;
        
        @info "motion size: " size(kspace_motion) 
        @info "no motion size: " size(kspace_nomotion)
        
        # ----------------------------------------------------
        # Spatial geometry
        # ----------------------------------------------------
        fov = (0.224f0, 0.448f0, 0.240f0)
        # Sices has to be changed so it adapts to the dimensions of each image
        # something like size()
        n = (224,448, 240)
        o = (0f0, 0f0, 0f0)
        X = spatial_geometry(fov, n; origin=o)
        @info "Geometry created"

        # ----------------------------------------------------
        # k-space trajectory
        # ----------------------------------------------------
        phase_encoding = (2,3)
        K = kspace_sampling(X, phase_encoding)
        nt, _ = size(K)
        @info "Created K-space"

        # ----------------------------------------------------
        # Fourier operator
        # ----------------------------------------------------
        F = nfft_linop(X, K)

        # ----------------------------------------------------
        # Set the reference as GT
        # ----------------------------------------------------
        θ_true = zeros(Float32, nt, 6)
        ground_truth = kspace_nomotion;
        @info "GT Setted"    
        
        # Motion corrupted data
        d = F(θ_true)*kspace_motion;

        iter_kspace = 3 

        # struct_vec = [1]
        L_vec = [0.008f0, 0.08f0, 0.8f0]; #[0.8f0 0.08f0 0.008f0 0.0008f0];
        L_vec2 = [1f0, 100f0, 10000f0];
        
        # iter_struct = 1 

        @info "Starting calculations loop"
        for iter_l in L_vec
            for  iter_l2 in L_vec2
                
                @info "Iteration: L=$iter_l & L2=$iter_l2" 

                string_out = "correctedkspace" * string(iter_kspace) * "_";
                string_out = string_out * "-L_" * string(iter_l) * "-L2_" * string(iter_l2)
                
                # ----------------------------------------------------
                # Image reconstruction options
                # ----------------------------------------------------
                h = spacing(X); 
                L = 4f0*sum(1 ./h.^2) # Tweek
                opt_inner = FISTA_options(L; Nesterov=true, niter=10) 

                # L2 controls the value of η
# Lower values make the regularization more edge-aware
# Higher values reduce edge selectivity,
# resulting in a smoother and blurrier image
                η = iter_l2*(1f-2*structural_mean(ground_truth))   # Tweek. 
                @info "eta: " * string(η)
                P = structural_weight(ground_truth; η=η) # reference guide

                
                g = gradient_norm(2,1,size(ground_truth), h; complex=true, weight=P, options=opt_inner)
                # Reconstructed image has to have a lower variation than ε 
                # (Total Variation constraint)
                # The lower the value, the smoother the image
                # The higher the value, more detailled, but more noise
                ε = iter_l * g(ground_truth) # Tweek
                @info "epsilon: " * string(ε) 
                
                opt_imrecon = image_reconstruction_options(
                    prox=indicator(g ≤ ε),
                    Nesterov=true,
                    niter=5,    # Tweek
                    niter_estimate_Lipschitz=3,
                    verbose=true,
                    fun_history=true
                )

                # ----------------------------------------------------
                # Motion parameter estimation
                # ----------------------------------------------------
                ti = Float32.(range(1, nt; length=16))  # Tweek
                t  = Float32.(1:nt)
                Ip = interpolation1d_motionpars_linop(ti, t)
                D  = derivative1d_motionpars_linop(t, 2; pars=(true,true,true,true,true,true)) / 4f0

                opt_parest = parameter_estimation_options(
                    niter=5,    # Tweek
                    steplength=1f0,
                    λ=0f0,
                    scaling_diagonal=1f-3,
                    scaling_mean=1f-4,
                    scaling_id=0f0,
                    reg_matrix=D,
                    interp_matrix=Ip,
                    verbose=true,
                    fun_history=true
                )

                options = motion_correction_options(
                    image_reconstruction_options=opt_imrecon,
                    parameter_estimation_options=opt_parest,
                    niter=4,   #Tweek
                    verbose=true,
                    fun_history=true
                )

                # ----------------------------------------------------
                # Conventional reconstruction (no motion correction)
                # ----------------------------------------------------
                u_conventional = F' * d
                
                # ----------------------------------------------------
                # Motion corrected reconstruction
                # ----------------------------------------------------
                θ0 = zeros(Float32, length(ti), 6)  # Initial guess for motion parameters (zero motion)
                u0 = zeros(ComplexF32, n)           # Initial image estimate

                u, θ = motion_corrected_reconstruction(F, d, u0, θ0, options)   # Run alternating reconstruction (joint image + motion estimation)
                θ = reshape(Ip*vec(θ), length(t), 6)    # Interpolate estimated motion parameters to full temporal resolution
                
                # Created dictionary and store results
                outputdata = Dict();
                outputdata["$(num)-motion_parameters-$matlabId"] = θ         # Movement
                outputdata["$(num)-corrected_image_after-$matlabId"] = u;    # Original image
                outputdata["$(num)-corrected_image_before"] = u_conventional;  # Corrected image

                MAT.matwrite(basepath * string_out * ".mat", outputdata)
                
                # ---------------------------------------------------------------
                # Plotting. Can be commented, as is not the most usefull feat
                # ---------------------------------------------------------------

                pp.figure()
                pp.suptitle("MRSTAT_MRA_$num, L: $iter_l, L2: $iter_l2")
                x, y, _ = coord(X)
                extent = (x[1], x[end], y[1], y[end])
                vmin = -0.1; vmax = 0.1
            
                pp.subplot(1,3,1)
                pp.imshow(abs.(u_conventional[:, end:-1:1, 120])';
                        vmin=vmin,
                        vmax=vmax, 
                        extent=extent)
                pp.title("Conventional")
            
                pp.subplot(1,3,2)
                pp.imshow(abs.(u[:, end:-1:1, 120])';
                        vmin=vmin,
                        vmax=vmax, 
                        extent=extent)
                pp.title("Corrected")
            
                pp.subplot(1,3,3)
                pp.imshow(abs.(ground_truth[:, end:-1:1, 120])';
                        vmin=vmin,
                        vmax=vmax, 
                        extent=extent)
                pp.title("Ground-truth")
                pp.colorbar()

                matlabId+=1
            end

        end

    end

end

main()
