using RetrospectiveMotionCorrectionMRI, LinearAlgebra, PythonPlot
import PythonPlot as pp
using MAT, Statistics

#TODO
# Cambiar numbers para usar un diccionario donde guardar el numero del escaneo, cual es la imagen movida y los parametros de correcion que se quieren utilizar
# Estaria bien revisar si se podria paralelizar algo y hacerlo mas rapido

function main()
    
    # Data load
    # path2data = "/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/studies/angiography/prototypes/MRSTAT_MRA_"/"goal_workspace_export/"202"50311_161607_MRSTAT_angio3D/"mrstatSense_recon_large5fista_75".m"at""
    # path2ref = "/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/studies/angiography/prototypes/MRSTAT_MRA_001/MOCO/edwin/inputReference.mat"
    
    # New routes
    # path2data ="/nfs/rtfs03/storage/home/pdomingu/scans/MRSTAT_MRA_001/mrstatSense_recon_large5fista_75.mat"
    # path2ref = "/nfs/rtfs03/storage/home/pdomingu/scans/MRSTAT_MRA_001/inputReference.mat"
    # basepath = "/nfs/rtfs03/storage/home/pdomingu/scans/MRSTAT_MRA_001/corrected/"

    

    base = "/nfs/rtfs03/storage/home/pdomingu/scans/"
    # 001, 002, 003, 004, 007, 008, 011 --> 2
    # 006 --> 2 y 3
    # 009 --> muy movidas 2 y 3, corrijo 2 que esta mejor que 3
    # 010 --> Burrada de movidas 1, 2 y 3, pero inusables 
    # 012 --> Terremoto en 1, 2 y 3, creo que la menos movida es la 3
    # Es mejor hacer un diccionario con los nombres de los directiorios
    
    # number=["001", "002", "003", "004", "006", "007", "008", "009", "010", "011", "012"]
    number=["001", "002", "003", "004", "006", "006", "007", "008", "009", "010", "011", "012"]
    
    # moved_image=[2,2,2,2,3,2,2,2,1,2,3] # Selec the moved image to be corrected
    moved_image=[2,2,2,2,2,3,2,2,2,1,2,3]

    voxel_size = 0.001f0   # 1 mm

    for (idmoved, num) in enumerate(number)
        matlabId=1  # To add an identificator to the matlab variable name

        folder="MRSTAT_MRA_$num"
        path2data = joinpath(base, folder, "normalized_mrstatSense_recon_large5fista_75.mat")
        path2ref  = joinpath(base, folder, "normalized_inputReference.mat")
        basepath  = joinpath(base, folder, "corrected/")

        MoionCorrupted = MAT.matread(path2data)
        ref = MAT.matread(path2ref)

        @info "-------------------------------------"
        @info "Archive $num: "
        @info "-------------------------------------"

        # ROI
        # For each volumen in the k-space crops the data  and normalices it, for   
        # the corrupted with movement and for the reference
        crop_vec_read = collect(1:size(MoionCorrupted["kspace_images"],1));
        crop_vec = collect(1:size(MoionCorrupted["kspace_images"],2));
        
        string_out = ""
        
        # Selects one of the 5 images from the MR-STAT image
        # Migth be needed to be changed, because we want here to get the moved MR
        idx_moved = moved_image[idmoved]

        MtnCorruptedImage = MoionCorrupted["kspace_images"][crop_vec_read,crop_vec,:,idx_moved];
        MtnCorruptedImage .= MtnCorruptedImage.*MoionCorrupted["intensity_cor"][crop_vec_read,crop_vec,:,:]

        referenceImage = ref["motionless_ref"][crop_vec_read,crop_vec,:]
        referenceImage .= referenceImage.*MoionCorrupted["intensity_cor"][crop_vec_read,crop_vec,:]
        referenceImage .= referenceImage;
        
        @info "motion size: " size(MtnCorruptedImage) 
        @info "no motion size: " size(referenceImage)
        
        # ----------------------------------------------------
        # Spatial geometry
        # ----------------------------------------------------
        n = size(MtnCorruptedImage)
        fov = (n[1]*voxel_size, n[2]*voxel_size, n[3]*voxel_size)
        o = (0f0, 0f0, 0f0)
        X = spatial_geometry(fov, n; origin=o)

        # ----------------------------------------------------
        # k-space trajectory
        # ----------------------------------------------------
        phase_encoding = (2,3)
        K = kspace_sampling(X, phase_encoding)
        nt, _ = size(K)

        # ----------------------------------------------------
        # Fourier operator
        # ----------------------------------------------------
        F = nfft_linop(X, K)

        # ----------------------------------------------------
        # Set the reference as GT
        # ----------------------------------------------------
        θ_true = zeros(Float32, nt, 6)
        ground_truth = referenceImage; 
        
        # Motion corrupted data
        d = F(θ_true)*MtnCorruptedImage;

        L_vec =[0.08f0, 0.008f0]; #[0.8f0 0.08f0 0.008f0 0.0008f0];
        L_vec2 = [0.1f0, 1f0, 10f0]; #[0.1f0, 1f0];   

        for iter_l in L_vec
            for  iter_l2 in L_vec2
                
                @info "-------------------------------------"
                @info "Iteration: L=$iter_l & L2=$iter_l2" 
                @info "-------------------------------------"

                string_out = "correctedImage" * string(idx_moved) * "_";
                string_out = string_out * "L_" * string(iter_l) * "-L2_" * string(iter_l2)
                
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
                outputdata["im_"*string(idx_moved)*"_motion_parameters_$(num)_$matlabId"] = θ         # Movement
                outputdata["corrected_image"*string(idx_moved)*"_after_$(num)_$matlabId"] = u;    # Original image
                outputdata["corrected_image"*string(idx_moved)*"_before_$(num)"] = u_conventional;  # Corrected image
                
                @info "------------------------------------------------------------------------------"
                @info "Wrinting data in $(basepath)$(string_out)"
                @info "------------------------------------------------------------------------------"
                
                MAT.matwrite(basepath * string_out * ".mat", outputdata)
                
                # ---------------------------------------------------------------
                # Plotting. Can be commented, as is not the most usefull feat
                # ---------------------------------------------------------------
                # pp.figure()
                # pp.suptitle("MRSTAT_MRA_$num, L: $iter_l, L2: $iter_l2")
                # x, y, _ = coord(X)
                # extent = (x[1], x[end], y[1], y[end])
                # vmin = -0.1; vmax = 0.1
            
                # pp.subplot(1,3,1)
                # pp.imshow(abs.(u_conventional[:, end:-1:1, 120])';
                #         vmin=vmin,
                #         vmax=vmax, 
                #         extent=extent)
                # pp.title("Conventional")
            
                # pp.subplot(1,3,2)
                # pp.imshow(abs.(u[:, end:-1:1, 120])';
                #         vmin=vmin,
                #         vmax=vmax, 
                #         extent=extent)
                # pp.title("Corrected")
            
                # pp.subplot(1,3,3)
                # pp.imshow(abs.(ground_truth[:, end:-1:1, 120])';
                #         vmin=vmin,
                #         vmax=vmax, 
                #         extent=extent)
                # pp.title("Ground-truth")
                # pp.colorbar()

                matlabId+=1
            end
            
            @info "-------------------------------------------------------------------"
            @info "Finished iteration L2 from $num"
            @info "-------------------------------------------------------------------"

        end

        @info "-------------------------------------------------------------------"
        @info "Finished iteration L from $num"
        @info "-------------------------------------------------------------------"

    end

end

main()
