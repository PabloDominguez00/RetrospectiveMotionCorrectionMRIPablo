using RetrospectiveMotionCorrectionMRI, LinearAlgebra, PythonPlot

using Statistics
using StatsBase

import PythonPlot as pp
using MAT, Statistics

function main()
    # CODE:
    base = "/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/experiments/pablo/scans"

    number=     ["001", "001", "002", "002", "003", "003", "004", "004", "006", "006", "007", "007", "008", "008", "009", "009", "010", "010", "011", "011"]
    moved_image=[   2 ,    3 ,    2 ,    3 ,    2 ,    3 ,    2 ,    3 ,    2 ,    3 ,    2 ,    3 ,    2 ,    3 ,    2 ,    3 ,    2 ,    3 ,    2 ,    3 ]
    
    voxel_size = 0.001f0   # 1 mm

    for (num, idMoved) in zip(number, moved_image)

        paramsId=1  # To add an identificator to the matlab variable name

        folder="MRSTAT_MRA_$num"
        referenceFilename = ("inputReference.mat")
        dataFileName = ("mrstatSense_recon_large5fista_75.mat")

        path2data = joinpath(base, folder,  dataFileName)
        basepath  = joinpath(base, folder, "corrected/")

        path2ref  = joinpath(base, folder, referenceFilename)
        
        MotionCorrupted = MAT.matread(path2data)

        ref = MAT.matread(path2ref)

        @info "-------------------------------------"
        @info "Patient: $(num) Kspace $(idMoved):"
        @info "-------------------------------------"

        crop_vec_read = collect(1:size(MotionCorrupted["kspace_images"],1));
        crop_vec = collect(1:size(MotionCorrupted["kspace_images"],2));
        
        string_out = ""

        MtnCorruptedImage = MotionCorrupted["kspace_images"][crop_vec_read,crop_vec,:,idMoved];

        referenceImage = ref["motionless_ref"][crop_vec_read,crop_vec,:]

        @info "motion size: " size(MtnCorruptedImage) 
        @info "no motion size: " size(referenceImage)
        
        n = size(MtnCorruptedImage)
        Nx=n[1]
        Ny=n[2]
        Nz=n[3]

        fov = (Nx*voxel_size, Ny*voxel_size, Nz*voxel_size)
        o = (0f0, 0f0, 0f0)
        X = spatial_geometry(fov, n; origin=o)

        phase_encoding = (2,3)
        K = kspace_sampling(X, phase_encoding)
        nt, _ = size(K)
        F = nfft_linop(X, K)

        θ_true = zeros(Float32, nt, 6)
        ground_truth = referenceImage; 
        
        d = F(θ_true)*MtnCorruptedImage;
        
        L_vec  = [  1.0f0]
        L2_vec = [  0.8f0] 

        reconstructionLoopIter= [3, 3, 4]
        lambda = 1e12
        nMovements = 128
        
        for (iter_l, iter_l2) in zip(L_vec, L2_vec)
            
            @info "-------------------------------------"
            @info "Slice: $(idMoved), L=$iter_l & L2=$iter_l2" 
            @info "-------------------------------------"
            
            ti = Float32.(range(1, nt; length=nMovements))  # Tweek
            t  = Float32.(1:nt)
        
            string_out = "correctedImage" * string(idMoved);
            string_out = string_out * "L_" * string(iter_l) * "-L2_" * string(iter_l2) * "_ti_" * string(nMovements)
            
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
                niter=reconstructionLoopIter[1],    # Tweek
                niter_estimate_Lipschitz=3,
                verbose=true,
                fun_history=true
            )

            Ip = interpolation1d_motionpars_linop(ti, t)
            D  = derivative1d_motionpars_linop(ti, 2; pars=(true,true,true,true,true,true)) / 4f0
            # changed ti to t

            opt_parest = parameter_estimation_options(
                niter=reconstructionLoopIter[2],    # Tweek
                steplength=1f0,
                λ=1.0f0 * lambda,
                scaling_diagonal=1f-3,
                scaling_mean=1f-4,
                scaling_id=0f0,
                reg_matrix=D,
                interp_matrix=Ip,
                verbose=true,
                fun_history=true
            )
                
            options = motion_correction_options( # Testing the downscaling and upscaling
            image_reconstruction_options=opt_imrecon,
            parameter_estimation_options=opt_parest,
            niter=reconstructionLoopIter[3],   #Tweek
            verbose=true,
            fun_history=true
            )
            
            u_conventional = F' * d
            
            θ0 = zeros(Float32, length(ti), 6)  # Initial guess for motion parameters (zero motion)
            u0 = zeros(ComplexF32, n)           # Initial image estimate
                
            # println("size(D) = ", size(D))
                
            # println("length(vec(θ0)) = ", length(vec(θ0)))

            # println("size(θ0) = ", size(θ0))

            u, θ = motion_corrected_reconstruction(F, d, u0, θ0, options)   # Run alternating reconstruction (joint image + motion estimation)
            θ = reshape(Ip*vec(θ), length(t), 6)    # Interpolate estimated motion parameters to full temporal resolution

            # Created dictionary and store results
            outputdata = Dict();
            outputdata["im_"*string(idMoved)*"_motion_parameters_params_ti_" * string(nMovements) * "_$(paramsId)"] = θ         # Movement
            outputdata["corrected_image"*string(idMoved)*"_after_params_ti_" * string(nMovements) * "_$(paramsId)"] = u;    # Original image
            outputdata["corrected_image"*string(idMoved)*"_before"] = u_conventional;  # Corrected image
            
            MAT.matwrite(basepath * string_out * ".mat", outputdata)
            
            @info "-------------------------------------------------------------------"
            @info "Finished Kspace $idMoved with: L2: $iter_l2"
            @info "Finished Kspace $idMoved with: L: $iter_l"
            @info "-------------------------------------------------------------------"
            
            paramsId+=1
        end
    end
end

main()
