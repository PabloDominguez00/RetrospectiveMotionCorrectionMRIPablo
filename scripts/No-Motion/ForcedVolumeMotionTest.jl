using RetrospectiveMotionCorrectionMRI, LinearAlgebra, PythonPlot, MAT

using RetrospectiveMotionCorrectionMRI, LinearAlgebra, PythonPlot, MAT

function main()
    # CODE:
    base = "/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/experiments/pablo/Not_Move_Test/"

    moved_image=[2]

    voxel_size = 0.001f0   # 1 mm

    dataFileName = ("mrstatSense_recon_large5fista_75.mat")
    referenceFilename = ("reference_not_moved.mat")
    string_out = ""

    path2data = joinpath(base, dataFileName)
    basepath  = joinpath(base, "BaselineChangeInXYZRot/")

    path2ref  = joinpath(base, referenceFilename)

    MotionCorrupted = MAT.matread(path2data)

    ref = MAT.matread(path2ref)

    matlabId = 1

    for  idMoved in moved_image

        @info "-------------------------------------"
        @info "Kspace $(idMoved):"
        @info "-------------------------------------"

        crop_vec_read = collect(1:size(MotionCorrupted["kspace_images"],1));
        crop_vec = collect(1:size(MotionCorrupted["kspace_images"],2));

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
        θ_forcedMove = zeros(Float32, nt, 6)
        movement  = zeros(Float32,nt)
        movement2 = zeros(Float32,nt)
        movement3 = zeros(Float32,nt)

        axisDict = Dict()
        axisDict["tX"] = 1
        axisDict["tY"] = 2
        axisDict["tZ"] = 3
        axisDict["rX"] = 4
        axisDict["rY"] = 5
        axisDict["rZ"] = 6

        # Mov 
        t0 = 1
        t1 = Int(floor(nt * 0.35))
        t2 = Int(floor(nt * 0.4))  
        t3 = Int(floor(nt * 0.45))
        t4 = Int(floor(nt * 0.5))
        t5 = Int(nt) 
        
        axis = axisDict["rZ"]
        amp = 2
        frec = 1
        sz=5

        # movement[t1:t2-1] .= range(0f0, 0.001f0*sz, length=t2-t1)
        # movement[t2:t3-1] .= 0.001f0*sz
        # movement[t3:t4-1] .= range(0.001f0*sz, 0f0, length=t4-t3)

        # # θ_forcedMove[:,axis] .= movement
        
        # movement2 = circshift(movement, Int(0.30*nt))
        # movement3 = circshift(movement, Int(-0.20*nt))
        
        # θ_forcedMove[:,1].=movement
        # θ_forcedMove[:,2].=movement2
        # θ_forcedMove[:,3].=movement3
        
        # θ_forcedMove[:,axis] .= ((1.0f0*pi)/180.0f0)*amp * cos.(range(0f0, frec*pi*1.0f0, length=nt))
        # θ_forcedMove[:,axis].=movement

        # movement .= ((1.0f0*pi)/180.0f0)*amp * cos.(range(0f0, frec*pi*1.0f0, length=nt))
        # θ_forcedMove[:,axis] .= movement

        # movement  .= ((1.0f0*pi)/180.0f0)*1.5f0 * cos.(range(0f0, frec*pi*1.0f0, length=nt)).+deg2rad(0.2)
        # movement2 .= ((1.0f0*pi)/180.0f0)*1.5f0 * cos.(range(0.0f0+(1.0f0*pi/2), frec*pi*1.0f0+(1.0f0*pi/2), length=nt)).-deg2rad(0.5)
        # movement3 .= ((1.0f0*pi)/180.0f0)*1.5f0 * cos.(range(0.0f0+(1.0f0*pi), frec*pi*1.0f0+(1.0f0*pi), length=nt)).+deg2rad(1.5)
        # θ_forcedMove[:,4].=movement
        # θ_forcedMove[:,5].=movement2
        # θ_forcedMove[:,6].=movement3

        # Respiratory-like motion (starts at zero)

        # ------------- Breathing motion -------------
        # movement  .= 0.003f0 .* sin.(range(0f0, 150f0*pi, length=nt))                  # 3 mm translation
        # movement2 .= deg2rad(1.5f0) .* sin.(range(0f0, 150f0*pi, length=nt))           # 1.5° rotation
        # movement3 .= 0f0
        
        # θ_forcedMove[:,3] .= movement     # Translation Z
        # θ_forcedMove[:,5] .= movement2    # Rotation Y


        # ------------- V2 Rotation  TEST -------------
        t0 = 1
        t1 = Int(floor(nt * 0.15))
        t2 = Int(floor(nt * 0.2))  
        t3 = Int(floor(nt * 0.25))
        t4 = Int(floor(nt * 0.3))

        t5 = Int(floor(nt * 0.45))
        t6 = Int(floor(nt * 0.5))
        t7 = Int(floor(nt * 0.55))  
        t8 = Int(floor(nt * 0.6))

        t9 = Int(floor(nt * 0.75))
        t10 = Int(floor(nt * 0.8))
        t11 = Int(floor(nt * 0.85))  
        t12 = Int(floor(nt * 0.90))

        rotY = deg2rad(2.0f0)
        rotX = deg2rad(2.0f0)
        rotZ = deg2rad(2.0f0)

        movement[t1:t2-1] .= range(0f0, rotY, length=t2-t1)
        movement[t2:t3-1] .= rotY
        movement[t3:t4-1] .= range(rotY, 0f0, length=t4-t3)

        movement2[t5:t6-1] .= range(0f0, rotX, length=t6-t5)
        movement2[t6:t7-1] .= rotX
        movement2[t7:t8-1] .= range(rotX, 0f0, length=t8-t7)

        movement3[t9:t10-1] .= range(0f0, rotZ, length=t10-t9)
        movement3[t10:t11-1] .= rotZ
        movement3[t11:t12-1] .= range(rotZ, 0f0, length=t12-t11)

        θ_forcedMove[:,4] .= movement     # Rotación X
        θ_forcedMove[:,5] .= movement2      # Rotación Y
        θ_forcedMove[:,6] .= movement3     # Rotación Z

        ground_truth = referenceImage; 
        
        d = F(θ_forcedMove) * MtnCorruptedImage
        
        L_vec  = [ 1.0f0]
        L2_vec = [0.08f0] 
        
        gridSize = 64
        paramsId=1

        for (iter_l, iter_l2) in zip(L_vec, L2_vec)
                
            @info "-------------------------------------"
            @info "Slice: $idMoved L=$iter_l & L2=$iter_l2" 
            @info "-------------------------------------"

            ti = Float32.(range(1, nt; length=gridSize))  # Tweek
            t  = Float32.(1:nt) 

            loopParams = [3, 3, 4]

            # string_out = "$(axis)_t$(sz)_iter$(loopParams[3])_ti$(gridSize)";
            # string_out = "XYZTras_iter$(loopParams[3])_ti$(gridSize)";
            # string_out = "$(axis)_amp$(amp)_frec$(frec)_iter$(loopParams[3])_ti$(gridSize)";
            string_out = "XYZRot_iter$(loopParams[3])_ti$(gridSize)_"*string(paramsId);
            # string_out = "BreathingMotion";
            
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
                niter=loopParams[1],    # Tweek
                niter_estimate_Lipschitz=3,
                verbose=true,
                fun_history=true
            )

            Ip = interpolation1d_motionpars_linop(ti, t)
            D  = derivative1d_motionpars_linop(ti, 2; pars=(true,true,true,true,true,true)) / 4f0

            opt_parest = parameter_estimation_options(
                niter=loopParams[2],    # Tweek
                steplength=1f0,
                λ=1.0f0*1e12,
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
                niter=loopParams[3],   #Tweek
                verbose=true,
                fun_history=true
            )

            u_conventional = F' * d
            

            θ0 = zeros(Float32, length(ti), 6)  # Initial guess for motion parameters (zero motion)
            u0 = zeros(ComplexF32, n)           # Initial image estimate

            u, θ = motion_corrected_reconstruction(F, d, u0, θ0, options)   # Run alternating reconstruction (joint image + motion estimation)
            θ = reshape(Ip*vec(θ), length(t), 6)    # Interpolate estimated motion parameters to full temporal resolution

            # Created dictionary and store results
            outputdata = Dict();
            outputdata["im_"*string(idMoved)*"_motion_parameters_"*string_out] = θ   # Movement
            outputdata["corrected_image"*string(idMoved)*"_after_"*string_out] = u;  # Corrected image
            outputdata["corrected_image"*string(idMoved)*"_before_"*string_out] = u_conventional;       # Original image
            outputdata["MotionGroundTruth"] = θ_forcedMove                                  # Movement groundtruth
            
            MAT.matwrite(basepath * string_out * "_L1_" *string(iter_l) * "_L2_" * string(iter_l2) * ".mat", outputdata)
            
            @info "-------------------------------------------------------------------"
            @info "Finished Kspace $idMoved with: L2: $iter_l2"
            @info "Finished Kspace $idMoved with: L: $iter_l"
            @info "-------------------------------------------------------------------"
            paramsId = paramsId + 1
        end

    end

end

main()