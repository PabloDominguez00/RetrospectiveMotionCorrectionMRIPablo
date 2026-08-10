using RetrospectiveMotionCorrectionMRI, LinearAlgebra, PythonPlot

using Statistics
using StatsBase

import PythonPlot as pp
using MAT, Statistics

function main()
    # CODE:
    base = "/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/experiments/pablo/OscarAmsterdam"

    number=     [  "011"]#, "012", "012", "013", "013", "013", "014", "014", "014"]
    moved_image=[     2 ]#,    2 ,    4 ,    2 ,    3 ,    4 ,    2 ,    3 ,    4 ]
    
    voxel_size = 0.001f0   # 1 mm

    for (num, idMoved) in zip(number, moved_image)

        paramsId=1  # To add an identificator to the matlab variable name

        folder="P$num"
        referenceFilename = ("reference" * folder * ".mat")
        dataFileName = ("denoisedSenImg" * folder * ".mat")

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

# # Normalize the reference to the intensity of the corrupted in order 
# # to make them the same intensity and correct them from there.
# epsVal = 1f-8
# origMag = abs.(MtnCorruptedImage)

# origP1  = percentile(vec(origMag), 1)
# origP99 = percentile(vec(origMag), 99)

# refMag   = abs.(referenceImage)
# refPhase = angle.(referenceImage)

# refP1  = percentile(vec(refMag), 1)
# refP99 = percentile(vec(refMag), 99)

# refMagNorm = (refMag .- refP1) ./ (refP99 - refP1 + epsVal)

# refMagNorm = clamp.(refMagNorm, 0f0, 1f0)

# refMagAdapted = refMagNorm .* (origP99 - origP1) .+ origP1

# referenceImage = refMagAdapted .* exp.(1im .* refPhase)

# referenceImage = ComplexF32.(referenceImage)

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

        # CHANGED
        # sample_vec_tst = Int[]
        # for kz = 1:3:(Nz-2)
        #     for ky in 1:Ny
        #         idx1=ky+(kz-1)*Ny
        #         idx2=ky+(kz*Ny)
        #         idx3=ky+(kz+1)*Ny
        #         push!(sample_vec_tst,
        #               idx1,
        #               idx2,
        #               idx3)
        #     end
        # end

        # K = kspace_sampling(X,
        #                     phase_encoding,
        #                     phase_encode_sampling=vec(sample_vec_tst),
        #                     readout_sampling=vec(1:Nx))
        
        nt, _ = size(K)

        # CHANGED
        # t_real = zeros(Float32, nt);
        # outer_loop = 1;
        # num_kz_blocks = length(1:3:(Nz-2))
        # for iter_kz = 1:num_kz_blocks
        #     for iter_ky in 1:Ny
        #         range_min=1+3*(outer_loop-1)
        #         range_max=3*outer_loop

        #         t_real[range_min:range_max] .= outer_loop

        #         outer_loop += 1
        #     end
        # end

        F = nfft_linop(X, K)

        θ_true = zeros(Float32, nt, 6)
        ground_truth = referenceImage; 
        
        F2=F(θ_true)
        d = F(θ_true)*MtnCorruptedImage;

        L_vec  = [ 0.01f0]
        L2_vec = [  0.8f0] 

        for (iter_l, iter_l2) in zip(L_vec, L2_vec)
                
                @info "-------------------------------------"
                @info "Slice: $idMoved Iteration $paramsId: L=$iter_l & L2=$iter_l2" 
                @info "-------------------------------------"

                string_out= "TEST"
                # string_out = "correctedImage" * string(idMoved) * "_";
                # string_out = string_out * "L_" * string(iter_l) * "-L2_" * string(iter_l2)
                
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
                    niter=3,    # Tweek
                    niter_estimate_Lipschitz=3,
                    verbose=true,
                    fun_history=true
                )

                ti = Float32.(range(1, nt; length=16))  # Tweek
                t  = Float32.(1:nt) #CHANGED

                Ip = interpolation1d_motionpars_linop(ti, t)
                D  = derivative1d_motionpars_linop(ti, 2; pars=(true,true,true,true,true,true)) / 4f0

                opt_parest = parameter_estimation_options(
                    niter=3,    # Tweek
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

                options = motion_correction_options( # Testing the downscaling and upscaling
                    image_reconstruction_options=opt_imrecon,
                    parameter_estimation_options=opt_parest,
                    niter=4,   #Tweek
                    verbose=true,
                    fun_history=true
                )

                u_conventional = F' * d

                θ0 = zeros(Float32, length(ti), 6)  # Initial guess for motion parameters (zero motion)
                u0 = zeros(ComplexF32, n)           # Initial image estimate

                u, θ = motion_corrected_reconstruction(F, d, u0, θ0, options)   # Run alternating reconstruction (joint image + motion estimation)
                θ = reshape(Ip*vec(θ), length(t), 6)    # Interpolate estimated motion parameters to full temporal resolution
                # Save this theta to load it in matlab like in Edwins chat something like f2=F(θ)

                # Created dictionary and store results
                outputdata = Dict();
                outputdata["im_"*string(idMoved)*"_motion_parameters_params_$(paramsId)"] = θ         # Movement
                outputdata["corrected_image"*string(idMoved)*"_after_params_$(paramsId)"] = u;    # Original image
                outputdata["corrected_image"*string(idMoved)*"_before"] = u_conventional;  # Corrected image
                
                MAT.matwrite(basepath * string_out * ".mat", outputdata)
                
                
                
                @info "-------------------------------------------------------------------"
                @info "Finished iteration $paramsId with: L2: $iter_l2 from $idMoved"
                @info "-------------------------------------------------------------------"
            # end
    
            @info "-------------------------------------------------------------------"
            @info "Finished iteration $paramsId with: L: $iter_l from $idMoved"
            @info "-------------------------------------------------------------------"
            
            paramsId+=1
        end
    end
end

main()
