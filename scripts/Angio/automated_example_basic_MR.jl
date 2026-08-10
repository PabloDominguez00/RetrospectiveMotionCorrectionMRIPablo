using RetrospectiveMotionCorrectionMRI, LinearAlgebra, PythonPlot

using Logging
using LoggingExtras #For the text output

import PythonPlot as pp
using MAT, Statistics

function main()
    
    #Register output
    open("/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/experiments/pablo/Scans/output.txt", "w") do logfile

        logger = TeeLogger(
        ConsoleLogger(stderr, Logging.Info),
        SimpleLogger(logfile, Logging.Info)
    )

        with_logger(logger) do

            # CODE:

            # base = "/home/pdomingu/scans/"
            base = "/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/experiments/pablo/Scans"

            # number=     ["001", "002", "004", "004", "006", "006", "007", "007", "008", "008", "009", "009", "011",  "011"] 
            
            # moved_image=[    2,     3,     1,     3,     2,     3,     2,     3,     2,     3,     2,     3,     2,     3 ]

            # for patient 9 we have eliminated the volume 1 from the reference, to see if the contrast affects the results
            number=     [ "004", "004", "009", "009", "006", "006", "007", "007", "008", "008", "011",  "011"] 
            
            moved_image=[     1,     3,     2,     3,     2,     3,     2,     3,     2,     3,     2,     3 ]
            
            voxel_size = 0.001f0   # 1 mm

            for (idmoved, num) in enumerate(number)
                matlabId=1  # To add an identificator to the matlab variable name

                folder="MRSTAT_MRA_$num"
                path2data = joinpath(base, folder, "normalized_mrstatSense_recon_large5fista_75.mat")
                path2ref  = joinpath(base, folder, "normalized_inputReference.mat")
                basepath  = joinpath(base, folder, "corrected/")

                MotionCorrupted = MAT.matread(path2data)
                ref = MAT.matread(path2ref)

                @info "-------------------------------------"
                @info "Archive $num: "
                @info "-------------------------------------"

                crop_vec_read = collect(1:size(MotionCorrupted["norm_kspace_images"],1));
                crop_vec = collect(1:size(MotionCorrupted["norm_kspace_images"],2));
                
                string_out = ""
                
                idx_moved = moved_image[idmoved]

                MtnCorruptedImage = MotionCorrupted["norm_kspace_images"][crop_vec_read,crop_vec,:,idx_moved];
                MtnCorruptedImage .= MtnCorruptedImage.*MotionCorrupted["intensity_cor"][crop_vec_read,crop_vec,:] #CHANGED

                referenceImage = ref["motionless_ref"][crop_vec_read,crop_vec,:]
                referenceImage .= referenceImage.*MotionCorrupted["intensity_cor"][crop_vec_read,crop_vec,:]
                # referenceImage .= referenceImage; CHANGED
                
                @info "motion size: " size(MtnCorruptedImage) 
                @info "no motion size: " size(referenceImage)
                

                n = size(MtnCorruptedImage)
                fov = (n[1]*voxel_size, n[2]*voxel_size, n[3]*voxel_size)
                o = (0f0, 0f0, 0f0)
                X = spatial_geometry(fov, n; origin=o)

                phase_encoding = (2,3)

                sample_vec_tst = Int[]
                for iter_kz = 1:80

                    offset = (iter_kz - 1) * 224 * 3
                    for iter_ky in 1:224
                        push!(sample_vec_tst, iter_ky + offset,  iter_ky + 224 + offset , iter_ky + 448 + offset)
                    end
                end
                K = kspace_sampling(X, phase_encoding, phase_encode_sampling=vec(sample_vec_tst), readout_sampling=vec(1:224))
                # K = kspace_sampling(X, phase_encoding)
                # @info K
                
                nt, _ = size(K)

                # CHANGED
                t_real = zeros(Float32, nt);
                outer_loop = 1;
                for iter_kz = 1:80
                    offset = (iter_kz - 1) * 224 * 3
                    for iter_ky in 1:112
                        t_base = ones(Int, 6, 1) .* outer_loop;
                        range_min = 1 + 6*(outer_loop -1);
                        range_max = 6*outer_loop;
                        t_real[range_min:range_max] .= t_base;

                        outer_loop += 1
                    end
                end

                F = nfft_linop(X, K)

                θ_true = zeros(Float32, nt, 6)
                ground_truth = referenceImage; 
                
                d = F(θ_true)*MtnCorruptedImage; # CHANGED

                # L_vec  = [0.8f0, 0.008f0];
                # L2_vec = [0.1f0, 1f0];


                # L_vec  = [0.001f0, 5.0f0, 100.0f0, 0.001f0,   5.0f0, 100.0f0, 1000.0f0, 0.00001f0, 10000.0f0]
                # L2_vec = [  8.0f0, 8.0f0,   8.0f0, 0.008f0, 0.008f0, 0.008f0, 1000.0f0, 10000.0f0, 0.00001f0] 

                # L_vec  = [ 0.000001f0, 0.000001f0, 0.000001f0, 0.000001f0, 0.0001f0, 0.0001f0, 0.001f0,  0.01f0,   50.0f0, 50.0f0,   25.0f0,  50.0f0,  25.0f0]
                # L2_vec = [    0.001f0,     0.01f0,     10.0f0,   1000.0f0,   10.0f0, 1000.0f0,  10.0f0, 100.0f0, 1000.0f0, 10.0f0, 1000.0f0, 100.0f0, 100.0f0]

                # η (eta) muy pequeño → fuerte guía estructural
                # ε (epsilon) relativamente grande → no demasiado suavizado

                # L_vec  = [ 0.001f0] --> eta: 1.4194586e-5
                # L2_vec = [   0.1f0] --> epsilon: 0.17854823

                # L_vec  = [ 0.01f0] #--> eta: 3.5486464e-5
                # L2_vec = [ 0.25f0] #--> epsilon: 10.7418995

                L_vec  = [ 0.01f0]
                L2_vec = [  0.8f0] 

                for (iter_l, iter_l2) in zip(L_vec, L2_vec)
                        
                        @info "-------------------------------------"
                        @info "Slice: $idx_moved Iteration $matlabId: L=$iter_l & L2=$iter_l2" 
                        @info "-------------------------------------"

                        string_out = "correctedImage" * string(idx_moved) * "_";
                        string_out = string_out * "L_" * string(iter_l) * "-L2_" * string(iter_l2)
                        
                        h = spacing(X); 
                        L = 4f0*sum(1 ./h.^2) # Tweek
                        opt_inner = FISTA_options(L; Nesterov=true, niter=10) 

                        # Controls the value of P, 
                        # The lower the number less restriction to the edges
                        # The higher more restriction to them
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
                            niter=4,    # Tweek
                            niter_estimate_Lipschitz=3,
                            verbose=true,
                            fun_history=true
                        )

                        ti = Float32.(range(1, nt; length=16))  # Tweek
                        # t  = Float32.(1:nt) CHANGED

                        t = t_real #CHANGED

                        Ip = interpolation1d_motionpars_linop(ti, t)
                        D  = derivative1d_motionpars_linop(t, 2; pars=(true,true,true,true,true,true)) / 4f0

                        opt_parest = parameter_estimation_options(
                            niter=4,    # Tweek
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
                        
                        # Created dictionary and store results
                        outputdata = Dict();
                        outputdata["im_"*string(idx_moved)*"_motion_parameters_$(num)_iter_$matlabId"] = θ         # Movement
                        outputdata["corrected_image"*string(idx_moved)*"_after_$(num)_iter_$matlabId"] = u;    # Original image
                        outputdata["corrected_image"*string(idx_moved)*"_before"] = u_conventional;  # Corrected image
                        
                        MAT.matwrite(basepath * string_out * ".mat", outputdata)
                        
                        
                        
                        @info "-------------------------------------------------------------------"
                        @info "Finished iteration $matlabId with: L2: $iter_l2 from $num"
                        @info "-------------------------------------------------------------------"
                    # end
            
                    @info "-------------------------------------------------------------------"
                    @info "Finished iteration $matlabId with: L: $iter_l from $num"
                    @info "-------------------------------------------------------------------"
                    
                    matlabId+=1
                end
            end
            close(logfile)
        end
    end
end

main()
