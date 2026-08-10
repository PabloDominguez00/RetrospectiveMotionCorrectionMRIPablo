using RetrospectiveMotionCorrectionMRI, LinearAlgebra, PythonPlot
import PythonPlot as pp
using ImagePhantoms, Plots, MIRTjim, ImageGeoms, FFTW
using MAT, Statistics

function main()
    
    # -------------------------
    # Spatial geometry
    # -------------------------
    fov = (1f0, 1f0, 1f0)
    n = (64,64,64)
    o = (0f0,0f0,0f0)
    
    X = spatial_geometry(fov, n; origin=o)

    params = ellipsoid_parameters( ; fovs=n, u=fov)
    ob = ellipsoid(params); # Vector of Ellipsoid objects

    dims = n
    ig = ImageGeom(; dims, deltas = n ./ dims)

    ground_truth = ComplexF32.(phantom(axes(ig)..., ob, 2))

    clim = (0.95, 1.05)
    jim(axes(ig)[1:2]..., ground_truth; title = "3D Shepp-Logan phantom slices", clim)

    # -------------------------
    # Forward model
    # -------------------------
    phase_encoding = (2,3)
    K = kspace_sampling(X, phase_encoding)
    F = nfft_linop(X, K)

    nt, _ = size(K)
    θ_true = zeros(Float32, nt, 6)

    d = F(θ_true) * ground_truth

    # -------------------------
    # Loop parameters
    # -------------------------
    struct_vec = [0, 1]                # no structural / structural
    L_vec = [0.8f0, 0.08f0, 0.008f0, 0.0008f0]

    # -------------------------
    # Outer loop (structure)
    # -------------------------
    for use_struct in struct_vec

        if use_struct == 0
            L_indices = 1:1
        else
            L_indices = eachindex(L_vec)
        end

        # -------------------------
        # Inner loop (regularization)
        # -------------------------
        for iter_l in L_indices

            string_out = "phantom_"

            if use_struct == 0
                string_out *= "no_struct"
                P = nothing
            else
                string_out *= "struct_L$(L_vec[iter_l])"
                η = 1f-2 * structural_mean(ground_truth)
                P = structural_weight(ground_truth; η=η)
            end

            # -------------------------
            # Reconstruction options
            # -------------------------
            h = spacing(X)
            L = 4f0 * sum(1 ./ h.^2)

            opt_inner = FISTA_options(L; Nesterov=true, niter=1)

            g = gradient_norm(2, 1, size(ground_truth), h;
                              complex=true, weight=P, options=opt_inner)

            ε = L_vec[iter_l] * g(ground_truth)

            opt_imrecon = image_reconstruction_options(
                prox=indicator(g ≤ ε),
                Nesterov=true,
                niter=1,
                niter_estimate_Lipschitz=3,
                verbose=true,
                fun_history=true
            )

            # -------------------------
            # Motion parameter estimation
            # -------------------------
            ti = Float32.(range(1, nt; length=16))
            t = Float32.(1:nt)

            Ip = interpolation1d_motionpars_linop(ti, t)
            D = derivative1d_motionpars_linop(
                t, 2; pars=(true,true,true,true,true,true)
            ) / 4f0

            opt_parest = parameter_estimation_options(
                niter=1,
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
                niter=4,
                verbose=true,
                fun_history=true
            )

            # -------------------------
            # Reconstructions
            # -------------------------
            u_conventional = F' * d

            θ0 = zeros(Float32, length(ti), 6)
            u0 = zeros(ComplexF32, n)

            u, θ = motion_corrected_reconstruction(F, d, u0, θ0, options)
            θ = reshape(Ip * vec(θ), length(t), 6)

            # -------------------------
            # Plotting
            # -------------------------
            pp.figure()
            x, y, _ = coord(X)
            extent = (x[1], x[end], y[1], y[end])

            pp.subplot(1,3,1)
            pp.imshow(abs.(u_conventional[:,:,32])'; extent=extent)
            pp.title("Conventional")

            pp.subplot(1,3,2)
            pp.imshow(abs.(u[:,:,32])'; extent=extent)
            pp.title("Corrected")

            pp.subplot(1,3,3)
            pp.imshow(abs.(ground_truth[:,:,32])'; extent=extent)
            pp.title("Ground truth")

            pp.figure()
            pp.plot(θ[:,4])
            pp.plot(θ_true[:,4])

            println("Finished: ", string_out)

        end
    end
end

main()
