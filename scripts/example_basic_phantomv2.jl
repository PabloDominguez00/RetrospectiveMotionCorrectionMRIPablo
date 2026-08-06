using RetrospectiveMotionCorrectionMRI, LinearAlgebra, PythonPlot
import PythonPlot as pp
using ImagePhantoms, ImageGeoms, FFTW
using MAT, Statistics

function main()

    # ----------------------------------------------------
    # Spatial geometry
    # ----------------------------------------------------
    fov = (1f0, 1f0, 1f0)
    n   = (128, 128, 20)
    o   = (64f0, 64f0, 10f0)

    X = spatial_geometry(fov, n; origin=o)

    # ----------------------------------------------------
    # k-space trajectory
    # ----------------------------------------------------
    phase_encoding = (1, 2)
    K = kspace_sampling(X, phase_encoding)
    nt, _ = size(K)

    # ----------------------------------------------------
    # Fourier operator
    # ----------------------------------------------------
    F = nfft_linop(X, K)

    # ----------------------------------------------------
    # Phantom ground truth
    # ----------------------------------------------------
    params = ellipsoid_parameters(; fovs=fov, u=fov)
    ob = ellipsoid(params)

    ig = ImageGeom(; dims=n, deltas= fov ./ n)
    ground_truth = ComplexF32.(phantom(axes(ig)..., ob, 3))

    # ----------------------------------------------------
    # True motion
    # ----------------------------------------------------
    θ_true = zeros(Float32, nt, 6)
    θ_true[div(nt,2)+51:end,:] .=
        reshape([0f0, 0f0, 0f0, Float32(pi)/180*10, 0f0, 0f0], 1, 6)
    # ----------------------------------------------------
    # Motion corrupted data
    # ----------------------------------------------------
    d = F(θ_true) * ground_truth

    # ----------------------------------------------------
    # Image reconstruction options
    # ----------------------------------------------------
    h = spacing(X)
    L = 12f0 * sum(1 ./ h.^2)  #Tweek

    opt_inner = FISTA_options(L; Nesterov=true, niter=10)

    P = nothing

    g = gradient_norm(2, 1, size(ground_truth), h;
                      complex=true, weight=P, options=opt_inner)

    ε = 0.9f0 * g(ground_truth) # Tweek

    opt_imrecon = image_reconstruction_options(
        prox=indicator(g ≤ ε),
        Nesterov=true,
        niter=3,    # Tweek
        niter_estimate_Lipschitz=3,
        verbose=true,
        fun_history=true
    )

    # ----------------------------------------------------
    # Motion parameter estimation
    # ----------------------------------------------------
    ti = Float32.(range(1, nt; length=16))
    t  = Float32.(1:nt)

    Ip = interpolation1d_motionpars_linop(ti, t)
    D  = derivative1d_motionpars_linop(
            t, 2; pars=(true,true,true,true,true,true)
         ) / 4f0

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

    options = motion_correction_options(
        image_reconstruction_options=opt_imrecon,
        parameter_estimation_options=opt_parest,
        niter=3,   #Tweek
        verbose=true,
        fun_history=true
    )

    # ----------------------------------------------------
    # Conventional reconstruction
    # ----------------------------------------------------
    u_conventional = F' * d

    # ----------------------------------------------------
    # Motion corrected reconstruction
    # ----------------------------------------------------
    θ0 = zeros(Float32, length(ti), 6)
    u0 = zeros(ComplexF32, n)

    u, θ = motion_corrected_reconstruction(F, d, u0, θ0, options)
    θ = reshape(Ip * vec(θ), length(t), 6)

    # ----------------------------------------------------
    # Plotting
    # ----------------------------------------------------
    pp.figure()
    x, y, _ = coord(X)
    extent = (x[1], x[end], y[1], y[end])
    vmin = 0.5; vmax = 1.1

    pp.subplot(1,3,1)
    pp.imshow(abs.(u_conventional[:, end:-1:1, 8])';
              vmin=vmin, vmax=vmax, extent=extent)
    pp.title("Conventional")

    pp.subplot(1,3,2)
    pp.imshow(abs.(u[:, end:-1:1, 8])';
              vmin=vmin, vmax=vmax, extent=extent)
    pp.title("Corrected")

    pp.subplot(1,3,3)
    pp.imshow(abs.(ground_truth[:, end:-1:1, 8])';
              vmin=vmin, vmax=vmax, extent=extent)
    pp.title("Ground-truth")

    pp.figure()
    pp.plot(θ[:,4], label="Estimated")
    pp.plot(θ_true[:,4], label="Real")
    pp.legend()
    pp.xlabel("Time")
    pp.ylabel("Rotation (rad)")
    pp.title("Motion estimation")

    # Line to visualice them all subsecuently
    # for k in axes(ground_truth,3)
    #     pp.clf()
    #     pp.imshow(abs.(ground_truth[:,:,k])'; vmin=0.95,
    #           vmax=1.05)
    #     pp.title("Slice z = $k")
    #     display(pp.gcf())
    #     sleep(0.1)
    # end

end

main()
