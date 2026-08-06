using RetrospectiveMotionCorrectionMRI, LinearAlgebra, PythonPlot
import PythonPlot as pp
using ImagePhantoms, Plots, MIRTjim, ImageGeoms, FFTW
using MAT, Statistics

function main()
    
    # ----------------------------------------------------
    # Spatial geometry
    # ----------------------------------------------------
    fov = (1f0, 1f0, 1f0)
    n   = (128,128,20)
    o   = (0.5f0,0.5f0,0.5f0)
    
    X = spatial_geometry(fov, n; origin=o)

    # ----------------------------------------------------
    # k-space trajectory
    # ----------------------------------------------------
    phase_encoding = (1,2)
    K = kspace_sampling(X, phase_encoding)
    nt, _ = size(K)

    # ----------------------------------------------------
    # Fourier operator
    # ----------------------------------------------------
    F = nfft_linop(X, K)

    # ----------------------------------------------------
    # Creating the phantom for the ground truth
    # ----------------------------------------------------
    params = ellipsoid_parameters(; fovs=fov, u=fov)

    for i in eachindex(params)
        p = params[i]
        new_intensity = (i-1) * 0.1
        params[i] = (p[1:9]..., new_intensity)
    end

    ob = ellipsoid(params)

    ig = ImageGeom(; dims=n, deltas = fov ./ n)
    ground_truth = ComplexF32.(phantom(axes(ig)..., ob, 2))

    # Visualization of the GT
    # clim = (0,1200)
    # jim(axes(ig)[1:2]..., ground_truth; title = "3D Shepp-Logan phantom slices", clim)
 
    # ----------------------------------------------------
    # Setting motion parameters for GT
    # ----------------------------------------------------
    θ_true = zeros(Float32, nt, 6)
    θ_true[div(nt,2)+5:end,:] .= reshape([0f0, 0f0, 0f0, Float32(deg2rad(15)), Float32(deg2rad(0)), Float32(deg2rad(0))], 1,6) # Select the time instant where the movement starts

    # ----------------------------------------------------
    # Apply coruption to the GT and corrupt it
    # ----------------------------------------------------
    d = F(θ_true) * ground_truth

    # ----------------------------------------------------
    # Image reconstruction options
    # ----------------------------------------------------
    h = spacing(X); # Returns the voxel size, in each dimension x, y, z
    L = 3f0*sum(1 ./h.^2) # Estimate Lipschitz constant of the discrete gradient operator (step-size control for FISTA)
    # L too big --> slow convergension
    # L too small --> Diverges

    opt_inner = FISTA_options(L; Nesterov=true, niter=10) # Internal FISTA solver configuration for TV-related subproblems
    # TV means Total Variation, and it measures how much does the image changes voxel-wise. 
    # Noisy images have a big TV; Smooth and edge defined image --> Moderate TV; Completely plain image --> low TV  

    P = nothing

    g = gradient_norm(2,1,size(ground_truth), h; complex=true, weight=P, options=opt_inner)

    ε = 0.8f0 * g(ground_truth) # Tweek

    opt_imrecon = image_reconstruction_options(
        prox=indicator(g ≤ ε),
        Nesterov=true,
        niter=4,    # Tweek
        niter_estimate_Lipschitz=3,
        verbose=true,
        fun_history=true
    )

    # ----------------------------------------------------
    # Motion parameter estimation
    # ----------------------------------------------------
    # Reduces the problem dimensions by only taking "length" points out of the K-space
    # Define length temporal control points for motion parameter estimation
    ti = Float32.(range(1, nt; length=64))  # Tweek
    t  = Float32.(1:nt)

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

    options = motion_correction_options(
        image_reconstruction_options=opt_imrecon,
        parameter_estimation_options=opt_parest,
        niter=10,   #Tweek
        verbose=true,
        fun_history=true
    )

    # ----------------------------------------------------
    # Conventional reconstruction (no motion correction)
    # ----------------------------------------------------
    u_conventional = F' * d
    # we can generate the image here and see the figure w/o mc

    # ----------------------------------------------------
    # Motion corrected reconstruction
    # ----------------------------------------------------
    θ0 = zeros(Float32, length(ti), 6)  # Initial guess for motion parameters (zero motion)
    u0 = zeros(ComplexF32, n)           # Initial image estimate
    
    u, θ = motion_corrected_reconstruction(F, d, u0, θ0, options)   # Run alternating reconstruction (joint image + motion estimation)
    θ = reshape(Ip*vec(θ), length(t), 6)    # Interpolate estimated motion parameters to full temporal resolution

    # ----------------------------------------------------
    # Plotting
    # ----------------------------------------------------
    pp.figure()
    x, y, _ = coord(X)
    extent = (x[1], x[end], y[1], y[end])
    vmin = 0; vmax = 1.3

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
    pp.plot(rad2deg.(θ[:,4]), label="Estimated")
    pp.plot(rad2deg.(θ_true[:,4]), label="Real")
    pp.legend()
    pp.xlabel("Time")
    pp.ylabel("Rotation (rad)")
    pp.title("Motion estimation")


    # Line to visualice them all subsecuently
    # for k in axes(ground_truth,3)
    #     pp.clf()
    #     pp.imshow(abs.(ground_truth[:,:,k])'; vmin=vmin,
    #           vmax=vmax)
    #     pp.title("Slice z = $k")
    #     display(pp.gcf())
    #     sleep(0.1)
    # end
end

main()
