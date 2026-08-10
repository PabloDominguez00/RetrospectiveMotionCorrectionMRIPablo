using RetrospectiveMotionCorrectionMRI, LinearAlgebra, PythonPlot, MAT

function main()
    # CODE:
    basepath = "/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/experiments/pablo/Not_Move_Test/"

    voxel_size = 0.001f0   # 1 mm

    dataFileName = ("inverseProblem/XYZTras_iter16_ti64_L1_1.0_L2_0.08.mat")
    path2data = joinpath(basepath, dataFileName)

    referenceFileName = "reference_not_moved.mat"
    path2ref = joinpath(basepath, referenceFileName)

    reference = MAT.matread(path2ref)

    refImg = getPattern(reference, "_ref")

    MotionCorrupted = MAT.matread(path2data)

    corruptedImg=getPattern(MotionCorrupted, "_before_")
    motion=getPattern(MotionCorrupted, "im_")
    correctedImg=getPattern(MotionCorrupted, "_after_")
    groundTruth=getPattern(MotionCorrupted, "MotionGroundTruth")

    # Use only when we have reference, to be able to crop data and make it same size as the moved image 
    # crop_vec_read = collect(1:size(corruptedImg,1));
    # crop_vec = collect(1:size(corruptedImg,2));
    # corruptedCropped = corruptedImg[crop_vec_read,crop_vec,:];

    @info "Size: " size(refImg) 

    n = size(refImg)
    Nx=n[1]
    Ny=n[2]
    Nz=n[3]

    fov = (Nx*voxel_size, Ny*voxel_size, Nz*voxel_size) 
    o = (0f0, 0f0, 0f0)
    X = spatial_geometry(fov, n; origin=o)

    phase_encoding = (2,3)

    K = kspace_sampling(X, phase_encoding)

    F = nfft_linop(X, K)

    # invertedMov=(-1).*motion
    # invertedMov=(-1).*groundTruth
    invertedMov=motion

    d = F(invertedMov)*correctedImg

    movementShow = F' * d
    
    # showSlices(refImg)
    showSlices(corruptedImg)
    showSlices(movementShow)
end

function getPattern(data,pattern)
    for(key,value) in data
        if occursin(pattern, key)
            return value
        end
    end
    error("No key found for pattern $pattern")
end

function applyDirectMovement(img, θ, F)
    return F(θ) * img 
end

function applyInverseMovement(img,θ, F)
    # θ_inverted = zeros(size(θ))
    # for i = 1:size(θ,2)
    #     θ_inverted(:,i) = reverse(θ(:,i))
    # end

    θ_inverted = (-1).*θ
    return F(θ_inverted) * img 
    
end

function showSlices(vol)

    Nx = size(vol,1)
    Ny = size(vol,2)
    Nz = size(vol,3)

    currentSlice = Ref(div(Nz,2))

    mode = Ref(2)

    fig, ax = subplots(figsize=(6,6))

    function getView()
        if mode[] == 1
            return abs.(vol[currentSlice[], :, :])
        elseif mode[] == 2
            return abs.(vol[:, currentSlice[], :])
        elseif mode[] == 3
            return abs.(vol[:, :, currentSlice[]])
        end 
    end

    function getTitle()
        if mode[] == 1
            return "Transversal | Slice: $(currentSlice[])"
        elseif mode[] == 2
            return "Coronal | Slice: $(currentSlice[])"
        elseif mode[] == 3
            return "Sagital | Slice: $(currentSlice[])"
        end 
    end

    img = ax.imshow(
        getView(),
        cmap="gray"
    )
    ax.set_title(getTitle())


    function update()
        img.set_data(getView())
        ax.set_title(getTitle())
        fig.canvas.draw_idle()
    end

    function onScroll(event)
        dir=PythonPlot.pyconvert(String, event.button)

        if mode[] == 1
            currentSlice[] = clamp(currentSlice[]+(dir == "up" ? 1 : -1), 1, Nx)
        elseif mode[] == 2
            currentSlice[] = clamp(currentSlice[]+(dir == "up" ? 1 : -1), 1, Ny)
        elseif mode[] == 3
            currentSlice[] = clamp(currentSlice[]+(dir == "up" ? 1 : -1), 1, Nz)
        end
        update()
    end

    function keyPres(event)
        key=PythonPlot.pyconvert(String, event.key)
        if key=="right"
            mode[] = mod1(mode[] + 1, 3)
        elseif key=="left"
            mode[] = mod1(mode[] - 1, 3)
        end

        update()

    end

    fig.canvas.mpl_connect("scroll_event", onScroll)
    fig.canvas.mpl_connect("key_press_event", keyPres)

    return fig, ax
end

main()