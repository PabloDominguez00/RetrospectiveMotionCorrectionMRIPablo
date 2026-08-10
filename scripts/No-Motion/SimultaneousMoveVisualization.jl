using RetrospectiveMotionCorrectionMRI, LinearAlgebra, PythonPlot, MAT

function main()
    # CODE:
    basepath = "/smb/user/pdomingu/DS-Data/Radiotherapie/Research/Project/MRSTAT/experiments/pablo/Not_Move_Test/"

    voxel_size = 0.001f0   # 1 mm

    dataFileName = ("mrstatSense_recon_large5fista_75.mat")
    path2data = joinpath(basepath, dataFileName)

    MotionCorrupted = MAT.matread(path2data)

    crop_vec_read = collect(1:size(MotionCorrupted["kspace_images"],1));
    crop_vec = collect(1:size(MotionCorrupted["kspace_images"],2));

    MtnCorruptedImage = MotionCorrupted["kspace_images"][crop_vec_read,crop_vec,:,2];
    ref = MotionCorrupted["kspace_images"][crop_vec_read,crop_vec,:,2];

    @info "Size: " size(MtnCorruptedImage) 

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

    t = collect(1:nt)

    θ_true = zeros(Float32, nt, 6)
    # θ_forcedMove = zeros(Float32, nt, 6)
    # movement = zeros(Float32,nt)
    # movement2 = zeros(Float32,nt)
    # movement3 = zeros(Float32,nt)

    # Traslations  | Rotations
    #  ["tX"] = 1  |  ["rX"] = 4
    #  ["tY"] = 2  |  ["rY"] = 5
    #  ["tZ"] = 3  |  ["rZ"] = 6
    
    # Mov 
    t0 = 1
    t1 = Int(floor(nt * 0.35))
    t2 = Int(floor(nt * 0.4))  
    t3 = Int(floor(nt * 0.45))
    t4 = Int(floor(nt * 0.5))
    t5 = Int(nt) 
    
    # axis = 1
    sz=5
    amp = 2
    frec = 1
    
    for axis in 1:8
        θ_forcedMove = zeros(Float32, nt, 6)
        movement = zeros(Float32,nt)
        movement2 = zeros(Float32,nt)
        movement3 = zeros(Float32,nt)
        if axis <=3

            movement[t1:t2-1] .= range(0f0, 0.001f0*sz, length=t2-t1)
            movement[t2:t3-1] .= 0.001f0*sz
            movement[t3:t4-1] .= range(0.001f0*sz, 0f0, length=t4-t3)

            θ_forcedMove[:,axis].=movement
        
        elseif axis<=6

            movement .= ((1.0f0*pi)/180.0f0)*amp * cos.(range(0f0, frec*pi*1.0f0, length=nt))

            θ_forcedMove[:,axis] .= movement

        elseif axis==7
            sz=5
            movement[t1:t2-1] .= range(0f0, 0.001f0*sz, length=t2-t1)
            movement[t2:t3-1] .= 0.001f0*sz
            movement[t3:t4-1] .= range(0.001f0*sz, 0f0, length=t4-t3)

            movement2 = circshift(movement, Int(0.30*nt))
            movement3 = circshift(movement, Int(-0.20*nt))

            θ_forcedMove[:, 1].=movement
            θ_forcedMove[:,2].=movement2
            θ_forcedMove[:,3].=movement3  

        elseif axis==8

            movement .= ((1.0f0*pi)/180.0f0)*1.5f0 * cos.(range(0.0f0, frec*pi*1.0f0, length=nt))
            movement2 = ((1.0f0*pi)/180.0f0)*1.5f0 * cos.(range(0.0f0+(1.0f0*pi/2), frec*pi*1.0f0+(1.0f0*pi/2), length=nt))
            movement3 = ((1.0f0*pi)/180.0f0)*1.5f0 * cos.(range(0.0f0+(1.0f0*pi), frec*pi*1.0f0+(1.0f0*pi), length=nt))

            θ_forcedMove[:,4].=movement
            θ_forcedMove[:,5].=movement2
            θ_forcedMove[:,6].=movement3 

        end


        d = F(θ_forcedMove) * MtnCorruptedImage

        movementShow = F(θ_true)' * d

        # outputdata = Dict();
        # outputdata["motionParameters"] = θ_forcedMove
        # outputdata["referenceJl"] = ref
        # outputdata["movedJl"] = movementShow
        # MAT.matwrite(basepath * "movData.mat", outputdata)

        # showSlices(ref)
        # showSlices(movementShow)

        figure(figsize=(10,6))
        # Traslations
        subplot(2,1,1)
        plot(θ_forcedMove[:,1], label="Tx")
        plot(θ_forcedMove[:,2], label="Ty")
        plot(θ_forcedMove[:,3], label="Tz")
        title("Translations")
        xlabel("Time sample")
        ylabel("Translation (m)")
        legend()
        grid(true)

        # Rotations
        subplot(2,1,2)
        plot(rad2deg.(θ_forcedMove[:,4]), label="Rx")
        plot(rad2deg.(θ_forcedMove[:,5]), label="Ry")
        plot(rad2deg.(θ_forcedMove[:,6]), label="Rz")
        ylabel("Rotation (deg)")
        xlabel("Time sample")
        ylabel("Rotation (deg)")
        legend()
        grid(true)

        tight_layout()
    
    end
end

function showSlice(vol)

    Nz = size(vol,3)

    slice = Int(round(Nz/2))

    figure(figsize=(6,6))
    imshow(abs.(vol[:,slice,:]),cmap="gray")
    title("Slice $slice")
    colorbar()
    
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