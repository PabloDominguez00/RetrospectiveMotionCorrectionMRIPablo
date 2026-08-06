# using RetrospectiveMotionCorrectionMRI, LinearAlgebra, PythonPlot
# import PythonPlot as pp
# using ImagePhantoms, Plots, MIRTjim, ImageGeoms, FFTW
using MAT, Statistics  

function main()
    number=["001", "002", "003", "004", "006", "007", "008", "009", "010", "011", "012"]
    base = "/nfs/rtfs03/storage/home/pdomingu/scans/"
    moved_image=[2,2,4,3,1,3,5,1,2,3,4]
    voxel_size = 0.001f0   # 1 mm

    for (idmoved, num) in enumerate(number)
        folder="MRSTAT_MRA_$num"
        path2data = joinpath(base, folder, "mrstatSense_recon_large5fista_75.mat")
        # path2ref  = joinpath(base, folder, "inputReference.mat")
        basepath  = joinpath(base, folder, "corrected/")

        tst = MAT.matread(path2data)
        #ref = MAT.matread(path2ref)

        @info "Archive $num: "

        crop_vec_read = collect(1:size(tst["kspace_images"],1));
        crop_vec = collect(1:size(tst["kspace_images"],2));
        # @info crop_vec
        # @info crop_vec_read

        string_out = ""
        
        # Selects one of the 5 images from the MR-STAT image
        # Migth be needed to be changed, because we want here to get the moved MR
        iter_kspace =  moved_image[idmoved]
        @info "Moved image: $iter_kspace"

        kspace_motion = tst["kspace_images"][crop_vec_read,crop_vec,:,iter_kspace]./1000;
        kspace_motion .= kspace_motion.*tst["intensity_cor"][crop_vec_read,crop_vec,:,:]

        # "tst_ref can change name dependign on the save in matlab. I whink i will use motionless_ref
        # kspace_nomotion = ref["tst_ref"][crop_vec_read,crop_vec,:]
        # kspace_nomotion .= kspace_nomotion.*tst["intensity_cor"][crop_vec_read,crop_vec,:]
        # kspace_nomotion .= kspace_nomotion./1000;
        
        @info "motion size: " size(kspace_motion) 
        # @info "no motion size: " size(kspace_nomotion)

        
        # Sices has to be changed so it adapts to the dimensions of each image
        # something like size()
        n = (size(tst["kspace_images"],1),size(tst["kspace_images"],2), size(tst["kspace_images"],3))
        n1=size(kspace_motion)
        @info n==n1
        fov = (n[1]*voxel_size, n[2]*voxel_size, n[3]*voxel_size)
        o = (0f0, 0f0, 0f0)
        # X = spatial_geometry(fov, n; origin=o)
        @info "Geometry created: $n"
    end
end

main()