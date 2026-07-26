using MAT
using LinearAlgebra
using Statistics
using Plots
using Base.Threads
using DelimitedFiles
using Serialization

function TKE()
    # =========================================================================
    # Cartella dati (input) = cartella output (plot, dati, fig)
    # =========================================================================
    datadir = "/scratch/home/mattia.ciccarelli/projects/fine_mesh/results_1_mode/Re4200_Ordine3"

    param_file = matopen(joinpath(datadir, "param.mat"))
    mappings_r = read(param_file, "mappings_r")
    Avector = read(param_file, "Avector")
    M = read(param_file, "M")
    close(param_file)

    uchannel_file = matopen(joinpath(datadir, "Uchannel1.mat"))
    xlcc = read(uchannel_file, "xlcc")
    close(uchannel_file)

    LU = 1.0
    coeffnorm = 100.0
    nu0 = coeffnorm * LU / 4132
    order_trunc = 7

    nPages, nNodes, nComponents = size(mappings_r)
    nred = size(Avector, 2) - 1

    condition1 = sum(Avector[:, 1:nred+1], dims=2) .<= order_trunc
    term2use = dropdims(condition1, dims=2)

    # --- Pre-filtraggio: teniamo solo i termini effettivamente usati ---
    mask = term2use
    Avector_used = Avector[mask, :]
    nPages_used = size(Avector_used, 1)

    # --- Appiattiamo mappings_r una sola volta e la riduciamo ai termini usati ---
    Mmap_full = reshape(mappings_r, nPages, nNodes * nComponents)
    Mmap = Mmap_full[mask, :]   # (nPages_used, nNodes*nComponents)

    po_all = xlcc
    npo = size(po_all, 2)
    lpo = size(po_all, 1)
    lpo = div(lpo - 2, nred)

    Re_list = zeros(Float64, npo)
    TKE_mean = zeros(Float64, npo)
    M_scalar = M[1:nNodes, 1:nNodes]

    println("TKE evaluation with $(Threads.nthreads()) threads...")
    println("Punti totali da processare: $npo")
    println("Cartella dati/output: $datadir")
    flush(stdout)

    counter = Threads.Atomic{Int}(0)
    t0 = time()

    Threads.@threads for i in 1:npo
        nu = po_all[end, i]
        Re_list[i] = coeffnorm * LU / (nu0 + nu)

        vars = zeros(Float64, nred + 1)
        vars[end] = nu
        U_fluct_time = zeros(Float64, lpo, nNodes, nComponents)

        zprod = zeros(Float64, nPages_used)   # buffer riusato, niente allocazioni ripetute

        for j in 1:lpo
            for k in 1:nred
                vars[k] = po_all[k + (j-1)*nred, i]
            end

            @views zprod .= vec(prod(vars' .^ Avector_used, dims=2))

            U_flat = transpose(zprod) * Mmap
            U_fluct_time[j, :, :] = reshape(U_flat, nNodes, nComponents)
        end

        U_mean = dropdims(mean(U_fluct_time, dims=1), dims=1)
        TKE_time = zeros(Float64, lpo)
        for j in 1:lpo
            @views u_turb = U_fluct_time[j, :, :] .- U_mean
            @views u_comp = u_turb[:, 1]
            @views v_comp = u_turb[:, 2]
            TKE_time[j] = 0.5 * (dot(u_comp, M_scalar, u_comp) + dot(v_comp, M_scalar, v_comp))
        end
        TKE_mean[i] = mean(TKE_time)

        n = Threads.atomic_add!(counter, 1) + 1
        if n % 5 == 0 || n == npo
            elapsed = time() - t0
            rate = n / elapsed
            eta = (npo - n) / rate
            println("[$n/$npo]  tempo trascorso: $(round(elapsed, digits=1)) s  |  stima rimanente: $(round(eta, digits=1)) s")
            flush(stdout)
        end
    end

    println("Evaluation completed")

    # =========================================================================
    # Salvataggio dati numerici (Re, TKE) nella cartella del Reynolds
    # =========================================================================
    data_out = joinpath(datadir, "TKE_results.txt")
    writedlm(data_out, hcat(Re_list, TKE_mean), '\t')
    println("Dati salvati in $data_out")

    # =========================================================================
    # Grafico — versione più curata
    # =========================================================================
    # Ordiniamo per Re crescente solo per il plot, per evitare linee "a zig-zag"
    # se i punti della continuazione non sono monotoni in Re
    order_idx = sortperm(Re_list)
    Re_sorted = Re_list[order_idx]
    TKE_sorted = TKE_mean[order_idx]

    p = plot(Re_sorted, TKE_sorted,
        linecolor = :dodgerblue,
        linewidth = 2.5,
        xlabel = "Re",
        ylabel = "⟨ TKE ⟩",
        title = "Turbulent Kinetic Energy — ROM Order $order_trunc",
        legend = false,
        grid = true,
        gridalpha = 0.3,
        minorgrid = true,
        minorgridalpha = 0.12,
        framestyle = :box,
        size = (900, 550),
        dpi = 300,
        guidefontsize = 13,
        tickfontsize = 10,
        titlefontsize = 15,
        background_color = :white,
        foreground_color_grid = :gray,
        left_margin = 5Plots.mm,
        bottom_margin = 5Plots.mm,
    )

    # Marker leggeri sui punti calcolati, per vedere la densità di campionamento
    # lungo il ramo di biforcazione senza appesantire il grafico
    scatter!(p, Re_sorted, TKE_sorted,
        markersize = 2.5,
        markercolor = :dodgerblue,
        markerstrokewidth = 0,
        markeralpha = 0.6,
    )

    xlims!(p, (4000, 6000))

    # =========================================================================
    # Salvataggio in 3 formati, tutti nella cartella del Reynolds
    # =========================================================================
    png_out = joinpath(datadir, "TKE_diagram.png")
    pdf_out = joinpath(datadir, "TKE_diagram.pdf")
    jls_out = joinpath(datadir, "TKE_diagram.jls")

    savefig(p, png_out)                 # raster, veloce da aprire/condividere
    savefig(p, pdf_out)                 # vettoriale, qualità per report/tesi
    serialize(jls_out, p)               # oggetto Plots nativo, riapribile e modificabile in Julia

    println("Grafico salvato in:")
    println("  - $png_out  (immagine)")
    println("  - $pdf_out  (vettoriale)")
    println("  - $jls_out  (oggetto Julia riapribile/modificabile)")

    return Re_list, TKE_mean
end

@time Re_list, TKE_mean = TKE();