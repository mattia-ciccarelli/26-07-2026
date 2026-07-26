using JLD2
using SparseArrays
using LinearAlgebra
using IterativeSolvers
using IncompleteLU # Ottimo per testare precondizionatori su matrici sparse
using MAT
using Pardiso      # Necessario per MKLPardisoSolver()

# =========================================================
# 1. SETUP: CARICAMENTO DEL SISTEMA MALCONDIZIONATO
# =========================================================
file_name = "/scratch/home/mattia.ciccarelli/projects/homological/norm cc scaled/Re4200/aggiunta eig (parall5)/sistema_monomio_2_1_0.jld2" 
println("Caricamento dati da: ", file_name)

data = jldopen(file_name, "r")
Mat = data["Mat_saved"]
Rhs = data["Rhs_saved"]
Monomio = data["Monomio"]
close(data)

println("Sistema caricato (Monomio $Monomio) - Dimensione: ", size(Mat), " nnz: ", nnz(Mat))
println("-" ^ 60)

# Prepariamo in anticipo la stringa del monomio e la cartella per i salvataggi
cartella_destinazione = dirname(file_name)
str_monomio = join(Monomio, "_")

# =========================================================
# 2. TEST 1: SOLUTORE DIRETTO
# =========================================================
println("--- TEST 1: Solutore Diretto (Backslash) ---")
Sol_diretta = zeros(ComplexF64, size(Mat, 1))
@time try
    global Sol_diretta
    Sol_diretta = Mat \ Rhs
    
    res_diretto = norm(Mat * Sol_diretta - Rhs) / norm(Rhs)
    println("Residuo relativo finale: ", res_diretto)
    
    # Salvataggio
    nome_file = joinpath(cartella_destinazione, "soluzione_Diretto_monomio_$(str_monomio).mat")
    matwrite(nome_file, Dict("Soluzione" => Sol_diretta, "Rhs" => Rhs, "Monomio" => Monomio))
    println("Salvato file: ", nome_file)
catch e
    println("ATTENZIONE: Il solutore diretto ha fallito! Errore: ", e)
end
println("-" ^ 60)

# =========================================================
# 3. TEST 2: GMRES STANDARD
# =========================================================
println("--- TEST 2: GMRES Standard ---")
Sol_gmres_std = zeros(ComplexF64, size(Mat, 1))
@time try
    global Sol_gmres_std
    Sol_gmres_std, hist_std = gmres(Mat, Rhs, reltol=1e-8, maxiter=2000, log=true)
    
    res_std = norm(Mat * Sol_gmres_std - Rhs) / norm(Rhs)
    println("Iterazioni effettuate: ", hist_std.iters)
    println("Residuo relativo finale: ", res_std)
    if !hist_std.isconverged
        println("-> IL GMRES NON HA RAGGIUNTO LA CONVERGENZA.")
    end
    
    # Salvataggio
    nome_file = joinpath(cartella_destinazione, "soluzione_GMRES_std_monomio_$(str_monomio).mat")
    matwrite(nome_file, Dict("Soluzione" => Sol_gmres_std, "Rhs" => Rhs, "Monomio" => Monomio))
    println("Salvato file: ", nome_file)
catch e
    println("Errore nel GMRES standard: ", e)
end
println("-" ^ 60)

# =========================================================
# 4. TEST 3: GMRES CON PRECONDIZIONATORE ILU
# =========================================================
println("--- TEST 3: GMRES con Precondizionatore (ILU) ---")
τ_val = 0.01 
println("Calcolo precondizionatore ILU (τ = $τ_val)...")
@time try
    Pl = ilu(Mat, τ = τ_val) 
    
    Sol_gmres_prec = zeros(ComplexF64, size(Mat, 1))
    global Sol_gmres_prec
    Sol_gmres_prec, hist_prec = gmres(Mat, Rhs, Pl=Pl, reltol=1e-8, maxiter=2000, log=true)
    
    res_prec = norm(Mat * Sol_gmres_prec - Rhs) / norm(Rhs)
    println("Iterazioni effettuate (con ILU): ", hist_prec.iters)
    println("Residuo relativo finale: ", res_prec)
    if !hist_prec.isconverged
        println("-> IL GMRES (ILU) NON HA RAGGIUNTO LA CONVERGENZA.")
    end
    
    # Salvataggio
    nome_file = joinpath(cartella_destinazione, "soluzione_GMRES_ILU_monomio_$(str_monomio).mat")
    matwrite(nome_file, Dict("Soluzione" => Sol_gmres_prec, "Rhs" => Rhs, "Monomio" => Monomio))
    println("Salvato file: ", nome_file)
catch e
    println("Errore nel test con precondizionatore: ", e)
end
println("-" ^ 60)

# =========================================================
# 5. TEST 4: BiCGStab (Biconjugate Gradient Stabilized)
# =========================================================
println("--- TEST 4: BiCGStabl ---")
Sol_bicg = zeros(ComplexF64, size(Mat, 1))
@time try
    global Sol_bicg
    Sol_bicg, hist_bicg = bicgstabl(Mat, Rhs, reltol=1e-8, max_mv_products=4000, log=true)
    
    res_bicg = norm(Mat * Sol_bicg - Rhs) / norm(Rhs)
    println("Iterazioni effettuate: ", hist_bicg.iters)
    println("Residuo relativo finale: ", res_bicg)
    if !hist_bicg.isconverged
        println("-> IL BiCGStab NON HA RAGGIUNTO LA CONVERGENZA.")
    end
    
    # Salvataggio
    nome_file = joinpath(cartella_destinazione, "soluzione_BiCGStab_monomio_$(str_monomio).mat")
    matwrite(nome_file, Dict("Soluzione" => Sol_bicg, "Rhs" => Rhs, "Monomio" => Monomio))
    println("Salvato file: ", nome_file)
catch e
    println("Errore nel BiCGStab: ", e)
end
println("-" ^ 60)

# =========================================================
# 6. TEST 5: MKLPardisoSolver (Il tuo solutore originale)
# =========================================================
println("--- TEST 5: MKLPardisoSolver ---")
Sol_pardiso = zeros(ComplexF64, size(Mat, 1))
@time try
    ps = MKLPardisoSolver()
    solve!(ps, Sol_pardiso, Mat, Rhs)
    
    res_pardiso = norm(Mat * Sol_pardiso - Rhs) / norm(Rhs)
    println("Residuo relativo finale: ", res_pardiso)
    
    # Salvataggio
    nome_file = joinpath(cartella_destinazione, "soluzione_Pardiso_monomio_$(str_monomio).mat")
    matwrite(nome_file, Dict("Soluzione" => Sol_pardiso, "Rhs" => Rhs, "Monomio" => Monomio))
    println("Salvato file: ", nome_file)
catch e
    println("Errore nel MKLPardisoSolver: ", e)
end
println("-" ^ 60)

# =========================================================
# 7. TEST 6: IDRs (Induced Dimension Reduction)
# =========================================================
println("--- TEST 6: IDRs ---")
Sol_idrs = zeros(ComplexF64, size(Mat, 1))
@time try
    global Sol_idrs
    Sol_idrs, hist_idrs = idrs(Mat, Rhs, reltol=1e-8, maxiter=2000, log=true)
    
    res_idrs = norm(Mat * Sol_idrs - Rhs) / norm(Rhs)
    println("Iterazioni effettuate: ", hist_idrs.iters)
    println("Residuo relativo finale: ", res_idrs)
    if !hist_idrs.isconverged
        println("-> L'IDRs NON HA RAGGIUNTO LA CONVERGENZA.")
    end
    
    # Salvataggio
    nome_file = joinpath(cartella_destinazione, "soluzione_IDRs_monomio_$(str_monomio).mat")
    matwrite(nome_file, Dict("Soluzione" => Sol_idrs, "Rhs" => Rhs, "Monomio" => Monomio))
    println("Salvato file: ", nome_file)
catch e
    println("Errore nel IDRs: ", e)
end
println("-" ^ 60)

# =========================================================
# 8. TEST 7: GMRES CON RESTART
# =========================================================
println("--- TEST 7: GMRES con Restart (50) ---")
Sol_gmres_rest = zeros(ComplexF64, size(Mat, 1))
@time try
    global Sol_gmres_rest
    Sol_gmres_rest, hist_rest = gmres(Mat, Rhs, restart=50, reltol=1e-8, maxiter=2000, log=true)
    
    res_rest = norm(Mat * Sol_gmres_rest - Rhs) / norm(Rhs)
    println("Iterazioni effettuate: ", hist_rest.iters)
    println("Residuo relativo finale: ", res_rest)
    if !hist_rest.isconverged
        println("-> IL GMRES(Restart) NON HA RAGGIUNTO LA CONVERGENZA.")
    end
    
    # Salvataggio
    nome_file = joinpath(cartella_destinazione, "soluzione_GMRES_Restart_monomio_$(str_monomio).mat")
    matwrite(nome_file, Dict("Soluzione" => Sol_gmres_rest, "Rhs" => Rhs, "Monomio" => Monomio))
    println("Salvato file: ", nome_file)
catch e
    println("Errore nel GMRES con Restart: ", e)
end
println("-" ^ 60)

println("Tutti i test completati.")