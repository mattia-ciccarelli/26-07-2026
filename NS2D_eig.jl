

function eigAB(K::SparseMatrixCSC{Float64},M::SparseMatrixCSC{Float64},F0::Vector{Float64},nodes::Vector{Snode})

println("Computing eigenvalues")

neq=info.neq
neig=info.neig
uneq=info.uneq

mat"""
[$VR,$DR] = eigs(-$K,$M,$neig,0-2.5i);
$DR=diag($DR);
"""
for i=1:neig
 println(i," ",DR[i])
end

mat"""
[$VL,$DL] = eigs(-transpose($K),transpose($M),$neig,0-2.5i);
$DL=diag($DL);
"""
#println(DL)

# normalisation
for i = 1:neig
  cc = transpose(VL[:,i])*M*VR[:,i]
  # for j = 1:neq
  #   VR[j,i] /= sqrt(cc)
  #   VL[j,i] /= sqrt(cc)
  # end
  VR[:,i] /= norm(VR[:,i], Inf)
  VL[:,i] /= norm(VL[:,i], Inf)
  # outgmsheig(info.NN,nodes,real(VR[:,i]),"_eig"*string(i))  # prints displacements
end

VR_nu=zeros(Float64,neq)
ps = MKLPardisoSolver()
solve!(ps,VR_nu,K,F0)
#VR_nu = K \ F0
# VR_nu /= norm(VR_nu, Inf)
# outgmsheig(info.NN,nodes,VR_nu,"_eig"*string(neig+1))  # prints displacements

return DR,VR,VL,VR_nu

end


function eigABiter(K::SparseMatrixCSC{Float64},M::SparseMatrixCSC{Float64},F0::Vector{Float64},nodes::Vector{Snode})

  println("Computing eigenvalues")

  neq=info.neq
  neig=info.neig
  uneq=info.uneq

  mat"""
  [$VR,$DR] = eigs(-$K,$M,$neig,'SM');
  $DR=diag($DR);
  """
  for i=1:neig
   println(i," ",DR[i])
  end

  mat"""
  [$VL,$DL] = eigs(-transpose($K),transpose($M),$neig,'SM');
  $DL=diag($DL);
  """
  #println(DL)

  # normalisation
  for i = 1:neig
    cc = transpose(VL[:,i])*M*VR[:,i]  # compl conj
    for j = 1:neq   # arbitrary: scales only VR  (seems to coincide with old approach)
      VR[j,i] /= sqrt(cc)
      VL[j,i] /= sqrt(cc)
    end
  #=   VR[:,i] /= norm(VR[:,i], Inf)
    VL[:,i] /= norm(VL[:,i], Inf) =#
    # outgmsheig(info.NN,nodes,real(VR[:,i]),"_eig"*string(i))  # prints displacements
  end

  VR_nu=zeros(Float64,neq)
  ps = MKLPardisoSolver()
  solve!(ps,VR_nu,K,F0)
  # outgmsheig(info.NN,nodes,VR_nu,"_eig"*string(neig+1))  # prints displacements

  return DR,VR,VL,VR_nu

  end

  function eigAB_Uchannel(K::SparseMatrixCSC{Float64}, M::SparseMatrixCSC{Float64}, F0::Vector{Float64}, nodes::Vector{Snode})

    println("Computing eigenvalues with multiple shifts")

    neq = info.neq
    neig = info.neig
    # uneq = info.uneq 

    shifts = [0.013735359608964373 + 7.5057783457993725im, -0.0623943763927399 + 10.323858105215471im, 0.013735359608964373 - 7.5057783457993725im, -0.0623943763927399 - 10.323858105215471im, -0.01495420501414995 - 0im]
    
    DR_all = ComplexF64[]
    VR_all = Matrix{ComplexF64}(undef, neq, 0)
    VL_all = Matrix{ComplexF64}(undef, neq, 0)

    for actuals in shifts
        println("actual shift = ", actuals)

        mat"""
        [$VR_tmp,$DR_tmp] = eigs(-$K,$M,$neig,$actuals);
        $DR_tmp=diag($DR_tmp);
        
        [$VL_tmp,$DL_tmp] = eigs(-transpose($K),transpose($M),$neig,$actuals);
        $DL_tmp=diag($DL_tmp);
        """
        
        append!(DR_all, DR_tmp)
        VR_all = hcat(VR_all, VR_tmp) 
        VL_all = hcat(VL_all, VL_tmp)
    end

    println("Filtering")
    tol = 1e-5 
    indices = Int[]
    
    for i = 1:length(DR_all)
        double = false
        for j in indices
            if abs(DR_all[i] - DR_all[j]) < tol
                double = true
                break
            end
          end
        if !double
            push!(indices, i)
        end
    end

    # Extraction of unique eigenvalues/vector
    DR_unique = DR_all[indices]
    VR_unique = VR_all[:, indices]
    VL_unique = VL_all[:, indices]
    
    num_unique = length(DR_unique)
    
    #normalization
    for i = 1:num_unique
        #cc = transpose(VL_unique[:,i]) * M * VR_unique[:,i]
        
        VR_unique[:,i] /= norm(VR_unique[:,i], Inf)
        VL_unique[:,i] /= norm(VL_unique[:,i], Inf)
    end

    VR_nu = zeros(Float64, neq)
    VR_nu = K \ F0

    println("\nFinal eigenvalue spectrum:")
    for i = 1:num_unique
        println("Mode ", i, ": ", DR_unique[i])
    end

    return DR_unique, VR_unique, VL_unique, VR_nu

end

function eigAB_Uchannel_Mat(K::SparseMatrixCSC{Float64}, M::SparseMatrixCSC{Float64}, F0::Vector{Float64}, nodes::Vector{Snode})

    println("Computing eigenvalues with multiple shifts")

    neq = info.neq
    neig = info.neig
    # uneq = info.uneq 

    shifts = [0.013735359608964373 + 7.5057783457993725im, -0.0623943763927399 + 10.323858105215471im, 0.013735359608964373 - 7.5057783457993725im, -0.0623943763927399 - 10.323858105215471im, -0.01495420501414995 - 0im]
    
    DR_all = ComplexF64[]
    DL_all = ComplexF64[] # MODIFICA 1: Inizializziamo l'array per gli autovalori sinistri
    VR_all = Matrix{ComplexF64}(undef, neq, 0)
    VL_all = Matrix{ComplexF64}(undef, neq, 0)

    for actuals in shifts
        println("actual shift = ", actuals)

        mat"""
        [$VR_tmp,$DR_tmp] = eigs(-$K,$M,$neig,$actuals);
        $DR_tmp=diag($DR_tmp);
        
        [$VL_tmp,$DL_tmp] = eigs(-transpose($K),transpose($M),$neig,$actuals);
        $DL_tmp=diag($DL_tmp);
        """
        
        append!(DR_all, DR_tmp)
        append!(DL_all, DL_tmp) # MODIFICA 1: Salviamo tutti gli autovalori sinistri
        VR_all = hcat(VR_all, VR_tmp) 
        VL_all = hcat(VL_all, VL_tmp)
    end

    println("Filtering")
    tol = 1e-5 
    indices = Int[]
    
    for i = 1:length(DR_all)
        double = false
        for j in indices
            if abs(DR_all[i] - DR_all[j]) < tol
                double = true
                break
            end
          end
        if !double
            push!(indices, i)
        end
    end

    # Extraction of unique eigenvalues/vector
    DR_unique = DR_all[indices]
    VR_unique = VR_all[:, indices]
    
    num_unique = length(DR_unique)
    
    # MODIFICA 2: MATCHING SPETTRALE DESTRO-SINISTRO
    # Inizializziamo VL_unique e lo riempiamo cercando la frequenza corretta
    VL_unique = zeros(ComplexF64, neq, num_unique)
    println("Matching Left and Right eigenvectors...")
    for i = 1:num_unique
        target_eig = DR_unique[i]
        best_idx = argmin(abs.(DL_all .- target_eig))
        VL_unique[:, i] = VL_all[:, best_idx]
    end
    
    # MODIFICA 3: BI-ORTOGONALIZZAZIONE SICURA
    alpha = 100.0 # Fattore di scala (da rimettere come nell'altro codice)
    println("Bi-orthogonalization...")
    for i = 1:num_unique
        # Ancoraggio della fase
        idx_max = argmax(abs.(VR_unique[:, i]))
        VR_unique[:, i] /= VR_unique[idx_max, i]
        
        # Fattore di scala
        VR_unique[:, i] .*= alpha
        
        # Prodotto bi-ortogonale (in Julia transpose() applica la trasposta NON coniugata, che è perfetta)
        cc = transpose(VL_unique[:, i]) * M * VR_unique[:, i]
        
        if abs(cc) < 1e-6
            println("!!! ATTENZIONE !!! Modo $i ha un prodotto quasi nullo: ", abs(cc))
        end
        
        # Normalizzazione
        VL_unique[:, i] /= cc
    end

    VR_nu = zeros(Float64, neq)
    VR_nu = K \ F0

    println("\nFinal eigenvalue spectrum:")
    for i = 1:num_unique
        println("Mode ", i, ": ", DR_unique[i])
    end

    return DR_unique, VR_unique, VL_unique, VR_nu

end

function eigAB_Uchannel_parall2(K::SparseMatrixCSC{Float64}, M::SparseMatrixCSC{Float64}, F0::Vector{Float64}, nodes)

    # 1. TRUCCO ANTI-STALLO: Spegniamo i thread di BLAS per evitare conflitti con i thread di Julia
    LinearAlgebra.BLAS.set_num_threads(1)

    println("Computing eigenvalues via KrylovKit (Pure Julia Multi-Threading)")

    neq = info.neq
    neig = info.neig

    shifts = [0.013735359608964373 + 7.5057783457993725im, -0.0623943763927399 + 10.323858105215471im, 0.013735359608964373 - 7.5057783457993725im, -0.0623943763927399 - 10.323858105215471im, -0.01495420501414995 - 0im]
    n_shifts = length(shifts)
    
    DR_results = Vector{Vector{ComplexF64}}(undef, n_shifts)
    VR_results = Vector{Matrix{ComplexF64}}(undef, n_shifts)
    VL_results = Vector{Matrix{ComplexF64}}(undef, n_shifts)

    println("Converting matrices to ComplexF64...")
    Kc = ComplexF64.(K)
    Mc = ComplexF64.(M)
    Kc_adj = sparse(Kc')
    Mc_adj = sparse(Mc')

    Threads.@threads for i in 1:n_shifts
        actuals = shifts[i]
        println("Thread ", Threads.threadid(), " computing shift = ", actuals)

        # ---------------------------------------------------------
        # AUTOVETTORI DESTRI
        F_R = -Kc - actuals * Mc
        
        println("Thread ", Threads.threadid(), ": Inizio fattorizzazione LU Destra (può richiedere un po')...")
        fact_R = lu(F_R) 
        println("Thread ", Threads.threadid(), ": Fattorizzazione LU Destra COMPLETATA!")
        
        op_R = v -> fact_R \ (Mc * v)
        v0_R = rand(ComplexF64, neq)

        println("Thread ", Threads.threadid(), ": Inizio iterazioni KrylovKit Destra...")
        # 2. TOLLERANZA E MAXITER: Diciamo a KrylovKit di accontentarsi di 1e-6 e di non fare iterazioni infinite
        vals_inv_R, vecs_R, _ = eigsolve(op_R, v0_R, neig, :LM, krylovdim = neig * 2, tol = 1e-6, maxiter = 300)
        println("Thread ", Threads.threadid(), ": Autovalori Destri TROVATI!")

        # ---------------------------------------------------------
        # AUTOVETTORI SINISTRI (Trasposti)
        F_L = -Kc_adj - actuals * Mc_adj
        
        println("Thread ", Threads.threadid(), ": Inizio fattorizzazione LU Sinistra...")
        fact_L = lu(F_L)
        println("Thread ", Threads.threadid(), ": Fattorizzazione LU Sinistra COMPLETATA!")
        
        op_L = v -> fact_L \ (Mc_adj * v)
        v0_L = rand(ComplexF64, neq)

        println("Thread ", Threads.threadid(), ": Inizio iterazioni KrylovKit Sinistra...")
        # Stessa tolleranza qui
        vals_inv_L, vecs_L, _ = eigsolve(op_L, v0_L, neig, :LM, krylovdim = neig * 2, tol = 1e-6, maxiter = 300)
        println("Thread ", Threads.threadid(), ": Autovalori Sinistri TROVATI!")
        
        # ---------------------------------------------------------
        # 3. IL TAGLIO DI SICUREZZA
        # =========================================================
        # Troviamo la dimensione più piccola tra i destri, i sinistri e il numero richiesto
        n_keep = min(length(vals_inv_R), length(vals_inv_L), neig)
        
        println("Thread ", Threads.threadid(), ": Sto per salvare $n_keep autovalori per il cassetto $i.")

        # Applichiamo il limite [1:n_keep] a TUTTE le estrazioni
        DR_tmp = actuals .+ (1 ./ vals_inv_R[1:n_keep])
        VR_tmp = reduce(hcat, vecs_R[1:n_keep])
        VL_tmp = reduce(hcat, vecs_L[1:n_keep])

        # Salvataggio sicuro e di eguale misura nei cassetti
        DR_results[i] = DR_tmp
        VR_results[i] = VR_tmp
        VL_results[i] = VL_tmp

    # ... [IL RESTO DEL CODICE RIMANE IDENTICO, da DR_all = reduce... in poi] ...
    end

    # ---> ASSEMBLAGGIO SERIALE (Sicuro) <---
    DR_all = reduce(vcat, DR_results)
    VR_all = reduce(hcat, VR_results)
    VL_all = reduce(hcat, VL_results)

    println("Filtering...")
    tol = 1e-5 
    indices = Int[]
    
    # [IL FILTRAGGIO RIMANE IDENTICO AL TUO CODICE ORIGINALE]
    for i = 1:length(DR_all)
        double = false
        for j in indices
            if abs(DR_all[i] - DR_all[j]) < tol
                double = true
                break
            end
        end
        if !double
            push!(indices, i)
        end
    end

    DR_unique = DR_all[indices]
    VR_unique = VR_all[:, indices]
    VL_unique = VL_all[:, indices]
    
    num_unique = length(DR_unique)
    
    for i = 1:num_unique
        VR_unique[:,i] /= norm(VR_unique[:,i], Inf)
        VL_unique[:,i] /= norm(VL_unique[:,i], Inf)
    end

    VR_nu = K \ F0

    println("\nFinal eigenvalue spectrum:")
    for i = 1:num_unique
        println("Mode ", i, ": ", DR_unique[i])
    end

    return DR_unique, VR_unique, VL_unique, VR_nu
end

function eigAB_Uchannel_parall3(K::SparseMatrixCSC{Float64}, M::SparseMatrixCSC{Float64}, F0::Vector{Float64}, nodes)

    # TRUCCO ANTI-STALLO: Spegniamo i thread di BLAS per evitare conflitti con i thread di Julia
    LinearAlgebra.BLAS.set_num_threads(1)

    println("Computing eigenvalues via KrylovKit (Pure Julia Multi-Threading) - HIGH PRECISION")

    neq = info.neq
    neig = info.neig

    shifts = [0.013735359608964373 + 7.5057783457993725im, -0.0623943763927399 + 10.323858105215471im, 0.013735359608964373 - 7.5057783457993725im, -0.0623943763927399 - 10.323858105215471im, -0.01495420501414995 - 0im]
    n_shifts = length(shifts)
    
    DR_results = Vector{Vector{ComplexF64}}(undef, n_shifts)
    VR_results = Vector{Matrix{ComplexF64}}(undef, n_shifts)
    VL_results = Vector{Matrix{ComplexF64}}(undef, n_shifts)

    println("Converting matrices to ComplexF64...")
    Kc = ComplexF64.(K)
    Mc = ComplexF64.(M)
    Kc_adj = sparse(Kc')
    Mc_adj = sparse(Mc')

    Threads.@threads for i in 1:n_shifts
        actuals = shifts[i]
        println("Thread ", Threads.threadid(), " computing shift = ", actuals)

        # ---------------------------------------------------------
        # AUTOVETTORI DESTRI E FATTORIZZAZIONE (UNA SOLA VOLTA!)
        F_R = -Kc - actuals * Mc
        fact_R = lu(F_R)  # <-- Questo costa tantissimo, lo facciamo una volta sola
        op_R = v -> fact_R \ (Mc * v)
        v0_R = rand(ComplexF64, neq)

        vals_inv_R, vecs_R, _ = eigsolve(op_R, v0_R, neig, :LM, krylovdim = neig * 2, tol = 1e-12, maxiter = 500)

        # ---------------------------------------------------------
        # AUTOVETTORI SINISTRI (Sfruttiamo la LU già fatta!)
        # Non ricalcoliamo la LU. Usiamo fact_R' (trasposta coniugata) che è istantaneo!
        op_L = v -> fact_R' \ (Mc_adj * v)
        v0_L = rand(ComplexF64, neq)

        vals_inv_L, vecs_L, _ = eigsolve(op_L, v0_L, neig, :LM, krylovdim = neig * 2, tol = 1e-12, maxiter = 500)
        # ---------------------------------------------------------
        # IL TAGLIO DI SICUREZZA
        n_keep = min(length(vals_inv_R), length(vals_inv_L), neig)
        
        DR_tmp = actuals .+ (1 ./ vals_inv_R[1:n_keep])
        VR_tmp = reduce(hcat, vecs_R[1:n_keep])
        VL_tmp = reduce(hcat, vecs_L[1:n_keep])

        DR_results[i] = DR_tmp
        VR_results[i] = VR_tmp
        VL_results[i] = VL_tmp
    end

    # ---> ASSEMBLAGGIO SERIALE <---
    DR_all = reduce(vcat, DR_results)
    VR_all = reduce(hcat, VR_results)
    VL_all = reduce(hcat, VL_results)

    println("Filtering...")
    tol_filter = 1e-5 
    indices = Int[]
    
    for i = 1:length(DR_all)
        double = false
        for j in indices
            if abs(DR_all[i] - DR_all[j]) < tol_filter
                double = true
                break
            end
        end
        if !double
            push!(indices, i)
        end
    end

    DR_unique = DR_all[indices]
    VR_unique = VR_all[:, indices]
    VL_unique = VL_all[:, indices]
    
    num_unique = length(DR_unique)
    
    # =========================================================
    # MODIFICA 2: FISSAGGIO ASSOLUTO DELLA FASE E MAGNITUDO
    # =========================================================
    for i = 1:num_unique
        # Per gli autovettori Destri: trova la posizione del valore assoluto massimo
        idx_max_R = argmax(abs.(VR_unique[:, i]))
        # Dividi tutto il vettore per QUEL numero complesso (fissa ampiezza e orientamento)
        VR_unique[:, i] /= VR_unique[idx_max_R, i]
        
        # Per gli autovettori Sinistri
        idx_max_L = argmax(abs.(VL_unique[:, i]))
        VL_unique[:, i] /= VL_unique[idx_max_L, i]
    end

    VR_nu = K \ F0

    println("\nFinal eigenvalue spectrum:")
    for i = 1:num_unique
        println("Mode ", i, ": ", DR_unique[i])
    end

    return DR_unique, VR_unique, VL_unique, VR_nu
end

function eigAB_Uchannel_parall4(K::SparseMatrixCSC{Float64}, M::SparseMatrixCSC{Float64}, F0::Vector{Float64}, nodes)

    # TRUCCO ANTI-STALLO: Spegniamo i thread di BLAS per evitare conflitti con i thread di Julia
    LinearAlgebra.BLAS.set_num_threads(1)

    println("Computing eigenvalues via KrylovKit (Pure Julia Multi-Threading) - HIGH PRECISION")

    neq = info.neq
    neig = info.neig

    shifts = [0.013735359608964373 + 7.5057783457993725im, -0.0623943763927399 + 10.323858105215471im, 0.013735359608964373 - 7.5057783457993725im, -0.0623943763927399 - 10.323858105215471im, -0.01495420501414995 - 0im]
    n_shifts = length(shifts)
    
    DR_results = Vector{Vector{ComplexF64}}(undef, n_shifts)
    VR_results = Vector{Matrix{ComplexF64}}(undef, n_shifts)
    VL_results = Vector{Matrix{ComplexF64}}(undef, n_shifts)

    println("Converting matrices to ComplexF64...")
    Kc = ComplexF64.(K)
    Mc = ComplexF64.(M)
    Kc_adj = sparse(Kc')
    Mc_adj = sparse(Mc')

    Threads.@threads for i in 1:n_shifts
        actuals = shifts[i]
        println("Thread ", Threads.threadid(), " computing shift = ", actuals)

        # ---------------------------------------------------------
        # AUTOVETTORI DESTRI E FATTORIZZAZIONE (UNA SOLA VOLTA!)
        F_R = -Kc - actuals * Mc
        fact_R = lu(F_R)  # <-- Questo costa tantissimo, lo facciamo una volta sola
        op_R = v -> fact_R \ (Mc * v)
        v0_R = rand(ComplexF64, neq)

        vals_inv_R, vecs_R, _ = eigsolve(op_R, v0_R, neig, :LM, krylovdim = neig * 2, tol = 1e-12, maxiter = 500)

        # ---------------------------------------------------------
        # AUTOVETTORI SINISTRI (Sfruttiamo la LU già fatta!)
        # Non ricalcoliamo la LU. Usiamo fact_R' (trasposta coniugata) che è istantaneo!
        op_L = v -> fact_R' \ (Mc_adj * v)
        v0_L = rand(ComplexF64, neq)

        vals_inv_L, vecs_L, _ = eigsolve(op_L, v0_L, neig, :LM, krylovdim = neig * 2, tol = 1e-12, maxiter = 500)
        # ---------------------------------------------------------
        # IL TAGLIO DI SICUREZZA
        n_keep = min(length(vals_inv_R), length(vals_inv_L), neig)
        
        DR_tmp = actuals .+ (1 ./ vals_inv_R[1:n_keep])
        VR_tmp = reduce(hcat, vecs_R[1:n_keep])
        VL_tmp = reduce(hcat, vecs_L[1:n_keep])

        DR_results[i] = DR_tmp
        VR_results[i] = VR_tmp
        VL_results[i] = VL_tmp
    end

    # ---> ASSEMBLAGGIO SERIALE <---
    DR_all = reduce(vcat, DR_results)
    VR_all = reduce(hcat, VR_results)
    VL_all = reduce(hcat, VL_results)

    println("Filtering...")
    tol_filter = 1e-5 
    indices = Int[]
    
    for i = 1:length(DR_all)
        double = false
        for j in indices
            if abs(DR_all[i] - DR_all[j]) < tol_filter
                double = true
                break
            end
        end
        if !double
            push!(indices, i)
        end
    end

    DR_unique = DR_all[indices]
    VR_unique = VR_all[:, indices]
    VL_unique = VL_all[:, indices]
    
    num_unique = length(DR_unique)
    
    # =========================================================
    # MODIFICA 2: FISSAGGIO ASSOLUTO DELLA FASE E MAGNITUDO
    # =========================================================
    for i = 1:num_unique
        # Per gli autovettori Destri: trova la posizione del valore assoluto massimo
        idx_max_R = argmax(abs.(VR_unique[:, i]))
        # Dividi tutto il vettore per QUEL numero complesso (fissa ampiezza e orientamento)
        VR_unique[:, i] /= VR_unique[idx_max_R, i]
        
        # Per gli autovettori Sinistri
        idx_max_L = argmax(abs.(VL_unique[:, i]))
        VL_unique[:, i] /= VL_unique[idx_max_L, i]
    end

    VR_nu = K \ F0

    println("\nFinal eigenvalue spectrum:")
    for i = 1:num_unique
        println("Mode ", i, ": ", DR_unique[i])
    end

    return DR_unique, VR_unique, VL_unique, VR_nu
end

function eigAB_Uchannel_parall5(K::SparseMatrixCSC{Float64}, M::SparseMatrixCSC{Float64}, F0::Vector{Float64}, nodes)

    # TRUCCO ANTI-STALLO: Spegniamo i thread di BLAS per evitare conflitti con i thread di Julia
    LinearAlgebra.BLAS.set_num_threads(1)

    println("Computing eigenvalues via KrylovKit (Pure Julia Multi-Threading) - HIGH PRECISION")

    neq = info.neq
    neig = info.neig

    shifts = [0.013735359608964373 + 7.5057783457993725im, -0.0623943763927399 + 10.323858105215471im, 0.013735359608964373 - 7.5057783457993725im, -0.0623943763927399 - 10.323858105215471im, -0.01495420501414995 - 0im]
    n_shifts = length(shifts)
    
    DR_results = Vector{Vector{ComplexF64}}(undef, n_shifts)
    VR_results = Vector{Matrix{ComplexF64}}(undef, n_shifts)
    VL_results = Vector{Matrix{ComplexF64}}(undef, n_shifts)

    println("Converting matrices to ComplexF64...")
    Kc = ComplexF64.(K)
    Mc = ComplexF64.(M)
    Kc_adj = sparse(Kc')
    Mc_adj = sparse(Mc')

    Threads.@threads for i in 1:n_shifts
        actuals = shifts[i]
        println("Thread ", Threads.threadid(), " computing shift = ", actuals)

        # ---------------------------------------------------------
        # AUTOVETTORI DESTRI E FATTORIZZAZIONE (UNA SOLA VOLTA!)
        F_R = -Kc - actuals * Mc
        fact_R = lu(F_R)  # <-- Questo costa tantissimo, lo facciamo una volta sola
        op_R = v -> fact_R \ (Mc * v)
        v0_R = rand(ComplexF64, neq)

        vals_inv_R, vecs_R, _ = eigsolve(op_R, v0_R, neig, :LM, krylovdim = neig * 2, tol = 1e-12, maxiter = 500)

        # ---------------------------------------------------------
        # AUTOVETTORI SINISTRI (Sfruttiamo la LU già fatta!)
        # Non ricalcoliamo la LU. Usiamo fact_R' (trasposta coniugata) che è istantaneo!
        op_L = v -> fact_R' \ (Mc_adj * v)
        v0_L = rand(ComplexF64, neq)

        vals_inv_L, vecs_L, _ = eigsolve(op_L, v0_L, neig, :LM, krylovdim = neig * 2, tol = 1e-12, maxiter = 500)
        # ---------------------------------------------------------
        # IL TAGLIO DI SICUREZZA
        n_keep = min(length(vals_inv_R), length(vals_inv_L), neig)
        
        DR_tmp = actuals .+ (1 ./ vals_inv_R[1:n_keep])
        VR_tmp = reduce(hcat, vecs_R[1:n_keep])
        VL_tmp = reduce(hcat, vecs_L[1:n_keep])

        DR_results[i] = DR_tmp
        VR_results[i] = VR_tmp
        VL_results[i] = VL_tmp
    end

    # ---> ASSEMBLAGGIO SERIALE <---
    DR_all = reduce(vcat, DR_results)
    VR_all = reduce(hcat, VR_results)
    VL_all = reduce(hcat, VL_results)

    println("Filtering...")
    tol_filter = 1e-5 
    indices = Int[]
    
    for i = 1:length(DR_all)
        double = false
        for j in indices
            if abs(DR_all[i] - DR_all[j]) < tol_filter
                double = true
                break
            end
        end
        if !double
            push!(indices, i)
        end
    end

    DR_unique = DR_all[indices]
    VR_unique = VR_all[:, indices]
    VL_unique = VL_all[:, indices]
    
    num_unique = length(DR_unique)
    
    # =========================================================
    # MODIFICA DEFINITIVA: Ancoraggio Fase + Test Ampiezza + Bi-ortogonalità
    # =========================================================
    
    # FATTORE DI TEST: Imposta a 1.0 per la run standard.
    # Usa 100.0 o 0.01 per valutare l'impatto dei termini non lineari nel DPIM.
    alpha = 100

    for i = 1:num_unique
        # 1. ANCORAGGIO DELLA FASE SUL VETTORE DESTRO
        idx_max_R = argmax(abs.(VR_unique[:, i]))
        VR_unique[:, i] /= VR_unique[idx_max_R, i]
        
        # 2. APPLICAZIONE DEL FATTORE DI TEST
        VR_unique[:, i] .*= alpha
        
        # 3. CALCOLO DELLA BI-ORTOGONALITÀ (tramite Matrice di Massa)
        cc = transpose(VL_unique[:, i]) * M * VR_unique[:, i]
        
        # Controllo: se cc è minuscolo, i modi sono disallineati!
        if abs(cc) < 1e-8
            println("!!! ATTENZIONE !!! Modo $i ha un prodotto bi-ortogonale quasi nullo: ", abs(cc))
        end
        
        # 4. NORMALIZZAZIONE DIPENDENTE DEL VETTORE SINISTRO
        VL_unique[:, i] /= cc
    end

    VR_nu = K \ F0

    println("\nFinal eigenvalue spectrum:")
    for i = 1:num_unique
        println("Mode ", i, ": ", DR_unique[i])
    end

    return DR_unique, VR_unique, VL_unique, VR_nu
end

function eigAB_Uchannel_parall6(K::SparseMatrixCSC{Float64}, M::SparseMatrixCSC{Float64}, F0::Vector{Float64}, nodes)

    # TRUCCO ANTI-STALLO: Spegniamo i thread di BLAS per evitare conflitti con i thread di Julia
    LinearAlgebra.BLAS.set_num_threads(1)

    println("Computing eigenvalues via KrylovKit (Pure Julia Multi-Threading) - HIGH PRECISION")

    neq = info.neq
    neig = info.neig

    shifts = [0.013735359608964373 + 7.5057783457993725im, -0.0623943763927399 + 10.323858105215471im, 0.013735359608964373 - 7.5057783457993725im, -0.0623943763927399 - 10.323858105215471im, -0.01495420501414995 - 0im]
    n_shifts = length(shifts)
    
    DR_results = Vector{Vector{ComplexF64}}(undef, n_shifts)
    VR_results = Vector{Matrix{ComplexF64}}(undef, n_shifts)
    VL_results = Vector{Matrix{ComplexF64}}(undef, n_shifts)

    println("Converting matrices to ComplexF64...")
    Kc = ComplexF64.(K)
    Mc = ComplexF64.(M)
    
    # ---------------------------------------------------------
    # MODIFICA 1: Usiamo transpose() invece di ' per evitare 
    # di applicare il complesso coniugato alle matrici
    # ---------------------------------------------------------
    Kc_T = transpose(Kc)
    Mc_T = transpose(Mc)

    Threads.@threads for i in 1:n_shifts
        actuals = shifts[i]
        println("Thread ", Threads.threadid(), " computing shift = ", actuals)

        # ---------------------------------------------------------
        # AUTOVETTORI DESTRI E FATTORIZZAZIONE (UNA SOLA VOLTA!)
        F_R = -Kc - actuals * Mc
        fact_R = lu(F_R)  # <-- Questo costa tantissimo, lo facciamo una volta sola
        op_R = v -> fact_R \ (Mc * v)
        v0_R = rand(ComplexF64, neq)

        vals_inv_R, vecs_R, _ = eigsolve(op_R, v0_R, neig, :LM, krylovdim = neig * 2, tol = 1e-12, maxiter = 500)

        # ---------------------------------------------------------
        # AUTOVETTORI SINISTRI (Sfruttiamo la LU già fatta!)
        # MODIFICA 2: Usiamo transpose(fact_R) invece di fact_R'
        # ---------------------------------------------------------
        op_L = v -> transpose(fact_R) \ (Mc_T * v)
        v0_L = rand(ComplexF64, neq)

        vals_inv_L, vecs_L, _ = eigsolve(op_L, v0_L, neig, :LM, krylovdim = neig * 2, tol = 1e-12, maxiter = 500)
        
        # ---------------------------------------------------------
        # IL TAGLIO DI SICUREZZA
        n_keep = min(length(vals_inv_R), length(vals_inv_L), neig)
        
        DR_tmp = actuals .+ (1 ./ vals_inv_R[1:n_keep])
        VR_tmp = reduce(hcat, vecs_R[1:n_keep])
        VL_tmp = reduce(hcat, vecs_L[1:n_keep])

        DR_results[i] = DR_tmp
        VR_results[i] = VR_tmp
        VL_results[i] = VL_tmp
    end

    # ---> ASSEMBLAGGIO SERIALE <---
    DR_all = reduce(vcat, DR_results)
    VR_all = reduce(hcat, VR_results)
    VL_all = reduce(hcat, VL_results)

    println("Filtering...")
    tol_filter = 1e-5 
    indices = Int[]
    
    for i = 1:length(DR_all)
        double = false
        for j in indices
            if abs(DR_all[i] - DR_all[j]) < tol_filter
                double = true
                break
            end
        end
        if !double
            push!(indices, i)
        end
    end

    DR_unique = DR_all[indices]
    VR_unique = VR_all[:, indices]
    VL_unique = VL_all[:, indices]
    
    num_unique = length(DR_unique)
    
    # =========================================================
    # MODIFICA DEFINITIVA: Ancoraggio Fase + Test Ampiezza + Bi-ortogonalità
    # =========================================================
    
    # FATTORE DI TEST: Imposta a 1.0 per la run standard.
    # Usa 100.0 o 0.01 per valutare l'impatto dei termini non lineari nel DPIM.
    alpha = 100

    for i = 1:num_unique
        # 1. ANCORAGGIO DELLA FASE SUL VETTORE DESTRO
        idx_max_R = argmax(abs.(VR_unique[:, i]))
        VR_unique[:, i] /= VR_unique[idx_max_R, i]
        
        # 2. APPLICAZIONE DEL FATTORE DI TEST
        VR_unique[:, i] .*= alpha
        
        # 3. CALCOLO DELLA BI-ORTOGONALITÀ (tramite Matrice di Massa)
        cc = transpose(VL_unique[:, i]) * M * VR_unique[:, i]
        
        # Controllo: se cc è minuscolo, i modi sono disallineati!
        if abs(cc) < 1e-8
            println("!!! ATTENZIONE !!! Modo $i ha un prodotto bi-ortogonale quasi nullo: ", abs(cc))
        end
        
        # 4. NORMALIZZAZIONE DIPENDENTE DEL VETTORE SINISTRO
        VL_unique[:, i] /= cc
    end

    VR_nu = K \ F0

    println("\nFinal eigenvalue spectrum:")
    for i = 1:num_unique
        println("Mode ", i, ": ", DR_unique[i])
    end

    return DR_unique, VR_unique, VL_unique, VR_nu
end

function eigAB_Uchannel_parall7(K::SparseMatrixCSC{Float64}, M::SparseMatrixCSC{Float64}, F0::Vector{Float64}, nodes)

    # Spegniamo i thread di BLAS per evitare conflitti con i thread di Julia
    LinearAlgebra.BLAS.set_num_threads(1)

    println("Computing eigenvalues via KrylovKit - MATCHED BI-ORTHOGONALIZATION")

    neq = info.neq
    neig = info.neig

    shifts = [0.013735359608964373 + 7.5057783457993725im, -0.0623943763927399 + 10.323858105215471im, 0.013735359608964373 - 7.5057783457993725im, -0.0623943763927399 - 10.323858105215471im, -0.01495420501414995 - 0im]
    n_shifts = length(shifts)
    
    DR_results = Vector{Vector{ComplexF64}}(undef, n_shifts)
    DL_results = Vector{Vector{ComplexF64}}(undef, n_shifts) # Memorizziamo gli autovalori sinistri per il matching
    VR_results = Vector{Matrix{ComplexF64}}(undef, n_shifts)
    VL_results = Vector{Matrix{ComplexF64}}(undef, n_shifts)

    println("Converting matrices to ComplexF64...")
    Kc = ComplexF64.(K)
    Mc = ComplexF64.(M)
    
    Kc_T = transpose(Kc)
    Mc_T = transpose(Mc)

    Threads.@threads for i in 1:n_shifts
        actuals = shifts[i]
        println("Thread ", Threads.threadid(), " computing shift = ", actuals)

        # ---------------------------------------------------------
        # AUTOVETTORI DESTRI E FATTORIZZAZIONE
        F_R = -Kc - actuals * Mc
        fact_R = lu(F_R)  
        op_R = v -> fact_R \ (Mc * v)
        v0_R = rand(ComplexF64, neq)

        vals_inv_R, vecs_R, _ = eigsolve(op_R, v0_R, neig, :LM, krylovdim = neig * 2, tol = 1e-12, maxiter = 500)

        # ---------------------------------------------------------
        # AUTOVETTORI SINISTRI (Stessa LU!)
        # ---------------------------------------------------------
        op_L = v -> transpose(fact_R) \ (Mc_T * v)
        v0_L = rand(ComplexF64, neq)

        vals_inv_L, vecs_L, _ = eigsolve(op_L, v0_L, neig, :LM, krylovdim = neig * 2, tol = 1e-12, maxiter = 500)
        
        n_keep = min(length(vals_inv_R), length(vals_inv_L), neig)
        
        # Ricostruzione coerente degli autovalori per entrambi i lati
        DR_tmp = actuals .+ (1 ./ vals_inv_R[1:n_keep])
        DL_tmp = actuals .+ (1 ./ vals_inv_L[1:n_keep])
        
        VR_tmp = reduce(hcat, vecs_R[1:n_keep])
        VL_tmp = reduce(hcat, vecs_L[1:n_keep])

        DR_results[i] = DR_tmp
        DL_results[i] = DL_tmp
        VR_results[i] = VR_tmp
        VL_results[i] = VL_tmp
    end

    # ---> ASSEMBLAGGIO SERIALE <---
    DR_all = reduce(vcat, DR_results)
    DL_all = reduce(vcat, DL_results)
    VR_all = reduce(hcat, VR_results)
    VL_all = reduce(hcat, VL_results)

    println("Filtering duplicates...")
    tol_filter = 1e-5 
    indices = Int[]
    
    for i = 1:length(DR_all)
        double = false
        for j in indices
            if abs(DR_all[i] - DR_all[j]) < tol_filter
                double = true
                break
            end
        end
        if !double
            push!(indices, i)
        end
    end

    DR_unique = DR_all[indices]
    VR_unique = VR_all[:, indices]
    
    num_unique = length(DR_unique)
    
    # Pre-allochiamo la matrice dei sinistri unici che andremo ad accoppiare a quelli destri
    VL_unique = zeros(ComplexF64, neq, num_unique)
    
    # =========================================================
    # ALGORITMO DI MATCHING SPETTRALE DESTRO-SINISTRO
    # =========================================================
    println("Matching Left and Right eigenvectors...")
    for i = 1:num_unique
        target_eig = DR_unique[i]
        
        # Cerchiamo nell'intero dataset dei sinistri (DL_all) quello più vicino a target_eig
        best_idx = argmin([abs(dl - target_eig) for dl in DL_all])
        
        # Associamo il rispettivo vettore sinistro salvandolo nella posizione corretta
        VL_unique[:, i] = VL_all[:, best_idx]
    end
    
    # =========================================================
    # BI-ORTOGONALIZZAZIONE SICURA (Sulle coppie corrette)
    # =========================================================
    alpha = 100# Mantenuto per scalare i termini non lineari nel DPIM come desiderato

    for i = 1:num_unique
        # 1. Ancoraggio della fase sul vettore destro
        idx_max_R = argmax(abs.(VR_unique[:, i]))
        VR_unique[:, i] /= VR_unique[idx_max_R, i]
        
        # 2. Applicazione del fattore di test
        VR_unique[:, i] .*= alpha
        
        # 3. Calcolo del prodotto bi-ortogonale (ora sicuro perché i vettori sono accoppiati)
        cc = transpose(VL_unique[:, i]) * M * VR_unique[:, i]
        
        if abs(cc) < 1e-6
            println("!!! ATTENZIONE !!! Modo $i ha ancora un prodotto quasi nullo. Verifica lo shift numerico.")
        end
        
        # 4. Normalizzazione del sinistro per garantire V_L^T * M * V_R = 1
        VL_unique[:, i] /= cc
    end

    VR_nu = K \ F0

    println("\nFinal matched eigenvalue spectrum:")
    for i = 1:num_unique
        println("Mode ", i, ": ", DR_unique[i])
    end

    return DR_unique, VR_unique, VL_unique, VR_nu
end

function eigAB_Uchannel_parall8(K::SparseMatrixCSC{Float64}, M::SparseMatrixCSC{Float64}, F0::Vector{Float64}, nodes)

    # Spegniamo i thread di BLAS per evitare conflitti con i thread di Julia
    LinearAlgebra.BLAS.set_num_threads(1)

    println("Computing eigenvalues via KrylovKit - RIGHT MODES ONLY")

    neq = info.neq
    neig = info.neig

    # Aggiunto uno shift reale-vicino allo zero per aiutare a catturare il modo risonante 
    # (se lo inserisci dinamicamente dal main, assicurati che ci sia uno shift simile a questo)
    shifts = [0.013735359608964373 + 7.5057783457993725im, -0.0623943763927399 + 10.323858105215471im, 0.013735359608964373 - 7.5057783457993725im, -0.0623943763927399 - 10.323858105215471im, -0.01495420501414995 - 0im]
    n_shifts = length(shifts)
    
    DR_results = Vector{Vector{ComplexF64}}(undef, n_shifts)
    VR_results = Vector{Matrix{ComplexF64}}(undef, n_shifts)

    println("Converting matrices to ComplexF64...")
    Kc = ComplexF64.(K)
    Mc = ComplexF64.(M)
    
    Threads.@threads for i in 1:n_shifts
        actuals = shifts[i]
        println("Thread ", Threads.threadid(), " computing shift = ", actuals)

        # ---------------------------------------------------------
        # AUTOVETTORI DESTRI E FATTORIZZAZIONE
        # ---------------------------------------------------------
        F_R = -Kc - actuals * Mc
        fact_R = lu(F_R)  
        op_R = v -> fact_R \ (Mc * v)
        v0_R = rand(ComplexF64, neq)

        vals_inv_R, vecs_R, _ = eigsolve(op_R, v0_R, neig, :LM, krylovdim = neig * 2, tol = 1e-12, maxiter = 500)

        n_keep = min(length(vals_inv_R), neig)
        
        # Ricostruzione coerente degli autovalori destri
        DR_tmp = actuals .+ (1 ./ vals_inv_R[1:n_keep])
        VR_tmp = reduce(hcat, vecs_R[1:n_keep])

        DR_results[i] = DR_tmp
        VR_results[i] = VR_tmp
    end

    # ---> ASSEMBLAGGIO SERIALE <---
    DR_all = reduce(vcat, DR_results)
    VR_all = reduce(hcat, VR_results)

    println("Filtering duplicates...")
    tol_filter = 1e-5 
    indices = Int[]
    
    for i = 1:length(DR_all)
        double = false
        for j in indices
            if abs(DR_all[i] - DR_all[j]) < tol_filter
                double = true
                break
            end
        end
        if !double
            push!(indices, i)
        end
    end

    DR_unique = DR_all[indices]
    VR_unique = VR_all[:, indices]
    
    num_unique = length(DR_unique)
    
    # Pre-allochiamo la matrice dei sinistri esatti
    VL_unique = zeros(ComplexF64, neq, num_unique)
    
   # =========================================================
    # CALCOLO INFALLIBILE DEI MODI AGGIUNTI (CON TEST DI CONVERGENZA)
    # =========================================================
    println("Computing EXACT Left Eigenvectors and Testing Convergence...")
    
    Kc_T = transpose(Kc)
    Mc_T = transpose(Mc)
    
    for i = 1:num_unique
        lambda = DR_unique[i]
        
        # --- TEST 1: Residuo del Modo Destro ---
        # Verifichiamo se KrylovKit ha davvero fatto convergere questo modo
        res_vector = Kc * VR_unique[:, i] + lambda * Mc * VR_unique[:, i]
        # Normalizziamo il residuo rispetto alla norma dell'autovettore
        residuo_R = norm(res_vector) / norm(VR_unique[:, i])
        
        # --- TEST 2: Iterazione Inversa e Amplificazione ---
        F_adj = Kc_T + lambda * Mc_T
        rand_vec = rand(ComplexF64, neq)
        norm_rand = norm(rand_vec)
        
        u_left = F_adj \ rand_vec
        norm_u = norm(u_left)
        
        amplificazione = norm_u / norm_rand
        
        # --- STAMPA DELLA DIAGNOSI ---
        println("\n--- Modo $i ---")
        println("  Autovalore     : $(real(lambda)) + $(imag(lambda))i")
        println("  Residuo Destro : ", residuo_R, (residuo_R > 1e-4 ? "  <-- ATTENZIONE: Non a convergenza!" : "  (OK)"))
        println("  Amplificazione : ", amplificazione, (amplificazione < 1e5 ? "  <-- ATTENZIONE: Matrice non singolare!" : "  (OK)"))
        
        VL_unique[:, i] = u_left
    end
    # =========================================================
    # BI-ORTOGONALIZZAZIONE SICURA (Sulle coppie matematicamente esatte)
    # =========================================================
    alpha = 100 # Mantenuto per scalare i termini non lineari nel DPIM come desiderato
    println("Bi-orthogonalizing paired modes...")

    for i = 1:num_unique
        # 1. Ancoraggio della fase sul vettore destro
        idx_max_R = argmax(abs.(VR_unique[:, i]))
        VR_unique[:, i] /= VR_unique[idx_max_R, i]
        
        # 2. Applicazione del fattore di test
        VR_unique[:, i] .*= alpha
        
        # 3. Calcolo del prodotto bi-ortogonale (Trasposta SEMPLICE)
        cc = transpose(VL_unique[:, i]) * M * VR_unique[:, i]
        
        if abs(cc) < 1e-8
            println("!!! ATTENZIONE !!! Modo $i ha cc = $(abs(cc)). Potrebbe essere un autovalore numericamente instabile.")
        end
        
        # 4. Normalizzazione del sinistro per garantire V_L^T * M * V_R = 1
        VL_unique[:, i] /= cc
    end

    VR_nu = K \ F0

    println("\nFinal matched eigenvalue spectrum:")
    for i = 1:num_unique
        println("Mode ", i, ": ", DR_unique[i])
    end

    return DR_unique, VR_unique, VL_unique, VR_nu
end