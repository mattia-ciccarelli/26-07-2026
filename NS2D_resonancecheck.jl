# =================================================================
# SCRIPT ANALISI RISONANZE (POINCARÉ-DULAC)
# =================================================================

# -----------------------------------------------------------------
# 1. IMPOSTAZIONI MANUALI (MODIFICA QUI!)
# -----------------------------------------------------------------
FILE_AUTOVALORI = "/scratch/home/mattia.ciccarelli/projects/fine_mesh/trackeig/Re4400/eigenfrequencies.txt"

# Inserisci qui dentro gli indici (le righe) dei tuoi Master modes
MASTER_MODES = [201, 554] 

# Inserisci qui dentro gli indici dei tuoi Slave modes. 
# Puoi scriverli a mano: [3, 4, 5, 6] 
# Oppure usare un range se sono tanti: collect(3:50) oppure 1:715
SLAVE_MODES = setdiff(1:706, MASTER_MODES)

# Quanti risultati vuoi vedere a schermo per ogni ordine?
TOP_N = 5 


# =================================================================
# NON MODIFICARE SOTTO QUESTA LINEA
# =================================================================

function check_resonances(file_path, masters, slaves, top_n)
    
    # Determina il percorso per il file di output nella stessa cartella degli autovalori
    cartella_output = dirname(file_path)
    file_output = joinpath(cartella_output, "resonance_results.txt")
    
    # Apre il file in modalità scrittura ("w")
    open(file_output, "w") do io
        
        # Helper function: stampa a schermo e scrive nel file contemporaneamente
        function print_both(msg="")
            println(msg)       # Stampa a schermo (console)
            println(io, msg)   # Scrive sul file txt
        end

        print_both("file: $file_path ...")
        if !isfile(file_path)
            print_both("ERROR: file does not exist.")
            return
        end

        eigen_array = ComplexF64[]
        for line in readlines(file_path)
            line = strip(line)
            if !isempty(line)
                push!(eigen_array, ComplexF64(eval(Meta.parse(line))))
            end
        end
        
        n_slaves = length(slaves)
        if n_slaves == 0
            slaves = setdiff(1:length(eigen_array), masters)
            n_slaves = length(slaves)
        end
        
        print_both("Found $(length(eigen_array)) autovalori totali.")
        print_both("Start calculation for $(length(masters)) Master e $n_slaves Slave.\n")

        for master_idx in masters
            sigma_master = eigen_array[master_idx]
            abs_master = abs(sigma_master) # Serve per il calcolo relativo
            
            print_both("=========================================================")
            print_both(" MASTER MODE [$master_idx]: $(round(sigma_master, digits=6))")
            print_both("=========================================================")

            res_order2 = []
            res_order3 = []

            # ---------------------------------------------------------
            # ORDINE 2
            # ---------------------------------------------------------
            for idx1 in 1:n_slaves
                for idx2 in idx1:n_slaves
                    i = slaves[idx1]
                    j = slaves[idx2]
                    
                    sum_val = eigen_array[i] + eigen_array[j]
                    
                    # 1. Scarto complesso puro (Master - Somma)
                    diff_complex = sigma_master - sum_val
                    
                    # 2. Errore Relativo ( |Master - Somma| / |Master| )
                    dist_rel = abs(diff_complex) / abs_master
                    
                    if i == j
                        formula = "2*σ_{$i}"
                    else
                        formula = "1*σ_{$i} + 1*σ_{$j}"
                    end
                    
                    push!(res_order2, (dist_rel, diff_complex, formula, sum_val))
                end
            end

            # ---------------------------------------------------------
            # ORDINE 3
            # ---------------------------------------------------------
            for idx1 in 1:n_slaves
                for idx2 in idx1:n_slaves
                    for idx3 in idx2:n_slaves
                        i = slaves[idx1]
                        j = slaves[idx2]
                        k = slaves[idx3]
                        
                        sum_val = eigen_array[i] + eigen_array[j] + eigen_array[k]
                        
                        diff_complex = sigma_master - sum_val
                        dist_rel = abs(diff_complex) / abs_master
                        
                        if i == j && j == k
                            formula = "3*σ_{$i}"
                        elseif i == j
                            formula = "2*σ_{$i} + 1*σ_{$k}"
                        elseif j == k
                            formula = "1*σ_{$i} + 2*σ_{$j}"
                        else
                            formula = "1*σ_{$i} + 1*σ_{$j} + 1*σ_{$k}"
                        end
                        
                        push!(res_order3, (dist_rel, diff_complex, formula, sum_val))
                    end
                end
            end

            # Ordiniamo in base al VALORE RELATIVO (x[1] è dist_rel, che è un numero reale positivo)
            sort!(res_order2, by = x -> x[1])
            sort!(res_order3, by = x -> x[1])

            # ---------------------------------------------------------
            # STAMPA RISULTATI
            # ---------------------------------------------------------
            print_both("---> TOP $top_n COMBINATION (ORDER 2) <---")
            for r in 1:min(top_n, length(res_order2))
                d_rel, d_comp, f, s_sum = res_order2[r]
                # Stampiamo lo scarto complesso E l'errore relativo in percentuale
                perc = round(d_rel * 100, digits=4)
                print_both("Err Relativ: $perc% | Δ(M-S): $(round(d_comp, digits=6)) | Comb: $f")
            end

            print_both("\n---> TOP $top_n COMBINATION (ORDER 3) <---")
            for r in 1:min(top_n, length(res_order3))
                d_rel, d_comp, f, s_sum = res_order3[r]
                perc = round(d_rel * 100, digits=4)
                print_both("Err Relativ: $perc% | Δ(M-S): $(round(d_comp, digits=6)) | Comb: $f")
            end
            print_both("\n")
        end
    end # La chiusura del blocco "do" salva e chiude il file in automatico
    
    # Conferma finale solo a schermo
    println("✅ Risultati salvati con successo in:\n$file_output")
end


function check_resonances_ssm(file_path, masters, slaves, top_n)
    
    cartella_output = dirname(file_path)
    file_output = joinpath(cartella_output, "resonance_results_SSM.txt")
    
    open(file_output, "w") do io
        
        function print_both(msg="")
            println(msg)
            println(io, msg)
        end

        print_both("file: $file_path ...")
        if !isfile(file_path)
            print_both("ERROR: file does not exist.")
            return
        end

        eigen_array = ComplexF64[]
        for line in readlines(file_path)
            line = strip(line)
            if !isempty(line)
                push!(eigen_array, ComplexF64(eval(Meta.parse(line))))
            end
        end
        
        # Filtriamo per assicurarci che i master non siano nella lista degli slave da controllare
        slaves_filtered = filter(x -> !(x in masters), slaves)
        n_slaves = length(slaves_filtered)
        
        print_both("Found $(length(eigen_array)) autovalori totali.")
        print_both("Start calculation per $(length(masters)) Master e $n_slaves Slave.\n")

        # Prepariamo gli array per salvare i risultati (Distanza, Diff_Complessa, Formula, Indice_Slave)
        res_order2 = []
        res_order3 = []
        res_order4 = [] # Aggiunto ordine 4 perché essenziale per vedere il 4*alpha

        # Valore di riferimento per l'errore relativo (es. il modulo del primo master)
        abs_master_ref = abs(eigen_array[masters[1]])

        #print_both("=========================================================")
        #print_both(" ORDER 2 RESONANCE")
       # print_both("=========================================================")

        # ---------------------------------------------------------
        # ORDINE 2
        # ---------------------------------------------------------
        for m1 in 1:length(masters)
            for m2 in m1:length(masters)
                idx_m1 = masters[m1]
                idx_m2 = masters[m2]
                
                # Questa è la "spinta" della combinazione non lineare dei Master
                sum_masters = eigen_array[idx_m1] + eigen_array[idx_m2]
                
                # Come è formata questa spinta?
                if idx_m1 == idx_m2
                    formula = "2*σ_{$idx_m1}"
                else
                    formula = "1*σ_{$idx_m1} + 1*σ_{$idx_m2} (2*alpha!)"
                end

                # Adesso cerchiamo lo Slave che viene "colpito" da questa spinta
                for s in slaves_filtered
                    sigma_slave = eigen_array[s]
                    
                    diff_complex = sigma_slave - sum_masters
                    dist_rel = abs(diff_complex) / abs_master_ref
                    
                    push!(res_order2, (dist_rel, diff_complex, formula, s, sigma_slave))
                end
            end
        end

        #print_both("=========================================================")
        #print_both(" ORDER 3 RESONANCE")
        #print_both("=========================================================")

        for m1 in 1:length(masters)
            for m2 in m1:length(masters)
                for m3 in m2:length(masters)
                    idx_m1 = masters[m1]
                    idx_m2 = masters[m2]
                    idx_m3 = masters[m3]
                    
                    sum_masters = eigen_array[idx_m1] + eigen_array[idx_m2] + eigen_array[idx_m3]
                    
                    formula = "σ_{$idx_m1} + σ_{$idx_m2} + σ_{$idx_m3}" # Semplificato per brevità
                    
                    for s in slaves_filtered
                        sigma_slave = eigen_array[s]
                        diff_complex = sigma_slave - sum_masters
                        dist_rel = abs(diff_complex) / abs_master_ref
                        
                        push!(res_order3, (dist_rel, diff_complex, formula, s, sigma_slave))
                    end
                end
            end
        end

        #print_both("=========================================================")
        #print_both(" ORDER 4 RESONANCE")
        #print_both("=========================================================")

        for m1 in 1:length(masters)
            for m2 in m1:length(masters)
                for m3 in m2:length(masters)
                    for m4 in m3:length(masters)
                        idx_m1 = masters[m1]
                        idx_m2 = masters[m2]
                        idx_m3 = masters[m3]
                        idx_m4 = masters[m4]
                        
                        sum_masters = eigen_array[idx_m1] + eigen_array[idx_m2] + eigen_array[idx_m3] + eigen_array[idx_m4]
                        
                        if idx_m1 == idx_m2 && idx_m3 == idx_m4 && idx_m1 != idx_m3
                            formula = "2*σ_{$idx_m1} + 2*σ_{$idx_m3} (4*alpha!)"
                        else
                            formula = "Σ di 4 Master"
                        end
                        
                        for s in slaves_filtered
                            sigma_slave = eigen_array[s]
                            diff_complex = sigma_slave - sum_masters
                            dist_rel = abs(diff_complex) / abs_master_ref
                            
                            push!(res_order4, (dist_rel, diff_complex, formula, s, sigma_slave))
                        end
                    end
                end
            end
        end

        # Ordiniamo in base al VALORE RELATIVO (più vicino a zero = più risonante)
        sort!(res_order2, by = x -> x[1])
        sort!(res_order3, by = x -> x[1])
        sort!(res_order4, by = x -> x[1])

        # ---------------------------------------------------------
        # STAMPA RISULTATI
        # ---------------------------------------------------------
        print_both("---> TOP $top_n ORDER 2 RESONANCE")
        for r in 1:min(top_n, length(res_order2))
            d_rel, d_comp, f, s_idx, s_val = res_order2[r]
            perc = round(d_rel * 100, digits=4)
            print_both("Err Relativ: $perc% | Δ(Slave-Master): $(round(d_comp, digits=6))")
            print_both("    -> Slave [$s_idx] ≈ $f")
        end

        print_both("\n---> TOP $top_n ORDER 3 RESONANCE")
        for r in 1:min(top_n, length(res_order3))
            d_rel, d_comp, f, s_idx, s_val = res_order3[r]
            perc = round(d_rel * 100, digits=4)
            print_both("Err Relativo: $perc% | Δ(Slave-Master): $(round(d_comp, digits=6))")
            print_both("    -> Slave [$s_idx] ≈ $f")
        end

        print_both("\n---> TOP $top_n ORDER 4 RESONANCE")
        for r in 1:min(top_n, length(res_order4))
            d_rel, d_comp, f, s_idx, s_val = res_order4[r]
            perc = round(d_rel * 100, digits=4)
            print_both("Err Relativ: $perc% | Δ(Slave-Master): $(round(d_comp, digits=6))")
            print_both("    -> Slave [$s_idx] ≈ $f")
        end
        print_both("\n")
    end 
    
    println("✅ Risultati salvati con successo in:\n$file_output")
end




# =================================================================
# NON MODIFICARE SOTTO QUESTA LINEA
# =================================================================

function check_resonances2(file_path, masters, slaves, top_n)
    cartella_output = dirname(file_path)
    file_output = joinpath(cartella_output, "resonance_results2.txt")
    
    open(file_output, "w") do io
        function print_both(msg="")
            println(msg)
            println(io, msg)
        end

        print_both("file: $file_path ...")
        if !isfile(file_path)
            print_both("ERROR: file does not exist.")
            return
        end

        eigen_array = ComplexF64[]
        for line in readlines(file_path)
            line = strip(line)
            if !isempty(line)
                push!(eigen_array, ComplexF64(eval(Meta.parse(line))))
            end
        end
        
        n_slaves = length(slaves)
        if n_slaves == 0
            slaves = setdiff(1:length(eigen_array), masters)
            n_slaves = length(slaves)
        end
        
        print_both("Found $(length(eigen_array)) autovalori totali.")
        print_both("Start calculation for $(length(masters)) Master e $n_slaves Slave.\n")

        for master_idx in masters
            sigma_master = eigen_array[master_idx]
            damping_master = abs(real(sigma_master)) + 1e-16 # Evita divisioni per zero
            
            print_both("=========================================================")
            print_both(" MASTER MODE [$master_idx]: $(round(sigma_master, digits=6))")
            print_both("=========================================================")

            res_order2 = []
            res_order3 = []

            # ---------------------------------------------------------
            # ORDINE 2 (Poincaré-Dulac)
            # ---------------------------------------------------------
            for idx1 in 1:n_slaves
                for idx2 in idx1:n_slaves
                    i = slaves[idx1]; j = slaves[idx2]
                    sum_val = eigen_array[i] + eigen_array[j]
                    
                    diff_complex = sigma_master - sum_val
                    dist_abs = abs(diff_complex)
                    detuning_freq = abs(imag(diff_complex))
                    DDR = detuning_freq / damping_master
                    
                    formula = i == j ? "2*σ_{$i}" : "1*σ_{$i} + 1*σ_{$j}"
                    push!(res_order2, (dist_abs, diff_complex, formula, DDR))
                end
            end

            # ---------------------------------------------------------
            # ORDINE 3 (Poincaré-Dulac)
            # ---------------------------------------------------------
            for idx1 in 1:n_slaves
                for idx2 in idx1:n_slaves
                    for idx3 in idx2:n_slaves
                        i = slaves[idx1]; j = slaves[idx2]; k = slaves[idx3]
                        sum_val = eigen_array[i] + eigen_array[j] + eigen_array[k]
                        
                        diff_complex = sigma_master - sum_val
                        dist_abs = abs(diff_complex)
                        detuning_freq = abs(imag(diff_complex))
                        DDR = detuning_freq / damping_master
                        
                        if i == j && j == k
                            formula = "3*σ_{$i}"
                        elseif i == j
                            formula = "2*σ_{$i} + 1*σ_{$k}"
                        elseif j == k
                            formula = "1*σ_{$i} + 2*σ_{$j}"
                        else
                            formula = "1*σ_{$i} + 1*σ_{$j} + 1*σ_{$k}"
                        end
                        push!(res_order3, (dist_abs, diff_complex, formula, DDR))
                    end
                end
            end

            # Ordina per Distanza Assoluta (il valore più piccolo vince)
            sort!(res_order2, by = x -> x[1])
            sort!(res_order3, by = x -> x[1])

            # ---------------------------------------------------------
            # STAMPA RISULTATI (PD)
            # ---------------------------------------------------------
            print_both("---> TOP $top_n COMBINATION (ORDER 2) <---")
            for r in 1:min(top_n, length(res_order2))
                d_abs, d_comp, f, ddr = res_order2[r]
                print_both("|Δ| = $(round(d_abs, digits=6)) | DDR: $(round(ddr, digits=2)) | Δ(M-S): $(round(d_comp, digits=6)) | Comb: $f")
            end

            print_both("\n---> TOP $top_n COMBINATION (ORDER 3) <---")
            for r in 1:min(top_n, length(res_order3))
                d_abs, d_comp, f, ddr = res_order3[r]
                print_both("|Δ| = $(round(d_abs, digits=6)) | DDR: $(round(ddr, digits=2)) | Δ(M-S): $(round(d_comp, digits=6)) | Comb: $f")
            end
            print_both("\n")
        end
    end
    println("✅ Risultati PD salvati in: $file_output")
end


function check_resonances_ssm2(file_path, masters, slaves, top_n)
    cartella_output = dirname(file_path)
    file_output = joinpath(cartella_output, "resonance_results_SSM2.txt")
    
    open(file_output, "w") do io
        function print_both(msg="")
            println(msg)
            println(io, msg)
        end

        if !isfile(file_path); return; end

        eigen_array = ComplexF64[]
        for line in readlines(file_path)
            line = strip(line)
            if !isempty(line)
                push!(eigen_array, ComplexF64(eval(Meta.parse(line))))
            end
        end
        
        slaves_filtered = filter(x -> !(x in masters), slaves)
        n_slaves = length(slaves_filtered)
        
        res_order2 = []
        res_order3 = []
        res_order4 = []

        # ---------------------------------------------------------
        # ORDINE 2 (SSM)
        # ---------------------------------------------------------
        for m1 in 1:length(masters), m2 in m1:length(masters)
            idx_m1 = masters[m1]; idx_m2 = masters[m2]
            sum_masters = eigen_array[idx_m1] + eigen_array[idx_m2]
            formula = idx_m1 == idx_m2 ? "2*σ_{$idx_m1}" : "1*σ_{$idx_m1} + 1*σ_{$idx_m2}"

            for s in slaves_filtered
                sigma_slave = eigen_array[s]
                damping_slave = abs(real(sigma_slave)) + 1e-16
                
                diff_complex = sigma_slave - sum_masters
                dist_abs = abs(diff_complex)
                detuning_freq = abs(imag(diff_complex))
                DDR = detuning_freq / damping_slave
                
                push!(res_order2, (dist_abs, diff_complex, formula, s, DDR))
            end
        end

        # ---------------------------------------------------------
        # ORDINE 3 (SSM)
        # ---------------------------------------------------------
        for m1 in 1:length(masters), m2 in m1:length(masters), m3 in m2:length(masters)
            idx_m1 = masters[m1]; idx_m2 = masters[m2]; idx_m3 = masters[m3]
            sum_masters = eigen_array[idx_m1] + eigen_array[idx_m2] + eigen_array[idx_m3]
            formula = "σ_{$idx_m1} + σ_{$idx_m2} + σ_{$idx_m3}"
            
            for s in slaves_filtered
                sigma_slave = eigen_array[s]
                damping_slave = abs(real(sigma_slave)) + 1e-16
                
                diff_complex = sigma_slave - sum_masters
                dist_abs = abs(diff_complex)
                detuning_freq = abs(imag(diff_complex))
                DDR = detuning_freq / damping_slave
                
                push!(res_order3, (dist_abs, diff_complex, formula, s, DDR))
            end
        end

        # ---------------------------------------------------------
        # ORDINE 4 (SSM)
        # ---------------------------------------------------------
        for m1 in 1:length(masters), m2 in m1:length(masters), m3 in m2:length(masters), m4 in m3:length(masters)
            idx_m1 = masters[m1]; idx_m2 = masters[m2]; idx_m3 = masters[m3]; idx_m4 = masters[m4]
            sum_masters = eigen_array[idx_m1] + eigen_array[idx_m2] + eigen_array[idx_m3] + eigen_array[idx_m4]
            
            formula = (idx_m1 == idx_m2 && idx_m3 == idx_m4 && idx_m1 != idx_m3) ? "2*σ_{$idx_m1} + 2*σ_{$idx_m3}" : "Σ di 4 Master"
            
            for s in slaves_filtered
                sigma_slave = eigen_array[s]
                damping_slave = abs(real(sigma_slave)) + 1e-16
                
                diff_complex = sigma_slave - sum_masters
                dist_abs = abs(diff_complex)
                detuning_freq = abs(imag(diff_complex))
                DDR = detuning_freq / damping_slave
                
                push!(res_order4, (dist_abs, diff_complex, formula, s, DDR))
            end
        end

        # Ordina per Distanza Assoluta (il valore più piccolo vince)
        sort!(res_order2, by = x -> x[1])
        sort!(res_order3, by = x -> x[1])
        sort!(res_order4, by = x -> x[1])

        # ---------------------------------------------------------
        # STAMPA RISULTATI (SSM)
        # ---------------------------------------------------------
        print_both("---> TOP $top_n ORDER 2 RESONANCE")
        for r in 1:min(top_n, length(res_order2))
            d_abs, d_comp, f, s_idx, ddr = res_order2[r]
            print_both("|Δ| = $(round(d_abs, digits=6)) | DDR: $(round(ddr, digits=2)) | Δ(S-M): $(round(d_comp, digits=6))")
            print_both("    -> Slave [$s_idx] ≈ $f")
        end

        print_both("\n---> TOP $top_n ORDER 3 RESONANCE")
        for r in 1:min(top_n, length(res_order3))
            d_abs, d_comp, f, s_idx, ddr = res_order3[r]
            print_both("|Δ| = $(round(d_abs, digits=6)) | DDR: $(round(ddr, digits=2)) | Δ(S-M): $(round(d_comp, digits=6))")
            print_both("    -> Slave [$s_idx] ≈ $f")
        end

        print_both("\n---> TOP $top_n ORDER 4 RESONANCE")
        for r in 1:min(top_n, length(res_order4))
            d_abs, d_comp, f, s_idx, ddr = res_order4[r]
            print_both("|Δ| = $(round(d_abs, digits=6)) | DDR: $(round(ddr, digits=2)) | Δ(S-M): $(round(d_comp, digits=6))")
            print_both("    -> Slave [$s_idx] ≈ $f")
        end
        print_both("\n")
    end 
    println("✅ Risultati SSM salvati in: $file_output")
end




#Avvio automatico dello script


#check_resonances_ssm(FILE_AUTOVALORI, MASTER_MODES, SLAVE_MODES, TOP_N)

#check_resonances(FILE_AUTOVALORI, MASTER_MODES, SLAVE_MODES, TOP_N)





# Percorso base dove si trovano le tue cartelle
BASE_DIR = "/scratch/home/mattia.ciccarelli/projects/fine_mesh/trackeig/"

# Nome del file da cercare in ogni cartella
NOME_FILE = "eigenfrequencies.txt"

# Definisci il Master Mode che rimane sempre uguale
MASTER_MODE_FISSO = 201

# Definisci le cartelle, il Master Mode variabile E gli Slave Modes dinamici
# FORMATO: ("NomeCartella", IndiceSecondoMasterMode, [Lista, Esatta, Degli, Slave])
CONFIGURAZIONE_ANALISI = [
    #("Re4000", 545, [106, 156, 157, 158, 160, 161, 468]),
    #("Re4132", 549, [111, 161, 162, 164, 165, 166, 476]),
    #("Re4200", 549, [111, 162, 163, 164, 165, 166, 476]),
    #("Re4250", 550, [111, 163, 164, 165, 166, 168, 272, 477, 621]),
    #("Re4300", 550, [111, 164, 165, 166, 167, 169, 275, 477, 624]),
    #("Re4350", 551, [112, 166, 167, 168, 170, 171, 279, 479, 629]),
    ("Re4400", 554, [114, 169, 170, 171, 172, 173, 280, 482, 633]),
    #("Re4450", 557, [115, 170, 171, 172, 173, 175, 283, 484, 639]),
    #("Re4500", 557, [116, 171, 172, 173, 175, 177, 485])
]
# Quanti risultati vuoi vedere a schermo per ogni ordine?
TOP_N = 5 

# =================================================================
# NON MODIFICARE SOTTO QUESTA LINEA
# =================================================================

# Funzione di supporto per creare dinamicamente la stringa della combinazione
function formatta_formula(indices)
    counts = Dict{Int, Int}()
    for idx in indices
        counts[idx] = get(counts, idx, 0) + 1
    end
    sorted_keys = sort(collect(keys(counts)))
    terms = ["$(counts[k])*σ_{$k}" for k in sorted_keys]
    return join(terms, " + ")
end

# Funzione di supporto rinominata
function genera_testo_formula(indices)
    counts = Dict{Int, Int}()
    for idx in indices
        counts[idx] = get(counts, idx, 0) + 1
    end
    sorted_keys = sort(collect(keys(counts)))
    terms = ["$(counts[k])*σ_{$k}" for k in sorted_keys]
    return join(terms, " + ")
end

# Funzione principale parallelizzata rinominata
function calcola_risonanze_multithread(file_path, masters, slaves, top_n)
    println("CI SIAMO!!!!!!!!!!!")
    
    cartella_output = dirname(file_path)
    file_output = joinpath(cartella_output, "resonance_results_mt.txt") 
    
    open(file_output, "w") do io
        
        function log_messaggio(msg="")
            println(msg)       
            println(io, msg)   
        end

        log_messaggio("Lettura file: $file_path ...")
        if !isfile(file_path)
            log_messaggio("ERRORE: Il file non esiste -> $file_path")
            return
        end

        eigen_array = ComplexF64[]
        for line in readlines(file_path)
            line = strip(line)
            if !isempty(line)
                push!(eigen_array, ComplexF64(eval(Meta.parse(line))))
            end
        end
        
        n_slaves = length(slaves)
        if n_slaves == 0
            slaves = setdiff(1:length(eigen_array), masters)
            n_slaves = length(slaves)
        end
        
        log_messaggio("Trovati $(length(eigen_array)) autovalori totali.")
        log_messaggio("Avvio calcolo per $(length(masters)) Master e $n_slaves Slave (Threads disponibili: $(Threads.nthreads())). \n")

        for master_idx in masters
            sigma_master = eigen_array[master_idx]
            abs_master = abs(sigma_master) 
            
            log_messaggio("=========================================================")
            log_messaggio(" MASTER MODE [$master_idx]: $(round(sigma_master, digits=6))")
            log_messaggio("=========================================================")

            function esegui_task_ordine(order_func)
                tasks = map(1:n_slaves) do idx1
                    Threads.@spawn begin
                        local_res = Tuple{Float64, ComplexF64, Vector{Int}}[]
                        threshold = Inf 
                        
                        order_func(idx1, local_res, threshold)
                        
                        sort!(local_res, by = x -> x[1])
                        return local_res[1:min(top_n, length(local_res))]
                    end
                end
                
                all_res = reduce(vcat, fetch.(tasks))
                sort!(all_res, by = x -> x[1])
                return all_res[1:min(top_n, length(all_res))]
            end 
        

            # --- ORDINE 4 ---
            res_order4 = esegui_task_ordine() do idx1, local_res, threshold
                for idx2 in idx1:n_slaves, idx3 in idx2:n_slaves, idx4 in idx3:n_slaves
                    i, j, k, l = slaves[idx1], slaves[idx2], slaves[idx3], slaves[idx4]
                    sum_val = eigen_array[i] + eigen_array[j] + eigen_array[k] + eigen_array[l]
                    diff_complex = sigma_master - sum_val
                    dist_rel = abs(diff_complex) / abs_master
                    
                    if dist_rel < threshold
                    push!(local_res, (dist_rel, diff_complex, [i, j, k, l]))
                        if length(local_res) > top_n * 20
                            sort!(local_res, by = x -> x[1])
                            resize!(local_res, top_n)
                            threshold = local_res[end][1]
                        end
                    end
                end
            end

            # --- ORDINE 5 ---
            #println("ORDINE 5!!!!!!!!!!!")
            #res_order5 = esegui_task_ordine() do idx1, local_res, threshold
            #    for idx2 in idx1:n_slaves, idx3 in idx2:n_slaves, idx4 in idx3:n_slaves, idx5 in idx4:n_slaves
            #        
            #        i, j, k, l, m = slaves[idx1], slaves[idx2], slaves[idx3], slaves[idx4], slaves[idx5]
            #        
            #        sum_val = eigen_array[i] + eigen_array[j] + eigen_array[k] + eigen_array[l] + eigen_array[m]
            #        
            #        diff_complex = sigma_master - sum_val
            #        dist_rel = abs(diff_complex) / abs_master
            #        
            #        if dist_rel < threshold
            ##            push!(local_res, (dist_rel, diff_complex, [i, j, k, l, m]))
            #           
            #            if length(local_res) > top_n * 20
            #                sort!(local_res, by = x -> x[1])
            #                resize!(local_res, top_n)
            #                threshold = local_res[end][1] 
            #            end
            #        end
            #    end
            #end


            # ---------------------------------------------------------
            # FORMATTAZIONE E STAMPA RISULTATI
            # ---------------------------------------------------------
            ordini = [(4, res_order4),
                      #(5, res_order5) 
               ]

            for (ordine, risultati) in ordini
                log_messaggio("\n---> TOP $top_n COMBINATION (ORDER $ordine) <---")
                for r in 1:length(risultati)
                    d_rel, d_comp, indices = risultati[r]
                    f = genera_testo_formula(indices) 
                    perc = round(d_rel * 100, digits=4)
                    log_messaggio("Err Relativ: $perc% | Δ(M-S): $(round(d_comp, digits=6)) | Comb: $f")
                end
            end
            log_messaggio("\n")
        end
    end 
    
    println("✅ Risultati salvati in: $file_output\n")
end

# =========================================================================
# CHIAMATA AUTOMATICA: INIZIO CICLO BATCH PROCESSING
# =========================================================================

for (cartella, master_variabile, slave_modes_correnti) in CONFIGURAZIONE_ANALISI
    
    master_modes_correnti = [MASTER_MODE_FISSO, master_variabile]
    
    println("======================================================")
    println("ANALISI CARTELLA: $cartella | MASTER MODES: $master_modes_correnti | SLAVES DA USARE: $slave_modes_correnti")
    println("======================================================")
    
    file_corrente = joinpath(BASE_DIR, cartella, NOME_FILE)
    
    @time calcola_risonanze_multithread(file_corrente, master_modes_correnti, slave_modes_correnti, TOP_N)
end

println("🎉 ANALISI BATCH COMPLETATA CON SUCCESSO!")
