using Plots
using DelimitedFiles
using LinearAlgebra

# ==========================================
# 1. PARAMETRI DI CONFIGURAZIONE
# ==========================================
base_path = "/scratch/home/mattia.ciccarelli/projects/fine_mesh/trackeig"

# Definisci i numeri di Reynolds da analizzare (ordinati)
reynolds_numbers = [2000, 2250, 2500, 2750, 3000, 3250, 3500, 3750, 4000, 4132, 4250, 4500, 4750, 5000] # Modifica con i tuoi Re


# Inserisci un "guess" iniziale per gli autovalori che vuoi tracciare, 
# basato sui valori che osservi al primo Re. 
# Formato Complesso: ParteReale + ParteImmaginaria * im
target_eigs_initial = [
   -0.6634997175875191 + 6.892799812027473im,  # Esempio Autovalore 1
   -0.6634997175875158 - 6.892799812027474im,  # Esempio Autovalore 2
   -1.786895654783139 + 3.0744295997919835e-12im,   # Esempio Autovalore 3
   -3.1221447615984643 + 1.7888904036402535im,
   -3.1221447615913487 - 1.7888904036280118im,
   -3.060342033484541 + 2.8857280175799964im,
   -3.060342033448142 - 2.8857280175861284im,
   -3.0035604283412525 - 3.2820456399967193im,
   -3.0035604283351445 + 3.2820456399889943im,
   -1.5543836946438618 + 9.44733898550312im,
   -1.554383694643855 - 9.447338985503105im,
   -3.1721969178418137 + 7.742209277943993im,
   -3.1721969178418137 - 7.742209277943993im,

]


# ==========================================
# 2. INIZIALIZZAZIONE VARIABILI
# ==========================================
num_targets = length(target_eigs_initial)
tracked_eigs = [ComplexF64[] for _ in 1:num_targets]
re_history = Float64[]

# I target si aggiorneranno ad ogni step per inseguire la traiettoria
current_targets = copy(target_eigs_initial)

# ==========================================
# 3. LETTURA FILE E TRACKING DEGLI AUTOVALORI
# ==========================================
for Re in reynolds_numbers
    file_path = joinpath(base_path, "Re$Re", "eigenfrequencies.txt")
    
    if isfile(file_path)
        eigs_current = ComplexF64[]
        
        # Leggiamo il file riga per riga
        for line in readlines(file_path)
            # Rimuoviamo tutti gli spazi per ottenere una stringa compatta
            # Es: "-0.183 + 2.38im" diventa "-0.183+2.38im"
            clean_line = replace(line, " " => "")
            
            if !isempty(clean_line)
                try
                    # Julia sa interpretare perfettamente stringhe come "-0.183+2.38im"
                    val = parse(ComplexF64, clean_line)
                    push!(eigs_current, val)
                catch
                    # Se c'è una riga di intestazione testuale, il blocco try/catch la salta
                    continue
                end
            end
        end
        
        # Se abbiamo caricato gli autovalori con successo, procediamo al tracking
        if !isempty(eigs_current)
            push!(re_history, Float64(Re))
            
            for i in 1:num_targets
                # Calcola la distanza nel piano complesso tra tutti gli autovalori 
                # correnti e l'ultima posizione nota del target i-esimo
                distances = abs.(eigs_current .- current_targets[i])
                
                # Trova l'indice dell'autovalore più vicino
                best_idx = argmin(distances)
                best_eig = eigs_current[best_idx]
                
                # Salva il risultato e aggiorna il target per il prossimo loop
                push!(tracked_eigs[i], best_eig)
                current_targets[i] = best_eig
            end
        else
            println("Attenzione: nessun autovalore valido trovato in Re = $Re")
        end
    else
        println("Attenzione: file non trovato per Re = $Re in $file_path")
    end
end

# ==========================================
# 4. CREAZIONE DEL PLOT (Stile Figura 9)
# ==========================================
# Impostazioni generali del plot
plt = plot(
    xlabel = "Real Value",
    ylabel = "Imaginary Value",
    xlims = (-3, 1),
    legend = false,
    grid = false,  # Rimuove la griglia per un look più pulito, come nel paper
    framestyle = :box,
    fontfamily = "Computer Modern", # Stile font tipico dei paper scientifici
    tickfontsize = 10,
    guidefontsize = 12
)

# Aggiunge la linea tratteggiata verticale sullo zero (asse immaginario)
vline!(plt, [0.0], line=(:black, :dash, 2))

# Plotta le traiettorie con la colorbar associata ai numeri di Reynolds
# Utilizziamo la colormap :turbo (o :jet) che è molto simile a quella del paper
for i in 1:num_targets
    real_parts = real.(tracked_eigs[i])
    imag_parts = imag.(tracked_eigs[i])
    
    # Disegna la linea della traiettoria con gradiente di colore
    plot!(plt, real_parts, imag_parts, 
          line_z = re_history, 
          color = :turbo, 
          linewidth = 2)
          
    # Aggiunge i punti per evidenziare gli step discreti di Re
    scatter!(plt, real_parts, imag_parts, 
             marker_z = re_history, 
             color = :turbo, 
             markersize = 3,
             markerstrokewidth = 0)
end

# Configuriamo la colorbar solo sull'ultimo elemento per evitare sovrapposizioni
plot!(plt, colorbar=true, colorbar_title="Re")

# Salva e mostra il grafico
savefig(plt, "/scratch/home/mattia.ciccarelli/projects/fine_mesh/trackeig/Eigenvalues_Trajectory.png")
display(plt)