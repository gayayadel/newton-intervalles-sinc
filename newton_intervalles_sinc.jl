using IntervalArithmetic
using Plots

#Définition des fonctions
sinc(x) =  sin(x) / x
sinc_prime(x) =  (x * cos(x) - sin(x)) / (x^2)

# Fonction pour trouver APPROXIMATIVEMENT les racines de sinc'(x)
function find_sinc_extrema_approximate(a, b, step=0.1)
    roots = Float64[]
    x = a
    while x < b
        if sinc_prime(x) * sinc_prime(x + step) <= 0
            root = refine_root_newton(x, x + step)
            push!(roots, root)
        end
        x += step
    end
    return unique(round.(roots, digits=10))
end

function refine_root_newton(a, b, max_iter=20)
    x = (a + b) / 2
    for i = 1:max_iter
        fx = sinc_prime(x)
        fpx = (2*sin(x)-2*x*cos(x)-x^2*sin(x))/x^3
        if fpx == 0
            break
        end
        x_new = x - fx / fpx
        if abs(x_new - x) < 1e-14
            return x_new
        end
        x = x_new
    end
    return x
end

#Newton par intervalles avec recherche locale
function tight_interval_newton(f, fprime, approx_root, inflation_factor=1.01, tol=1e-15)
    x = interval(approx_root - 1e-10, approx_root + 1e-10)
    
    for iter = 1:20
        x_old = x
        m = mid(x)
        r = diam(x) / 2
        x_inflated = m + (inflation_factor * r) * interval(-1, 1)
        
        c = mid(x_inflated)
        f_c = f(c)
        df_range = fprime(x_inflated)
        
        if 0 ∈ df_range || isempty_interval(df_range)
            return x_inflated
        end
        
        newton_set = c - f_c / df_range
        x_new_low = max(inf(x_inflated), inf(newton_set))
        x_new_high = min(sup(x_inflated), sup(newton_set))
        
        if x_new_low > x_new_high
            return x_old
        end
        
        x_new = interval(x_new_low, x_new_high)
        
        if isempty_interval(x_new)
            return x_old
        end
        
        if diam(x_new) < tol
            return x_new
        end
        
        x = x_new
        
        if diam(x) >= diam(x_old) * 0.99
            return x
        end
    end
    return x
end

#Fonction pour calculer les images aux extremums
function calculate_extrema_values(extrema_intervals)
    if isempty(extrema_intervals)
        println("Aucun extremum trouvé dans l'intervalle")
        return [], []
    end

    println("VALEURS DE sinc(x) AUX EXTREMUMS:")
    println("-" ^ 40)

    values = Interval{Float64}[]
    for (i, interval) in enumerate(extrema_intervals)
        sinc_value = sinc(interval)  # reste un Interval{Float64}
        push!(values, sinc_value)
        println("Extremum $i: ")
        println("x = $interval")
        println("  sinc(x) = $sinc_value")
    end

    return values, extrema_intervals
end



#Fonction pour trouver le maximum et minimum global
function find_global_max_min(extrema_values, extrema_intervals, a, b)
    if isempty(extrema_values)
        # Aucun extremum trouvé, on analyse juste les bornes
        sinc_a = sinc(interval(a))
        sinc_b = sinc(interval(b))

        if mid(sinc_a) < mid(sinc_b)
            global_min, min_pos = sinc_a, interval(a)
            global_max, max_pos = sinc_b, interval(b)
        else
            global_min, min_pos = sinc_b, interval(b)
            global_max, max_pos = sinc_a, interval(a)
        end

        return global_min, min_pos, global_max, max_pos
    end

    # Initialisation avec le premier extremum
    global_min, min_pos = extrema_values[1], extrema_intervals[1]
    global_max, max_pos = extrema_values[1], extrema_intervals[1]

    # Parcours des extremums
    for (val, x_interval) in zip(extrema_values, extrema_intervals)
        if mid(val) < mid(global_min)
            global_min, min_pos = val, x_interval
        end
        if mid(val) > mid(global_max)
            global_max, max_pos = val, x_interval
        end
    end

    # Vérification des bornes
    sinc_a = sinc(interval(a))
    sinc_b = sinc(interval(b))

    if mid(sinc_a) < mid(global_min)
        global_min, min_pos = sinc_a, interval(a)
    end
    if mid(sinc_b) < mid(global_min)
        global_min, min_pos = sinc_b, interval(b)
    end

    if mid(sinc_a) > mid(global_max)
        global_max, max_pos = sinc_a, interval(a)
    end
    if mid(sinc_b) > mid(global_max)
        global_max, max_pos = sinc_b, interval(b)
    end

    return global_min, min_pos, global_max, max_pos
end






function plot_sinc_with_bounds(a, b, global_min, global_max)
    # Milieu des intervalles pour tracer le rectangle
    ymin = mid(global_min)
    ymax = mid(global_max)

    # Création de la grille pour la fonction
    xs = LinRange(a, b, 1000)
    ys = sinc.(xs)

    # Tracé de la fonction
    plot(xs, ys, label="sinc(x)", lw=2, color=:blue,
         xlabel="x", ylabel="sinc(x)", title="Graphique de sinc(x) et encadrement global",
         grid=true)

    # Tracé du rectangle représentant l'encadrement global
    rect_x = [a, b, b, a, a]
    rect_y = [ymin, ymin, ymax, ymax, ymin]
    plot!(rect_x, rect_y, lw=2, linestyle=:dash, color=:red, label="Encadrement optimal")
end






#Fonction principale avec intervalle personnalisé
# Fonction principale avec intervalle personnalisé
function analyze_sinc_interval(a, b)
    
    println("RECHERCHE DES EXTREMUMS DANS [$a, $b]:")
    println("-" ^ (35 + length(string(a)) + length(string(b))))
    
    approx_extrema = find_sinc_extrema_approximate(a, b)
    
    if isempty(approx_extrema)
        println("Aucun extremum trouvé dans [$a, $b]")
        println("(La dérivée sinc'(x) ne s'annule pas dans cet intervalle)")
    else
        println("Extremums approximatifs: $approx_extrema")
    end
    println()
    
    println("INTERVALLES SERRÉS:")
    println("-" ^ 20)
    
    tight_intervals = []
    for (i, root) in enumerate(approx_extrema)
        f(x) = sinc_prime(x)
        fprime(x) = (2*sin(x)-2*x*cos(x)-x^2*sin(x))/x^3
        interval_result = tight_interval_newton(f, fprime, root)
        if !isempty_interval(interval_result)
            push!(tight_intervals, interval_result)
            println("Extremum $i: $interval_result")
        end
    end
    
    if isempty(tight_intervals)
        println("Aucun intervalle serré calculé")
    end
    println()
    
    extrema_values, extrema_intervals = calculate_extrema_values(tight_intervals)
    
    # Maintenant find_global_max_min renvoie les valeurs et positions réelles
    global_min, min_pos, global_max, max_pos = find_global_max_min(extrema_values, extrema_intervals, a, b)
    println()
    println()
    println("Resultats finaux pour l'interval [$a, $b]:")
    println("-" ^ (20 + length(string(a)) + length(string(b))))

    println("Minimum:   sinc(x) = $(mid(global_min))")
    println("Position:   x = $(mid(min_pos))")
    println()
    println("Maximum:   sinc(x) = $(mid(global_max))")
    println("Position:   x = $(mid(max_pos))")

    plot_sinc_with_bounds(a, b, global_min, global_max)
    
end


# VERSION INTERACTIVE AVEC BOUCLE JUSQU'À INTERVALLE VALIDE 
function interactive_analysis()
    println("ANALYSE DE LA FONCTION sinc(x)")
    println()
    
    while true
        println("Entrez l'intervalle à analyser :")
        print("Borne inférieure a = ")
        a = parse(Float64, readline())
        print("Borne supérieure b = ")
        b = parse(Float64, readline())
        println()
        
        if a < 0 && b > 0
            println("Intervalle invalide : la fonction sinc(x) n'est pas définie sur 0.")
            println("Veuillez entrer un intervalle entièrement positif ou entièrement négatif.\n")
            continue
        end
        
        return analyze_sinc_interval(a, b)
    end
end

interactive_analysis()





