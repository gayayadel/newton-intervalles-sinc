# Newton par intervalles : extrema de la fonction sinc

Projet d'**optimisation globale** : trouver, de façon **certifiée**, les extrema de

$$\operatorname{sinc}(x) = \frac{\sin x}{x}$$

c'est-à-dire les zéros de sa dérivée, grâce à l'**arithmétique d'intervalles**.

## Démarche

1. **Localisation approchée** des racines de sinc′ par balayage et méthode de Newton classique.
2. **Newton par intervalles** autour de chaque approximation, pour obtenir des intervalles très fins garantis de contenir une racine.
3. **Recherche locale avec inflation** de l'intervalle si la contraction échoue.
4. Visualisation des résultats avec `Plots`.

## Utilisation

```julia
using Pkg; Pkg.add(["IntervalArithmetic", "Plots"])
include("newton_intervalles_sinc.jl")
```

Le rapport détaillé se trouve dans `rapport/rapport.pdf`.

## Auteurs

- Gaya Yadel
- Nello Cannavacciuolo

*Nantes Université, 2025-2026.*
