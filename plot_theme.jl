using CairoMakie, ColorSchemes, Colors, AlgebraOfGraphics
import AlgebraOfGraphics as AOG

color_scheme = ColorSchemes.mpetroff_10

update_theme!(
    fontsize = 18,
    palette = (color = color_scheme,),
    Axis = (
        xlabelfont = :bold,
        ylabelfont = :bold,
        xgridvisible = false,
        ygridvisible = false,
    ),
    Lines = (linewidth = 5,),
    # Scatter = (markersize = 18,),
    # Errorbars = (linewidth = 4,),
    Legend = (fontsize = 24, linewidth = 24, labelsize=18,),
)

order_conditions = [
    "Acetate"
    "Glutamate"
    "Glycerol"
    "Ribose"
    "Alanine"
    "Succinate"
    "Glucose"
]
