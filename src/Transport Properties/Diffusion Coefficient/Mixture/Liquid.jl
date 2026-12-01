function diffusion_coefficient(model::Einstein_Stokes_Liq, T::Number)    # Kоэффициент диффузии сферической частицы в жидкости
    kB = 1.380649 * 10.0^-23    # Постоянная Больцмана [Дж/К]

    return (kB * T) / (6 * π * viscosity(x, T) * model.r)
end