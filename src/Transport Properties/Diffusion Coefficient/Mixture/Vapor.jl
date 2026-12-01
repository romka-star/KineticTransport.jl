function diffusion_coefficient(model::Einstein_Stokes_Vap, substance::String, T::Number, P::Number)    # Kоэффициент диффузии сферической частицы в газе
    kB = 1.380649 * 10.0^-23    # Постоянная Больцмана [Дж/К]

    λ = kB * T / (sqrt(2) * P * π * Einstein_Stokes_params(substance, db)^2)    # Длина свободного пробега молекул газа [м]
    C = 1 + λ / model.r * (1.257 + 0.4 * exp(-1.1 * model.r / λ))    # Коэффициент скольжения Каннингема

    return (kB * T * C) / (6 * π * viscosity(ceb_params(substance, db), T) * model.r)
end
