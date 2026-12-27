@doc raw"""
    diffusion_coefficient(model::Einstein_Stokes_Vap, substance::String, T::Number, P::Number)

Коэффициент диффузии сферической частицы в газе по формуле
Стокса-Эйнштейна с поправкой Каннингема, в м²/с.

```math
\ell = \frac{k_{\mathrm B}T}{\sqrt{2}\,P\pi\sigma_0^2},\qquad
C_{\mathrm c} = 1 + \frac{\ell}{r}
                  \left(1.257+0.4\exp(-1.1r/\ell)\right),\qquad
D = \frac{k_{\mathrm B}T C_{\mathrm c}}{6\pi\mu r}.
```

`substance` задаёт название газа в базе SQLite, `T` - абсолютную температуру
в К, `P` - абсолютное давление в Па. Радиус частицы `model.r` и диаметр
столкновения ``\sigma_0`` выражаются в м. Вязкость газа ``\mu`` выражается в Па·с.
"""
function diffusion_coefficient(model::Einstein_Stokes_Vap, substance::String, T::Number, P::Number)    # Kоэффициент диффузии сферической частицы в газе
    kB = 1.380649 * 10.0^-23    # Постоянная Больцмана [Дж/К]

    λ = kB * T / (sqrt(2) * P * π * Einstein_Stokes_params(substance, db)^2)    # Длина свободного пробега молекул газа [м]
    C = 1 + λ / model.r * (1.257 + 0.4 * exp(-1.1 * model.r / λ))    # Коэффициент скольжения Каннингема

    return (kB * T * C) / (6 * π * viscosity(ceb_params(substance, db), T) * model.r)
end
