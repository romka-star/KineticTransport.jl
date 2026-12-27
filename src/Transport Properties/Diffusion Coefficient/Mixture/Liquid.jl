@doc raw"""
    diffusion_coefficient(model::Einstein_Stokes_Liq, T::Number)

Коэффициент диффузии сферической частицы в жидкости по формуле
Стокса-Эйнштейна, в м²/с.

```math
D = \frac{k_{\mathrm B}T}{6\pi\mu r}.
```

`T` - абсолютная температура в К, `model.r` - радиус частицы в м,
а ``\mu`` - динамическая вязкость жидкости в Па·с.
"""
function diffusion_coefficient(model::Einstein_Stokes_Liq, T::Number)    # Kоэффициент диффузии сферической частицы в жидкости
    kB = 1.380649 * 10.0^-23    # Постоянная Больцмана [Дж/К]

    return (kB * T) / (6 * π * viscosity(x, T) * model.r)
end