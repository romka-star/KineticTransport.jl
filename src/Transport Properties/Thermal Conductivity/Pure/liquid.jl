@doc raw"""
    thermal_conductivity(model::PPDS_Liq_Therm, T::Number)

Вычислить теплопроводность чистой жидкости по полиному четвёртой степени.

(https://www.wiley-vch.de/de/fachgebiete/ingenieurwesen/chemical-thermodynamics-for-process-simulation-978-3-527-34325-6), уравнение (3.142) для линии насыщения.

```math
\lambda(T) = A + BT + CT^2 + DT^3 + ET^4.
```

В `model.params` передается `[A, B, C, D, E]`. Температура `T` задается в К,
результат выражается в Вт/(м·К) при соответствующей калибровке коэффициентов.
"""
function thermal_conductivity(model::PPDS_Liq_Therm, T::Number)    # Коэффициент теплопроводности чистых жидкостей
    A = model.params[1]    # Эмпирические константы уравнения (A, B, C, D, E)
    B = model.params[2]
    C = model.params[3]
    D = model.params[4]
    E = model.params[5]
    return A + B * T + C * T^2 + D * T^3 + E * T^4
end