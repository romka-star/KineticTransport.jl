@doc raw"""
    viscosity(model::Arrhenius, T::Number, x::AbstractVector{<:Number})

Рассчитать динамическую вязкость жидкой смеси по логарифмическому
правилу смешения Аррениуса.

```math
\mu_{\mathrm{mix}}(T,\mathbf{x})
= \exp\left(\sum_i x_i \ln \mu_i(T)\right).
```

Передать температуру `T` в К и мольные доли `x` в том же порядке, что
и модели чистых компонентов в `model.models`. Доли должны быть
неотрицательными и давать в сумме единицу. Все компонентные вязкости должны
быть положительными и заданы в Па·с. Результат также выражается в Па·с.

(https://www.wiley-vch.de/de/fachgebiete/ingenieurwesen/chemical-thermodynamics-for-process-simulation-978-3-527-34325-6), уравнение (3.116).
"""
function viscosity(model::Arrhenius, T::Number, x::AbstractVector{<:Number})
    μ = 0.0
    # Итерируемся по массиву моделей чистых веществ
    for i in eachindex(model.models)
        μ += x[i] * log(viscosity(model.models[i], T))
    end
    return exp(μ)
end

@doc raw"""
    viscosity(substances::Vector{String}, T::Number, x::Vector{<:Number})

Рассчитать динамическую вязкость жидкой смеси в Па·с по названиям
компонентов `substances`, температуре `T` в К и мольным долям `x`.
Модель каждого компонента выбирается из базы SQLite, затем применяется
правило Аррениуса. Порядок долей должен совпадать с порядком названий.

Если длины векторов различаются, выбрасывается `DimensionMismatch`.
При сумме долей, отличающейся от единицы более чем на допуск `atol=1e-5`,
выдается предупреждение. При `T ≤ 0` выбрасывается `DomainError`.
"""
function viscosity(substances::Vector{String}, T::Number, x::Vector{<:Number})
    # 1. Проверки на корректность ввода
    if length(substances) != length(x)
        throw(DimensionMismatch("Количество веществ ($(length(substances))) не совпадает с количеством мольных долей ($(length(x)))"))
    end
    
    if !isapprox(sum(x), 1.0, atol=1e-5)
        @warn "Сумма мольных долей не равна 1.0 (текущая сумма: $(sum(x)))"
    end

    if T <= 0
        throw(DomainError(T, "Температура должна быть положительной"))
    end

    # 2. Подбираем модель для каждого чистого вещества
    pure_models = Viscosity_Model_Pure_Liquid[
        select_viscosity_model(sub) for sub in substances
    ]

    # 3. Формируем модель смеси Аррениуса
    mixture_model = Arrhenius(pure_models)

    return viscosity(mixture_model, T, x)
end