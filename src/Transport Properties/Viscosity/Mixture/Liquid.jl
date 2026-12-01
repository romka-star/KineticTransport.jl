function viscosity(model::Arrhenius, T::Number, x::AbstractVector{<:Number})
    μ = 0.0
    # Итерируемся по массиву моделей чистых веществ
    for i in eachindex(model.models)
        μ += x[i] * log(viscosity(model.models[i], T))
    end
    return exp(μ)
end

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