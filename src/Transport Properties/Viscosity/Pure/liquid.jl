using LsqFit    # Пакет для аппроксимации данных методом наименьших квадратов

function Andrade_fit(T, p)
    return @. exp(p[1] + p[2] / T + p[3] * log(T))
end

function Andrade_visc_fit(T, μ)
    p₀ = [1.0, 2.0, -3.0]    # Начальные приближения для эмпирических констант
    p = curve_fit(Andrade_fit, T, μ, p₀).param
    return Andrade(p, minimum(T), maximum(T))
end

function DIPPR_fit(T, p)
    return @. p[1] + p[2] / T + p[3] * log(T) + p[4] * T^p[5]
end

function DIPPR_visc_fit(T, μ)
    T₀ = sum(T) / length(T)       # Средняя температура
    T_norm = T ./ T₀              # Нормализация температуры
    lnμ = log.(μ)                 # Логарифмирование вязкости

    p₀ = [sum(lnμ) / length(lnμ), 1.0, -1.0, 0.01, 1.0]
    q = curve_fit(DIPPR_fit, T_norm, lnμ, p₀).param

    p = [q[1] - q[3] * log(T₀), q[2] * T₀, q[3], q[4] / T₀^q[5], q[5]]

    return DIPPR(p, minimum(T), maximum(T))
end

function viscosity(model::Andrade, T::Number)    # Динамическая вязкость чистых жидкостей
    A = model.params[1]    # Эмпирические константы уравнения (A, B, C)
    B = model.params[2]
    C = model.params[3]
    return exp(A + B / T + C * log(T))
end

function viscosity(model::DIPPR, T::Number)    # Динамическая вязкость чистых жидкостей
    C₁ = model.params[1]    # Эмпирические константы уравнения (C₁, C₂, C₃, C₄, C₅)
    C₂ = model.params[2]
    C₃ = model.params[3]
    C₄ = model.params[4]
    C₅ = model.params[5]
    return exp(C₁ + C₂ / T + C₃ * log(T) + C₄ * T^C₅)
end

function viscosity(model::PPDS_Liq_Visc, T::Number)    # Динамическая вязкость чистых жидкостей
    A = model.params[1]    # Эмпирические константы уравнения (A, B, C, D, E)
    B = model.params[2]
    C = model.params[3]
    D = model.params[4]
    E = model.params[5]
    return E * exp(A * ((C - T) / (T - D))^(1/3) + B * ((C - T) / (T - D))^(4/3))
end


function select_viscosity_model(substance)

    errors = String[]  # Создаем пустой массив для сохранения ошибок выбора моделей

    # 1. PPDS — модель с наивысшим приоритетом
    try
        return PPDS_params(substance, db)  # Пытаемся получить параметры PPDS из глобальной базы данных
    catch err
        push!(errors, "PPDS: $(sprint(showerror, err))")  # Если PPDS недоступна, сохраняем текст ошибки
    end

    # 2. DIPPR — модель со вторым приоритетом
    try
        return DIPPR_params(substance, db)  # Пытаемся получить параметры DIPPR из глобальной базы данных
    catch err
        push!(errors, "DIPPR: $(sprint(showerror, err))")  # Если DIPPR недоступна, сохраняем текст ошибки
    end

    # 3. Andrade — модель с третьим приоритетом
    try
        return Andrade_params(substance, db)  # Пытаемся получить параметры Andrade из глобальной базы данных
    catch err
        push!(errors, "Andrade: $(sprint(showerror, err))")  # Если Andrade недоступна, сохраняем текст ошибки
    end

    # Если ни одна из трех моделей не подошла, формируем сообщение об ошибке
    throw(ArgumentError(
        "Не удалось подобрать модель вязкости для $substance:\n" *
            join(errors, "\n")  # Объединяем все сохраненные ошибки в одно сообщение
    ))
end

function viscosity(substance::String, T::Number)

    # Проверяем, что температура является конечным положительным числом
    if !isfinite(T) || T <= 0
        throw(DomainError(T, "Температура должна быть положительной"))
    end

    # Выбираем модель вязкости согласно установленному приоритету: сначала PPDS, затем DIPPR и, наконец, Andrade
    model = select_viscosity_model(substance)

    # Рассчитываем динамическую вязкость с помощью выбранной модели
    return viscosity(model, T)
end