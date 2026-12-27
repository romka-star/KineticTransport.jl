using LsqFit    # Пакет для аппроксимации данных методом наименьших квадратов

@doc raw"""
    Andrade_fit(T, p)

Вычислить вязкость в Па·с по корреляции Андраде для температур `T` в К.
Вектор `p = [A, B, C]` задаёт коэффициенты модели. Функция используется
в `Andrade_visc_fit` при подгонке по экспериментальным значениям вязкости.
"""
function Andrade_fit(T, p)
    return @. exp(p[1] + p[2] / T + p[3] * log(T))
end

@doc raw"""
    Andrade_visc_fit(T, μ)

Подобрать коэффициенты модели `Andrade` методом наименьших квадратов по
парным наблюдениям температуры `T` в К и динамической вязкости `μ` в Па·с.
Возвращает модель с границами `minimum(T)` и `maximum(T)`.
"""
function Andrade_visc_fit(T, μ)
    p₀ = [1.0, 2.0, -3.0]    # Начальные приближения для эмпирических констант
    p = curve_fit(Andrade_fit, T, μ, p₀).param
    return Andrade(p, minimum(T), maximum(T))
end

@doc raw"""
    DIPPR_fit(T, p)

Вычислить логарифм динамической вязкости по форме DIPPR с коэффициентами
`p = [C₁, C₂, C₃, C₄, C₅]`. При подгонке в `DIPPR_visc_fit` аргумент `T`
содержит положительные температуры, делённые на их среднее.
"""
function DIPPR_fit(T, p)
    return @. p[1] + p[2] / T + p[3] * log(T) + p[4] * T^p[5]
end

@doc raw"""
    DIPPR_visc_fit(T, μ)

Подобрать модель `DIPPR` по парным наблюдениям температуры `T` в К
и положительной динамической вязкости `μ` в Па·с. Подгонка выполняется
для `log.(μ)` при температурах, делённых на их среднее. Возвращаемые
коэффициенты пересчитаны для абсолютной температуры в К, а границы модели
равны минимальной и максимальной температурам наблюдений.
"""
function DIPPR_visc_fit(T, μ)
    T₀ = sum(T) / length(T)       # Средняя температура
    T_norm = T ./ T₀              # Нормализация температуры
    lnμ = log.(μ)                 # Логарифмирование вязкости

    p₀ = [sum(lnμ) / length(lnμ), 1.0, -1.0, 0.01, 1.0]
    q = curve_fit(DIPPR_fit, T_norm, lnμ, p₀).param

    p = [q[1] - q[3] * log(T₀), q[2] * T₀, q[3], q[4] / T₀^q[5], q[5]]

    return DIPPR(p, minimum(T), maximum(T))
end

@doc raw"""
    viscosity(model::Andrade, T::Number)

Рассчитать динамическую вязкость чистой жидкости по корреляции Андраде.

```math
\mu(T) = \exp\left(A + \frac{B}{T} + C\ln T\right).
```

`model.params` содержит коэффициенты в порядке `[A, B, C]`. Передайте
температуру `T` в К. Результат выражается в Па·с при соответствующей
калибровке коэффициентов. Температурные границы модели носят справочный
характер.

# Пример

```julia
model = Andrade([-12.0, 1500.0, 0.0], 280.0, 350.0)
viscosity(model, 300.0) # ≈ 9.12e-4 Па·с
```

Трёхпараметрическая форма приведена в [Aspen Plus](https://sites.chemengr.ucsb.edu/~ceweb/courses/che184b/aspenplus/PhysPropMeth%26Models.pdf), с. 3-130.
"""
function viscosity(model::Andrade, T::Number)    # Динамическая вязкость чистых жидкостей
    A = model.params[1]    # Эмпирические константы уравнения (A, B, C)
    B = model.params[2]
    C = model.params[3]
    return exp(A + B / T + C * log(T))
end

@doc raw"""
    viscosity(model::DIPPR, T::Number)

Рассчитать динамическую вязкость чистой жидкости по корреляции DIPPR.

```math
\mu(T) = \exp\left(C_1+\frac{C_2}{T}+C_3\ln T+C_4T^{C_5}\right).
```

`model.params` содержит `[C₁, C₂, C₃, C₄, C₅]`. Передайте положительную
температуру `T` в К. Результат выражается в Па·с при соответствующей
калибровке коэффициентов. Температурные границы модели носят справочный
характер.

См. [Aspen Plus](https://sites.chemengr.ucsb.edu/~ceweb/courses/che184b/aspenplus/PhysPropMeth%26Models.pdf), с. 3-130, и [Gmehling и соавт.](https://www.wiley-vch.de/de/fachgebiete/ingenieurwesen/chemical-thermodynamics-for-process-simulation-978-3-527-34325-6), уравнение (3.109).
"""
function viscosity(model::DIPPR, T::Number)    # Динамическая вязкость чистых жидкостей
    C₁ = model.params[1]    # Эмпирические константы уравнения (C₁, C₂, C₃, C₄, C₅)
    C₂ = model.params[2]
    C₃ = model.params[3]
    C₄ = model.params[4]
    C₅ = model.params[5]
    return exp(C₁ + C₂ / T + C₃ * log(T) + C₄ * T^C₅)
end

@doc raw"""
    viscosity(model::PPDS_Liq_Visc, T::Number)

Рассчитать динамическую вязкость чистой жидкости по корреляции PPDS.

```math
q = \frac{C-T}{T-D}, \qquad
\mu(T) = E \exp\left(A q^{1/3} + B q^{4/3}\right).
```

`model.params` содержит `[A, B, C, D, E]`. Температура `T` и коэффициенты
`C` и `D` выражаются в К. Если `E` задан в Па·с, результат имеет ту же
единицу. Для вещественного расчёта в текущей реализации нужны `T ≠ D`
и `q ≥ 0`.

См. [Gmehling и соавт.](https://www.wiley-vch.de/de/fachgebiete/ingenieurwesen/chemical-thermodynamics-for-process-simulation-978-3-527-34325-6), уравнение (3.110).
"""
function viscosity(model::PPDS_Liq_Visc, T::Number)    # Динамическая вязкость чистых жидкостей
    A = model.params[1]    # Эмпирические константы уравнения (A, B, C, D, E)
    B = model.params[2]
    C = model.params[3]
    D = model.params[4]
    E = model.params[5]
    return E * exp(A * ((C - T) / (T - D))^(1/3) + B * ((C - T) / (T - D))^(4/3))
end


@doc raw"""
    select_viscosity_model(substance)

Выбрать модель вязкости чистой жидкости по названию вещества. Параметры
ищутся в подключённой базе SQLite в порядке PPDS, DIPPR, Andrade.
Функция возвращает первую найденную модель или выбрасывает `ArgumentError`
с причинами, по которым не удалось применить каждый вариант.
При выборе используется наличие параметров без учёта температуры расчёта.
"""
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

@doc raw"""
    viscosity(substance::String, T::Number)

Рассчитать динамическую вязкость чистой жидкости в Па·с при температуре `T`
в К. Модель выбирается из базы SQLite по названию `substance` с приоритетом
PPDS, DIPPR, Andrade. Если температура неположительна или неконечна,
выбрасывается `DomainError`.
"""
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