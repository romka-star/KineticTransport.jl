using SQLite, DBInterface

db_path = joinpath(@__DIR__, "Data_Base.db")

db = SQLite.DB(db_path)

# Безопасно возвращает первый элемент itr или default, если itr пуст
first_or(itr, default) = (r=first(itr, 1); isempty(r) ? default : r[1])

function CEB_params(substance, db)
    # 1. Ищем ID вещества по подстроке имени
    row = first_or(DBInterface.execute(db, "SELECT ID FROM Substances WHERE Name LIKE ? LIMIT 1", ("%" * substance * "%",)), nothing)

    if row === nothing
        error("Вещества «$substance» нет в базе")
    end

    fid = row.ID

    # 2. Параметры Леннарда-Джонса и Штокмайера из таблицы CEB
    ceb = first_or(DBInterface.execute(db, "SELECT Sigma, Epsilon, Mu FROM CEB WHERE ID = ?", (fid,)), nothing)

    if ceb === nothing
        error("Для вещества ID=$fid нет записи в таблице CEB")
    end

    σ₀, ε, μ = ceb.Sigma, ceb.Epsilon, ceb.Mu

    # 3. Молярная масса из таблицы Substances
    sub = first_or(DBInterface.execute(db, "SELECT M FROM Substances WHERE ID = ?", (fid,)), nothing)

    if sub === nothing
        error("Для вещества ID=$fid нет записи в substances")
    end

    M = sub.M

    return CEB_Visc([σ₀ * 1e-10, ε, μ, M / 1000], ε * 0.1, ε * 100)
end

function Einstein_Stokes_params(substance, db)
    # 1. Ищем ID вещества по подстроке имени
    row = first_or(DBInterface.execute(db, "SELECT ID FROM Substances WHERE Name LIKE ? LIMIT 1", ("%" * substance * "%",)), nothing)

    if row === nothing
        error("Вещества «$substance» нет в базе")
    end

    fid = row.ID

    # 2. Эффективный диаметр молекулы (диаметр столкновения) из таблицы CEB
    ceb = first_or(DBInterface.execute(db, "SELECT Sigma FROM CEB WHERE ID = ?", (fid,)), nothing)

    if ceb === nothing
        error("Для вещества ID=$fid нет записи в таблице CEB")
    end

    σ₀ = ceb.Sigma

    return σ₀ * 1e-10
end

function Andrade_params(substance, db)
    # 1. Ищем ID вещества по подстроке имени
    row = first_or(DBInterface.execute(db, "SELECT ID FROM Substances WHERE Name LIKE ? LIMIT 1", ("%" * substance * "%",)), nothing)

    if row === nothing
        error("Вещества «$substance» нет в базе")
    end

    fid = row.ID

    # 2. Значения вязкости из таблицы VDI (μ1-μ8)
    andrade = first_or(DBInterface.execute(db, "SELECT μ1, μ2, μ3, μ4, μ5, μ6, μ7, μ8 FROM VDI WHERE ID = ?", (fid,)), nothing)

    if andrade === nothing
        error("Для вещества ID=$fid нет записи в таблице VDI")
    end

    # 3. Задаем известные температуры (в Цельсиях)
    T_celsius = [-50.0, -25.0, 0.0, 20.0, 50.0, 100.0, 150.0, 200.0]

    # 4. Собираем сырые данные вязкости из БД в массив
    raw_μ = [andrade.μ1, andrade.μ2, andrade.μ3, andrade.μ4, 
             andrade.μ5, andrade.μ6, andrade.μ7, andrade.μ8]

    # 5. Объединяем T и μ в пары и фильтруем пустые ячейки
    valid_pairs = [(T + 273.15, Float64(μ) / 1000.0) for (T, μ) in zip(T_celsius, raw_μ) 
                   if !ismissing(μ) && μ !== nothing]

    # 6. Проверяем, хватает ли данных для подгонки (для Андраде нужно минимум 3 точки)
    if length(valid_pairs) < 3
        error("Для вещества ID=$fid недостаточно данных (найдено $(length(valid_pairs)) валидных точек, нужно минимум 3)")
    end

    # 7. Разделяем пары на два чистых массива для функции
    T_clean = [T for (T, μ) in valid_pairs]
    μ_clean = [μ for (T, μ) in valid_pairs]

    return Andrade_visc_fit(T_clean, μ_clean)
end

function DIPPR_params(substance, db)
    # 1. Ищем ID вещества по подстроке имени
    row = first_or(DBInterface.execute(db, "SELECT ID FROM Substances WHERE Name LIKE ? LIMIT 1", ("%" * substance * "%",)), nothing)

    if row === nothing
        error("Вещества «$substance» нет в базе")
    end

    fid = row.ID

    # 2. Значения вязкости из таблицы VDI (μ1-μ8)
    dippr = first_or(DBInterface.execute(db, "SELECT μ1, μ2, μ3, μ4, μ5, μ6, μ7, μ8 FROM VDI WHERE ID = ?", (fid,)), nothing)

    if dippr === nothing
        error("Для вещества ID=$fid нет записи в таблице VDI")
    end

    # 3. Задаем известные температуры (в Цельсиях)
    T_celsius = [-50.0, -25.0, 0.0, 20.0, 50.0, 100.0, 150.0, 200.0]

    # 4. Собираем сырые данные вязкости из БД в массив
    raw_μ = [dippr.μ1, dippr.μ2, dippr.μ3, dippr.μ4, 
             dippr.μ5, dippr.μ6, dippr.μ7, dippr.μ8]

    # 5. Объединяем T и μ в пары и фильтруем пустые ячейки
    valid_pairs = [(T + 273.15, Float64(μ) / 1000.0) for (T, μ) in zip(T_celsius, raw_μ) 
                   if !ismissing(μ) && μ !== nothing]

    # 6. Проверяем, хватает ли данных для подгонки (для DIPPR нужно минимум 5 точек)
    if length(valid_pairs) < 5
        error("Для вещества ID=$fid недостаточно данных (найдено $(length(valid_pairs)) валидных точек, нужно минимум 5)")
    end

    # 7. Разделяем пары на два чистых массива для функции
    T_clean = [T for (T, μ) in valid_pairs]
    μ_clean = [μ for (T, μ) in valid_pairs]

    return DIPPR_visc_fit(T_clean, μ_clean)
end

function PPDS_params(substance, db)
    # 1. Ищем ID вещества по подстроке имени
    row = first_or(DBInterface.execute(db, "SELECT ID FROM Substances WHERE Name LIKE ? LIMIT 1", ("%" * substance * "%",)), nothing)

    if row === nothing
        error("Вещества «$substance» нет в базе")
    end

    fid = row.ID

    # 2. Эмпирические константы из таблицы VDI
    ppds = first_or(DBInterface.execute(db, "SELECT A, B, C, D, E FROM VDI WHERE ID = ?", (fid,)), nothing)

    if ppds === nothing
        error("Для вещества ID=$fid нет записи в таблице PPDS")
    end

    A, B, C, D, E = ppds.A, ppds.B, ppds.C, ppds.D, ppds.E


    return PPDS_Liq_Visc([A, B, C, D, E], 0.0, 1000.0)
end
