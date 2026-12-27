# KineticTransport.jl

Расчёт транспортных свойств жидкостей и газов.

| Свойство | Жидкость | Газ |
| :--- | :--- | :--- |
| [Вязкость](viscosity.md) | `Andrade`, `DIPPR`, `PPDS_Liq_Visc`, `Arrhenius` для смеси | `CEB_Visc`, `PPDS_Vap_Visc` |
| [Теплопроводность](conductivity.md) | `PPDS_Liq_Therm` | `CEB_Therm`, `PPDS_Vap_Therm` |
| [Диффузия](diffusion.md) | `Einstein_Stokes_Liq` | `CEB_Diff`, `Einstein_Stokes_Vap` |

## Направления развития

### Модели свободного объёма

Связывают вязкость и диффузию с объёмом, доступным для перемещения молекул. Например, уравнение Дулиттла для вязкости жидкости имеет вид

```math
\mu = A\exp\!\left(B\frac{V_0}{V_f}\right).
```

Здесь ``V_f`` — свободный объём, ``V_0`` — объём, занимаемый молекулами, ``A`` и ``B`` — эмпирические коэффициенты.

### Модели избыточной энтропии

Остаточная энтропия ``s^{\mathrm{res}} = s-s^{\mathrm{ig}}`` — разность молярной энтропии реальной среды и идеального газа при одинаковых температуре и плотности. Пример масштабирования по Розенфельду для вязкости

```math
\mu^* = C\exp\!\left(-a\frac{s^{\mathrm{res}}}{R}\right),
\qquad \mu^* = \frac{\mu}{\rho_N^{2/3}\sqrt{m k_\mathrm{B}T}}.
```

Здесь ``\rho_N`` — число молекул в единице объёма, ``m`` — масса молекулы, ``R`` — газовая постоянная, ``C`` и ``a`` — эмпирические коэффициенты.

## Параметры CEB

Порядок параметров: диаметр столкновения ``\sigma_0`` в м, энергетический параметр ``\varepsilon/k_\mathrm B`` в К, дипольный момент в дебаях, молярная масса ``M`` в кг/моль. Температура ``T`` задаётся в К, масса одной молекулы ``m=M/N_\mathrm A``.

``\Omega_{11}`` и ``\Omega_{22}`` — приведённые интегралы столкновения, ``A^*,C^*,E^*`` — их табличные отношения. Интегралы интерполируются по таблице III [статьи](#polar).

## Источники

### [Transport Properties of Polar Gases](@id polar)

[Статья, 1961](https://doi.org/10.1063/1.1732130).

### [PhysPropMeth_Models.pdf](@id aspen)

[Руководство Aspen Plus 10.1](https://sites.chemengr.ucsb.edu/%7Eceweb/courses/che184b/aspenplus/PhysPropMeth%26Models.pdf).

### [Correlation and Estimation of Transport Properties](@id translation)

Перевод § 3.4 [учебника Chemical Thermodynamics for Process Simulation](https://www.wiley-vch.de/de/fachgebiete/ingenieurwesen/chemical-thermodynamics-for-process-simulation-978-3-527-34325-6). Номера уравнений приведены по переводу.
