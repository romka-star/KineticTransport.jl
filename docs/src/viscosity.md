# Динамическая вязкость

Динамическая вязкость характеризует сопротивление среды сдвигу. В ньютоновской жидкости она связывает касательное напряжение с градиентом скорости: ``\tau=\mu\,\mathrm{d}u/\mathrm{d}y``. [Перевод, § 3.4.1, (3.106)](@ref translation).

Входная температура ``T`` в К, результат ``\mu`` в Па·с. Коэффициенты должны соответствовать этим единицам.

## Жидкость

```math
\begin{aligned}
\text{Andrade:}\quad &\mu=\exp(A+B/T+C\ln T),\\
\text{DIPPR:}\quad &\mu=\exp(C_1+C_2/T+C_3\ln T+C_4T^{C_5}),\\
\text{PPDS:}\quad &\mu=E\exp(Aq^{1/3}+Bq^{4/3}),\qquad q=\frac{C-T}{T-D}.
\end{aligned}
```

Векторы коэффициентов по порядку: `[A, B, C]`, `[C₁, C₂, C₃, C₄, C₅]`, `[A, B, C, D, E]`. Для вещественного расчёта PPDS нужны ``q\ge0`` и ``T\ne D``. [Aspen Plus, с. 3-130](@ref aspen), [перевод, (3.109)–(3.110)](@ref translation).

Для смеси `Arrhenius` использует ``\mu_\mathrm{mix}=\exp(\sum_i x_i\ln\mu_i)``. Мольные доли в сумме дают 1, их порядок совпадает с порядком моделей компонентов. [Перевод, (3.116)](@ref translation).

```julia
viscosity(Andrade([-12.0, 1500.0, 0.0], 280.0, 350.0), 300.0)
# ≈ 9.12e-4 Па·с
```

## Газ

`CEB_Visc` рассчитывает вязкость разреженного газа.

```math
\mu=\frac5{16}\frac{\sqrt{mk_\mathrm BT/\pi}}{\sigma_0^2\Omega_{22}}
     \left[1+\frac3{196}(8E^*-7)^2\right].
```

`PPDS_Vap_Visc` использует полином ``\mu=A+BT+CT^2+DT^3+ET^4``. [Transport Properties of Polar Gases, (5), (9)](@ref polar), [перевод, (3.121)](@ref translation).
