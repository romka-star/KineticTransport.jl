# Диффузия

Молекулярная диффузия — перенос вещества за счёт теплового движения молекул. В первом законе Фика коэффициент диффузии связывает диффузионный поток с градиентом состава. [Перевод, § 3.4.6, (3.163)](@ref translation).

## Самодиффузия газа

`CEB_Diff` вычисляет коэффициент самодиффузии чистого разреженного газа в м²/с. ``T`` задаётся в К, абсолютное давление ``P`` — в Па. [Transport Properties of Polar Gases, (7)–(9)](@ref polar).

```math
n=\frac{P}{k_\mathrm BT},\qquad
D_{11}=\frac3{8n}\frac{\sqrt{k_\mathrm BT/(\pi m)}}{\sigma_0^2\Omega_{11}}
\left[1+\frac{(6C^*-5)^2}{8(2A^*+5)}\right].
```

```julia
model = CEB_Diff([3.798e-10, 71.4, 0.0, 0.028], 7.14, 7140.0)
diffusion_coefficient(model, 285.6, 101_325.0) # ≈ 1.89e-5 м²/с
```

## Сферические частицы

Модель для жидкости — `Einstein_Stokes_Liq`. Для газа используется `Einstein_Stokes_Vap` с поправкой Каннингема. Радиус частицы ``r`` задаётся в м, динамическая вязкость среды ``\mu`` — в Па·с, результат ``D`` — в м²/с.

```math
\begin{aligned}
D_\mathrm{liq}&=\frac{k_\mathrm BT}{6\pi\mu r},\\
D_\mathrm{gas}&=\frac{k_\mathrm BT\, C_\mathrm c}{6\pi\mu r},\\
C_\mathrm c&=1+\frac{\ell}{r}\left(1.257+0.4e^{-1.1r/\ell}\right),
\qquad \ell=\frac{k_\mathrm BT}{\sqrt2\,P\pi\sigma_0^2}.
\end{aligned}
```
