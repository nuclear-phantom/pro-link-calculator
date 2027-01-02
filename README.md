# ProLink Calculator v10

Kinematic solver and geometry optimizer for a moving-pivot Honda Pro-Link rear suspension linkage. Given target wheel travel, effective shock stroke, and desired leverage ratio (LR) progression, the script generates a target `LR(y)` curve automatically, optimizes pull-rod and rocker triangle dimensions without coordinate hints (locking the assembly branch via side signs and `P3.x > P2.x` at `0 deg`), pulls full-compression wheel height to `wheel_y_max`, limits `P3` projection along the swingarm axis, enforces minimum transmission angles and shock clearances to both frame anchor `B` and swingarm ear `P1`, and plots linkage geometry, animation, leverage ratio, shock compression with a bump-stop contact marker, and the shock-to-`(P1–P2)` transmission angle.

## Files

- `prolink_calculator-v10_ru-v4.py` — Russian comments, console report, and plot labels
- `prolink_calculator-v10_en.py` — English comments, console report, and plot labels

## Requirements

- Python 3.9+
- `numpy`
- `scipy`
- `matplotlib`

Install dependencies:

```bash
py -m pip install numpy scipy matplotlib
```

## Usage

Run either script directly:

```bash
py prolink_calculator-v10_en.py
py prolink_calculator-v10_ru-v4.py
```

Each run prints the optimized link lengths, computed joint positions `P2` and `P3` at horizontal swingarm (`0 deg`), top-out and full-travel swingarm angles, top-out and full-compression wheel axle heights (`Y`), bump-stop engagement point, RMSE against the target curve, quadratic fit equations, minimum transmission angles, full shock-to-`(P1–P2)` angle range (`0–180 deg`), minimum clearances from the shock segment to `B` and `P1`, maximum `P3` projection along the swingarm axis from `P1`, and a table comparing target vs. actual LR across travel, then opens five Matplotlib windows:

1. Mechanism positions at full top-out, mid-stroke, and full travel with the target `wheel_y_max` line.
2. Live kinematics animation with a `[BUMPSTOP]` / `[ОТБОЙНИК]` indicator.
3. Leverage ratio curve with vertically stacked legend and dimension boxes in the bottom-left corner plus the bump-stop contact marker.
4. Shock compression vs. wheel travel curve with full-stroke and bump-stop lines.
5. Transmission angle (`0–180 deg`) between the shock axis (`P2 -> shock_top`) and segment `P1–P2` across wheel travel, showing the `45°–135°` high-durability zone, `90°` optimum, `35° / 145°` allowable limits, and bump-stop touch marker.

### Tips for PyCharm Users

- If PyCharm loads the CPU heavily while editing or running the scripts, enable **Power Save Mode** via `File -> Power Save Mode` to pause background indexing and code inspections.
- To run the live kinematics animation (`FuncAnimation`) instead of static snapshots inside the IDE tool window, open `Settings -> Tools -> Python Plots`, uncheck **Show plots in tool window**, click **Apply** and **OK**, and re-run the script.

## Geometry Parameters (`Geometry`)

All linear dimensions are in millimeters (`mm`) and angles in degrees (`deg`). Frame-fixed coordinates use the swingarm pivot as the origin `(0, 0)`, with `+X` pointing toward the rear axle at horizontal swingarm (`angle = 0 deg`) and `+Y` pointing upward.

| Parameter | Default | Description |
| --- | --- | --- |
| `swingarm_length` | `630.0` | Distance from swingarm pivot `(0, 0)` to rear axle |
| `link_length` | `120.0` | Initial pull-rod length between frame pivot `B` and rocker joint `P3` |
| `rocker_pivot_local` | `(200.000, -35.000)` | Swingarm-mounted rocker pivot `P1` at horizontal swingarm (`0 deg`) |
| `link_anchor_frame` | `(80.000, -141.000)` | Frame-mounted pull-rod anchor `B` |
| `shock_top_frame` | `(3.000, 260.000)` | Upper shock mount on the frame |
| `p3_side_sign` | `-1` | Side sign of `P3` relative to directed segment `B -> P1` at assembly start (`0 deg`) |
| `p2_side_sign` | `-1` | Side sign of `P2` relative to directed segment `P1 -> P3` at assembly start (`0 deg`) |
| `require_p3_right_of_p2` | `True` | Enforces `P3.x > P2.x` at assembly start (`0 deg`) instead of `p2_hint` / `p3_hint` |
| `p1_p2` | `70.0` | Initial rocker side length between `P1` and `P2` |
| `p2_p3` | `70.0` | Initial rocker side length between `P2` and `P3` |
| `p3_p1` | `70.0` | Initial rocker side length between `P3` and `P1` |
| `shock_extended` | `440.0` | Eye-to-eye shock length at full top-out |
| `shock_stroke` | `100.0` | Total effective shock stroke including bump-stop compression (`75 mm` free + `~25 mm` compressed MCU bump stop from a `40 mm` bump stop) |
| `bumpstop_touch` | `75.0` | Shock compression at initial bump-stop contact (marked on plots, animation, and console output) |
| `wheel_travel` | `320.0` | Target vertical rear-axle travel from full top-out to full bottom-out |
| `wheel_y_max` | `100.0` | Target top wheel-axle height above swingarm pivot `(0, 0)` at full compression |
| `target_drop_pct` | `26.1` | Desired LR drop from top-out to bottom-out in percent |
| `target_curvature` | `0.35` | Arch factor controlling mid-stroke shape (`0` = linear, `> 0` = convex rally arch, `< 0` = concave) |
| `target_points` | `11` | Number of sample points generated in the `TARGET` lookup table |

## Optimization Bounds and Constraints

| Constant | Default | Description |
| --- | --- | --- |
| `BOUNDS["link_length"]` | `(100.0, 160.0)` | Allowed range for pull-rod `B–P3`, mm |
| `BOUNDS["p1_p2"]` | `(50.0, 100.0)` | Allowed range for rocker side `P1–P2`, mm |
| `BOUNDS["p2_p3"]` | `(50.0, 100.0)` | Allowed range for rocker side `P2–P3`, mm |
| `BOUNDS["p3_p1"]` | `(50.0, 100.0)` | Allowed range for rocker side `P3–P1`, mm |
| `MIN_TRANSMISSION_DEG` | `35.0` | Minimum allowed transmission angle `gamma` (enforced via `|sin(gamma)| >= sin(35 deg)`) on both pull-rod `B–P3` and shock `P2` |
| `TRANSMISSION_WEIGHT` | `500.0` | Quadratic penalty weight applied when `min |sin(gamma)|` drops below threshold |
| `MIN_SHOCK_B_CLEARANCE_MM` | `30.0` | Minimum allowed point-to-segment distance from frame anchor `B` to shock line segment `P2–shock_top` across travel, mm |
| `MIN_SHOCK_P1_CLEARANCE_MM` | `30.0` | Minimum allowed point-to-segment distance from swingarm ear `P1` to shock line segment `P2–shock_top` across travel, mm |
| `CLEARANCE_WEIGHT` | `5.0` | Quadratic penalty weight applied when shock-to-`B` or shock-to-`P1` clearance falls below its limit |
| `MAX_P3_ALONG_SWINGARM_MM` | `100.0` | Maximum allowed projection of `(P3 - P1)` along the unit swingarm axis toward the wheel axle across travel, mm |
| `P3_SWINGARM_WEIGHT` | `5.0` | Quadratic penalty weight applied when `P3` projection along the swingarm axis exceeds `MAX_P3_ALONG_SWINGARM_MM` |
| `WHEEL_TOP_WEIGHT` | `2.0` | Two-sided quadratic penalty weight pulling full-compression wheel axle height toward `wheel_y_max` |

Optimization uses `scipy.optimize.minimize` with `Nelder-Mead` (`maxiter = 450`, `xatol = 0.05`, `fatol = 1e-5`), minimizing mean squared LR error at the `TARGET` points, total shock stroke mismatch, transmission-angle penalty, shock clearance penalties, `P3` swingarm projection penalty, and top wheel-height deviation.

## Target Curve Formula (`make_target_curve`)

By definition, instantaneous leverage ratio relates vertical wheel displacement $y \in [0, Y]$ and shock compression $s \in [0, S]$:

$$\text{LR}(y) = \frac{dy}{ds} \quad \Longrightarrow \quad S = \int_{0}^{Y} \frac{dy}{\text{LR}(y)}$$

To guarantee that any target curve integrates exactly to `shock_stroke` ($S$) over `wheel_travel` ($Y$), `make_target_curve` separates the curve into a starting scale factor $\text{LR}_0$ and a normalized shape function $f(u)$ over dimensionless wheel travel $u = y / Y \in [0, 1]$:

$$\text{LR}(y) = \text{LR}_0 \cdot f(u), \qquad f(u) = 1 - d \cdot \bigl((1 - k) u + k u^2\bigr)$$

where:

- $d =$ `drop_pct` $/ 100$ is the fractional drop in LR from top-out ($f(0) = 1$) to bottom-out ($f(1) = 1 - d$).
- $k =$ `curvature` shapes mid-stroke progression:
  - $k = 0$: strictly linear decrease in `LR(y)`.
  - $k = 0.35$: gentle convex rally arch (slower LR drop near sag, faster ramp-up approaching bottom-out).
  - $k < 0$: concave curve with steeper early progression and flatter end-stroke.

Factoring $\text{LR}_0$ out of the stroke integral gives a closed-form solution evaluated with trapezoidal integration (`np.trapezoid`, falling back to `np.trapz` on NumPy 1.x) on the same $N$-point grid `y = np.linspace(0.0, wheel_travel, n_points)`:

$$\text{LR}_0 = \frac{1}{S} \int_{0}^{Y} \frac{dy}{f(y / Y)}$$

With the default values (`Y = 320.0 mm`, `S = 100.0 mm`, `drop_pct = 26.1`, `curvature = 0.35`, `n_points = 11`), `make_target_curve` produces `LR` tapering smoothly from `3.646` at top-out to `2.694` at full bottom-out while integrating to `100.00 mm` of shock stroke.

---

# ProLink Calculator v10 (Русский)

Расчет кинематики и оптимизатор геометрии рычажной задней подвески типа Honda Pro-Link с подвижной осью коромысла на маятнике. По заданному ходу колеса, рабочему ходу штока амортизатора и желаемому падению коэффициента рычажности (LR) скрипт автоматически строит целевую кривую `LR(y)`, подбирает длины тяги и сторон треугольного коромысла без опорных координат (фиксируя сборочную ветвь по знакам сторон и условию `P3.x > P2.x` при `0 deg`), подтягивает верхнюю точку оси колеса на полном сжатии к `wheel_y_max`, ограничивает вылет точки `P3` вдоль оси маятника, контролирует минимальные углы передачи усилия и зазоры от отрезка амортизатора до шарнира рамы `B` и уха маятника `P1`, а также строит графики механизма, анимацию, кривую LR, ход штока с отметкой касания отбойника и график угла между осью амортизатора и отрезком `P1–P2`.

## Файлы

- `prolink_calculator-v10_ru-v4.py` — комментарии, консольный отчет и подписи графиков на русском языке
- `prolink_calculator-v10_en.py` — комментарии, консольный отчет и подписи графиков на английском языке

## Требования

- Python 3.9+
- `numpy`
- `scipy`
- `matplotlib`

Установка зависимостей:

```bash
py -m pip install numpy scipy matplotlib
```

## Запуск

Запустите нужную версию скрипта:

```bash
py prolink_calculator-v10_ru-v4.py
py prolink_calculator-v10_en.py
```

После расчета скрипт выводит в консоль подобранные длины звеньев, расчетные координаты `P2` и `P3` при горизонтальном маятнике (`0 deg`), углы маятника на полном отбое и полном ходе, высоту оси колеса (`Y`) на отбое и полном сжатии, точку касания отбойника, СКО (RMSE) относительно целевой кривой, уравнения квадратичной аппроксимации, минимальные углы передачи усилия, полный диапазон угла между осью амортизатора и отрезком `P1–P2` (`0–180 deg`), минимальные зазоры от отрезка амортизатора до `B` и `P1`, максимальный вылет `P3` от `P1` вдоль оси маятника и таблицу сравнения целевого и фактического LR, после чего открывает пять окон Matplotlib:

1. Положения механизма на полном отбое, в середине хода и на полном ходе с целевой линией `wheel_y_max`.
2. Анимация кинематики с индикатором `[ОТБОЙНИК]` / `[BUMPSTOP]`.
3. График коэффициента рычажности LR с легендой и блоком размеров друг под другом в левом нижнем углу и отметкой касания отбойника.
4. График сжатия амортизатора относительно хода колеса с линиями полного хода и касания отбойника.
5. График угла передачи усилия (`0–180 deg`) между осью амортизатора (`P2 -> shock_top`) и отрезком `P1–P2` по ходу колеса с ресурсной зоной `45°–135°`, оптимумом `90°`, границами допуска `35° / 145°` и отметкой касания отбойника.

### Советы для пользователей PyCharm

- Если PyCharm сильно нагружает процессор при редактировании или запуске скриптов, включите **Power Save Mode** (`File -> Power Save Mode`), чтобы приостановить фоновую индексацию и инспекции кода.
- Чтобы вместо статичных снимков во встроенном окне работала живая анимация (`FuncAnimation`), откройте `Settings -> Tools -> Python Plots`, снимите галочку **Show plots in tool window**, нажмите **Apply** и **OK**, затем перезапустите скрипт.

## Параметры геометрии (`Geometry`)

Все линейные размеры заданы в миллиметрах (`mm`), углы — в градусах (`deg`). Начало системы координат находится в оси маятника `(0, 0)`: ось `+X` направлена к оси заднего колеса при горизонтальном маятнике (`angle = 0 deg`), ось `+Y` — вверх.

| Параметр | По умолчанию | Описание |
| --- | --- | --- |
| `swingarm_length` | `630.0` | Расстояние от оси маятника `(0, 0)` до оси заднего колеса |
| `link_length` | `120.0` | Начальная длина тяги (линка) между шарниром рамы `B` и точкой `P3` |
| `rocker_pivot_local` | `(200.000, -35.000)` | Ухо маятника `P1` при горизонтальном маятнике (`0 deg`) |
| `link_anchor_frame` | `(80.000, -141.000)` | Шарнир крепления тяги (линка) на раме `B` |
| `shock_top_frame` | `(3.000, 260.000)` | Верхнее крепление амортизатора на раме |
| `p3_side_sign` | `-1` | Знак стороны точки `P3` относительно направленного отрезка `B -> P1` при старте (`0 deg`) |
| `p2_side_sign` | `-1` | Знак стороны точки `P2` относительно направленного отрезка `P1 -> P3` при старте (`0 deg`) |
| `require_p3_right_of_p2` | `True` | Проверка условия `P3.x > P2.x` при старте сборки (`0 deg`) вместо `p2_hint` / `p3_hint` |
| `p1_p2` | `70.0` | Начальная длина стороны коромысла между `P1` и `P2` |
| `p2_p3` | `70.0` | Начальная длина стороны коромысла между `P2` и `P3` |
| `p3_p1` | `70.0` | Начальная длина стороны коромысла между `P3` и `P1` |
| `shock_extended` | `440.0` | Длина амортизатора по осям ушей на полном отбое |
| `shock_stroke` | `100.0` | Полный рабочий ход штока с учетом сжатия отбойника (`75 mm` свободно + `~25 mm` сжатия отбойника MCU высотой `40 mm`) |
| `bumpstop_touch` | `75.0` | Сжатие штока в точке касания отбойника (отмечается на графиках, в анимации и в консоли) |
| `wheel_travel` | `320.0` | Целевой вертикальный ход оси заднего колеса от отбоя до полного сжатия |
| `wheel_y_max` | `100.0` | Целевая высота оси колеса над осью маятника `(0, 0)` на полном сжатии |
| `target_drop_pct` | `26.1` | Желаемое падение LR от полного отбоя до полного сжатия, `%` |
| `target_curvature` | `0.35` | Коэффициент формы середины хода (`0` — прямая, `> 0` — выпуклая раллийная дуга, `< 0` — вогнутая) |
| `target_points` | `11` | Число расчетных точек в генерируемой таблице `TARGET` |

## Границы и ограничения оптимизации

| Константа | По умолчанию | Описание |
| --- | --- | --- |
| `BOUNDS["link_length"]` | `(100.0, 160.0)` | Допустимый диапазон длины тяги `B–P3`, мм |
| `BOUNDS["p1_p2"]` | `(50.0, 100.0)` | Допустимый диапазон стороны коромысла `P1–P2`, мм |
| `BOUNDS["p2_p3"]` | `(50.0, 100.0)` | Допустимый диапазон стороны коромысла `P2–P3`, мм |
| `BOUNDS["p3_p1"]` | `(50.0, 100.0)` | Допустимый диапазон стороны коромысла `P3–P1`, мм |
| `MIN_TRANSMISSION_DEG` | `35.0` | Минимальный допустимый угол передачи усилия `gamma` (проверяется через `|sin(gamma)| >= sin(35 deg)`) для пары тяги `B–P3` и амортизатора `P2` |
| `TRANSMISSION_WEIGHT` | `500.0` | Вес квадратичного штрафа при падении `min |sin(gamma)|` ниже порога |
| `MIN_SHOCK_B_CLEARANCE_MM` | `30.0` | Минимальное расстояние от шарнира рамы `B` до отрезка амортизатора `P2–shock_top` по всему ходу, мм |
| `MIN_SHOCK_P1_CLEARANCE_MM` | `30.0` | Минимальное расстояние от уха маятника `P1` до отрезка амортизатора `P2–shock_top` по всему ходу, мм |
| `CLEARANCE_WEIGHT` | `5.0` | Вес квадратичного штрафа при нарушении зазора от амортизатора до `B` или `P1` |
| `MAX_P3_ALONG_SWINGARM_MM` | `100.0` | Максимальная проекция вектора `(P3 - P1)` на единичную ось маятника в сторону оси колеса по всему ходу, мм |
| `P3_SWINGARM_WEIGHT` | `5.0` | Вес квадратичного штрафа при превышении вылета `P3` сверх `MAX_P3_ALONG_SWINGARM_MM` |
| `WHEEL_TOP_WEIGHT` | `2.0` | Вес двустороннего квадратичного штрафа, подтягивающего высоту оси колеса на полном сжатии к `wheel_y_max` |

Оптимизация выполняется методом `Nelder-Mead` из `scipy.optimize.minimize` (`maxiter = 450`, `xatol = 0.05`, `fatol = 1e-5`) и минимизирует среднеквадратичную ошибку LR по точкам `TARGET`, отклонение полного хода штока, штрафы по углам передачи усилия, зазорам амортизатора, вылету `P3` вдоль маятника и высоте верхней точки колеса.

## Формула целевой кривой (`make_target_curve`)

По определению мгновенный коэффициент рычажности связывает вертикальное перемещение колеса $y \in [0, Y]$ и сжатие штока амортизатора $s \in [0, S]$:

$$\text{LR}(y) = \frac{dy}{ds} \quad \Longrightarrow \quad S = \int_{0}^{Y} \frac{dy}{\text{LR}(y)}$$

Чтобы целевая кривая точно интегрировалась в `shock_stroke` ($S$) на ходе колеса `wheel_travel` ($Y$), функция `make_target_curve` разделяет ее на начальный масштаб $\text{LR}_0$ и нормированную функцию формы $f(u)$ от безразмерного хода $u = y / Y \in [0, 1]$:

$$\text{LR}(y) = \text{LR}_0 \cdot f(u), \qquad f(u) = 1 - d \cdot \bigl((1 - k) u + k u^2\bigr)$$

где:

- $d =$ `drop_pct` $/ 100$ — относительное падение LR от полного отбоя ($f(0) = 1$) до полного сжатия ($f(1) = 1 - d$).
- $k =$ `curvature` задает форму середины хода:
  - $k = 0$: строго линейное убывание `LR(y)`.
  - $k = 0.35$: плавная выпуклая раллийная дуга (медленное падение LR около сэга и более быстрый рост прогрессии ближе к пробою).
  - $k < 0$: вогнутая кривая с более ранней прогрессией в начале хода и более пологим концом.

Вынос $\text{LR}_0$ за знак интеграла дает замкнутую формулу, вычисляемую методом трапеций (`np.trapezoid` с откатом на `np.trapz` для NumPy 1.x) на той же сетке из $N$ точек `y = np.linspace(0.0, wheel_travel, n_points)`:

$$\text{LR}_0 = \frac{1}{S} \int_{0}^{Y} \frac{dy}{f(y / Y)}$$

При значениях по умолчанию (`Y = 320.0 mm`, `S = 100.0 mm`, `drop_pct = 26.1`, `curvature = 0.35`, `n_points = 11`) функция `make_target_curve` строит плавное снижение `LR` от `3.646` на полном отбое до `2.694` на полном сжатии с точным интегралом хода штока `100.00 mm`.
