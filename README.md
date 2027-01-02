# Honda Pro-Link Rear Suspension Kinematics & Leverage Ratio Calculator (v10)

[English](#english) | [Русский](#русский)

---

## English

**ProLink Calculator v10** is a Python kinematic solver and geometry optimizer for moving-pivot **Honda Pro-Link** rising-rate motorcycle rear suspension linkages (swingarm, triangular rocker link, and pull-rod / dogbone). Given target rear wheel travel, effective shock stroke, and desired **leverage ratio (LR)** progression, the script generates a target `LR(y)` curve automatically, optimizes pull-rod and rocker triangle dimensions without coordinate hints (locking the assembly branch via side signs and `P3.x > P2.x` at `0 deg`), pulls full-compression wheel height to `wheel_y_max`, limits `P3` projection along the swingarm axis, enforces minimum transmission angles and shock clearances to both frame anchor `B` and swingarm ear `P1`, and plots linkage geometry, live animation, leverage ratio, shock compression with a bump-stop contact marker, and the shock-to-`(P1–P2)` transmission angle.

![Honda Pro-Link leverage ratio curve, shock compression plot, and linkage geometry](prolink_v10_preview.png)

### Files

- `prolink_calculator-v10_ru.py` — Russian comments, console report, and plot labels
- `prolink_calculator-v10_en.py` — English comments, console report, and plot labels

### Requirements & Installation

- Python 3.9+
- `numpy`
- `scipy`
- `matplotlib`

Install dependencies:

```bash
py -m pip install numpy scipy matplotlib
```

### Usage & Output Plots

Run either script directly:

```bash
py prolink_calculator-v10_en.py
py prolink_calculator-v10_ru.py
```

Each run prints the optimized link lengths, computed joint positions `P2` and `P3` at horizontal swingarm (`0 deg`), top-out and full-travel swingarm angles, top-out and full-compression wheel axle heights (`Y`), bump-stop engagement point, RMSE against the target curve, quadratic fit equations, minimum transmission angles, full shock-to-`(P1–P2)` angle range (`0–180 deg`), minimum clearances from the shock segment to `B` and `P1`, maximum `P3` projection along the swingarm axis from `P1`, and a table comparing target vs. actual LR across travel, then opens five Matplotlib windows:

1. Mechanism positions at full top-out, mid-stroke, and full travel with the target `wheel_y_max` line.
2. Live kinematics animation with a `[BUMPSTOP]` / `[ОТБОЙНИК]` indicator.
3. Leverage ratio curve with vertically stacked legend and dimension boxes in the bottom-left corner plus the bump-stop contact marker.
4. Shock compression vs. wheel travel curve with full-stroke and bump-stop lines.
5. Transmission angle (`0–180 deg`) between the shock axis (`P2 -> shock_top`) and segment `P1–P2` across wheel travel, showing the `45°–135°` high-durability zone, `90°` optimum, `35° / 145°` allowable limits, and bump-stop touch marker.

#### Tips for PyCharm Users

- If PyCharm loads the CPU heavily while editing or running the scripts, enable **Power Save Mode** via `File -> Power Save Mode` to pause background indexing and code inspections.
- To run the live kinematics animation (`FuncAnimation`) instead of static snapshots inside the IDE tool window, open `Settings -> Tools -> Python Plots`, uncheck **Show plots in tool window**, click **Apply** and **OK**, and re-run the script.

### Rear Suspension Geometry Parameters (`Geometry`)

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

### Linkage Optimization Bounds, Transmission Angles & Clearances

| Constant | Default | Description |
| --- | --- | --- |
| `BOUNDS["link_length"]` | `(100.0, 160.0)` | Allowed range for pull-rod `B–P3`, mm |
| `BOUNDS["p1_p2"]` | `(50.0, 100.0)` | Allowed range for rocker side `P1–P2`, mm |
| `BOUNDS["p2_p3"]` | `(50.0, 100.0)` | Allowed range for rocker side `P2–P3`, mm |
| `BOUNDS["p3_p1"]` | `(50.0, 100.0)` | Allowed range for rocker side `P3–P1`, mm |
| `MIN_TRANSMISSION_DEG` | `35.0` | Minimum allowed transmission angle `gamma` (enforced via `\|sin(gamma)\| >= sin(35 deg)`) on both pull-rod `B–P3` and shock `P2` |
| `TRANSMISSION_WEIGHT` | `500.0` | Quadratic penalty weight applied when `min \|sin(gamma)\|` drops below threshold |
| `MIN_SHOCK_B_CLEARANCE_MM` | `30.0` | Minimum allowed point-to-segment distance from frame anchor `B` to shock line segment `P2–shock_top` across travel, mm |
| `MIN_SHOCK_P1_CLEARANCE_MM` | `30.0` | Minimum allowed point-to-segment distance from swingarm ear `P1` to shock line segment `P2–shock_top` across travel, mm |
| `CLEARANCE_WEIGHT` | `5.0` | Quadratic penalty weight applied when shock-to-`B` or shock-to-`P1` clearance falls below its limit |
| `MAX_P3_ALONG_SWINGARM_MM` | `100.0` | Maximum allowed projection of `(P3 - P1)` along the unit swingarm axis toward the wheel axle across travel, mm |
| `P3_SWINGARM_WEIGHT` | `5.0` | Quadratic penalty weight applied when `P3` projection along the swingarm axis exceeds `MAX_P3_ALONG_SWINGARM_MM` |
| `WHEEL_TOP_WEIGHT` | `2.0` | Two-sided quadratic penalty weight pulling full-compression wheel axle height toward `wheel_y_max` |

Optimization uses `scipy.optimize.minimize` with `Nelder-Mead` (`maxiter = 450`, `xatol = 0.05`, `fatol = 1e-5`), minimizing mean squared LR error at the `TARGET` points, total shock stroke mismatch, transmission-angle penalty, shock clearance penalties, `P3` swingarm projection penalty, and top wheel-height deviation.

### Target Leverage Ratio Curve Formula (`make_target_curve`)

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

## Русский

**ProLink Calculator v10** — кинематический расчётчик и оптимизатор геометрии прогрессивной задней подвески мотоцикла типа **Honda Pro-Link** с подвижной осью качалки (маятник, треугольный линк и тяга-«косточка»). По заданному ходу колеса, эффективному ходу амортизатора и желаемой прогрессии передаточного отношения (**Leverage Ratio, LR**) скрипт автоматически строит целевую кривую `LR(y)`, подбирает размеры тяги и треугольного линка без опорных координат (фиксируя ветвь сборки по знакам сторон и условию `P3.x > P2.x` при `0 deg`), подтягивает верхнюю точку оси колеса на полном сжатии к `wheel_y_max`, ограничивает вылет точки `P3` вдоль оси маятника, контролирует минимальные углы передачи и зазоры от амортизатора до крепления на раме `B` и проушины маятника `P1`, а также строит геометрию механизма, анимацию, кривую LR, график сжатия амортизатора с отметкой касания отбойника и график угла между осью амортизатора и отрезком `P1–P2`.

![Honda Pro-Link leverage ratio curve, shock compression plot, and linkage geometry](prolink_v10_preview.png)

### Файлы

- `prolink_calculator-v10_ru.py` — комментарии, отчёт в консоли и подписи на графиках на русском языке
- `prolink_calculator-v10_en.py` — комментарии, отчёт в консоли и подписи на графиках на английском языке

### Требования и установка

- Python 3.9+
- `numpy`
- `scipy`
- `matplotlib`

Установка зависимостей:

```bash
py -m pip install numpy scipy matplotlib
```

### Запуск и графики

Запуск нужной версии напрямую:

```bash
py prolink_calculator-v10_ru.py
py prolink_calculator-v10_en.py
```

При каждом запуске скрипт выводит в консоль подобранные длины звеньев, расчётные координаты шарниров `P2` и `P3` при горизонтальном маятнике (`0 deg`), углы маятника на полном отбое и полном сжатии, высоту оси колеса (`Y`) на отбое и полном сжатии, точку касания отбойника, ошибку RMSE относительно целевой кривой, уравнения квадратичной аппроксимации, минимальные углы передачи, полный диапазон угла между осью амортизатора и отрезком `P1–P2` (`0–180 deg`), минимальные зазоры от отрезка амортизатора до точек `B` и `P1`, максимальный вылет `P3` от `P1` вдоль оси маятника, а также таблицу сравнения целевого и фактического LR по ходу колеса, после чего открывает пять окон Matplotlib:

1. Положения механизма на полном отбое, в середине хода и на полном сжатии с целевой линией `wheel_y_max`.
2. Живая анимация кинематики с индикатором `[ОТБОЙНИК]` / `[BUMPSTOP]`.
3. Кривая передаточного отношения (LR) с вертикальной легендой и блоками размеров в левом нижнем углу, а также маркером касания отбойника.
4. График сжатия амортизатора в зависимости от хода колеса с линиями полного хода и касания отбойника.
5. График угла передачи (`0–180 deg`) между осью амортизатора (`P2 -> shock_top`) и отрезком `P1–P2` по ходу колеса с ресурсной зоной `45°–135°`, оптимумом `90°`, границами допуска `35° / 145°` и отметкой касания отбойника.

#### Советы для пользователей PyCharm

- Если PyCharm сильно нагружает процессор во время редактирования или запуска скриптов, включите **Power Save Mode** через `File -> Power Save Mode`, чтобы приостановить фоновую индексацию и инспекции кода.
- Чтобы вместо статичных снимков во встроенном окне работала живая анимация (`FuncAnimation`), откройте `Settings -> Tools -> Python Plots`, снимите галочку **Show plots in tool window**, нажмите **Apply** и **OK**, затем перезапустите скрипт.

### Параметры геометрии задней подвески (`Geometry`)

Все линейные размеры заданы в миллиметрах (`mm`), углы — в градусах (`deg`). Система координат, связанная с рамой, имеет начало `(0, 0)` в оси маятника; ось `+X` направлена к задней оси при горизонтальном маятнике (`angle = 0 deg`), ось `+Y` — вверх.

| Параметр | По умолчанию | Описание |
| --- | --- | --- |
| `swingarm_length` | `630.0` | Расстояние от оси маятника `(0, 0)` до задней оси колеса |
| `link_length` | `120.0` | Начальная длина тяги («косточки») между осью на раме `B` и шарниром качалки `P3` |
| `rocker_pivot_local` | `(200.000, -35.000)` | Ось качалки `P1` на маятнике при горизонтальном положении маятника (`0 deg`) |
| `link_anchor_frame` | `(80.000, -141.000)` | Крепление тяги `B` на раме |
| `shock_top_frame` | `(3.000, 260.000)` | Верхнее крепление амортизатора на раме |
| `p3_side_sign` | `-1` | Знак стороны точки `P3` относительно направленного отрезка `B -> P1` при старте сборки (`0 deg`) |
| `p2_side_sign` | `-1` | Знак стороны точки `P2` относительно направленного отрезка `P1 -> P3` при старте сборки (`0 deg`) |
| `require_p3_right_of_p2` | `True` | Проверка условия `P3.x > P2.x` при старте сборки (`0 deg`) вместо `p2_hint` / `p3_hint` |
| `p1_p2` | `70.0` | Начальная длина стороны качалки между `P1` и `P2` |
| `p2_p3` | `70.0` | Начальная длина стороны качалки между `P2` и `P3` |
| `p3_p1` | `70.0` | Начальная длина стороны качалки между `P3` и `P1` |
| `shock_extended` | `440.0` | Длина амортизатора по осям на полном отбое |
| `shock_stroke` | `100.0` | Полный эффективный ход амортизатора с учётом сжатия отбойника (`75 mm` свободного хода + `~25 mm` сжатия полиуретанового MCU-отбойника высотой `40 mm`) |
| `bumpstop_touch` | `75.0` | Ход сжатия амортизатора в момент касания отбойника (отмечается на графиках, анимации и в консоли) |
| `wheel_travel` | `320.0` | Целевой вертикальный ход задней оси от полного отбоя до полного сжатия |
| `wheel_y_max` | `100.0` | Целевая высота оси колеса над осью маятника `(0, 0)` на полном сжатии |
| `target_drop_pct` | `26.1` | Желаемое падение LR от полного отбоя до полного сжатия в процентах |
| `target_curvature` | `0.35` | Коэффициент арки, задающий форму в середине хода (`0` = линейная, `> 0` = выпуклая раллийная арка, `< 0` = вогнутая) |
| `target_points` | `11` | Число расчётных точек в таблице `TARGET` |

### Границы оптимизации, углы передачи и зазоры

| Константа | По умолчанию | Описание |
| --- | --- | --- |
| `BOUNDS["link_length"]` | `(100.0, 160.0)` | Допустимый диапазон длины тяги `B–P3`, мм |
| `BOUNDS["p1_p2"]` | `(50.0, 100.0)` | Допустимый диапазон стороны качалки `P1–P2`, мм |
| `BOUNDS["p2_p3"]` | `(50.0, 100.0)` | Допустимый диапазон стороны качалки `P2–P3`, мм |
| `BOUNDS["p3_p1"]` | `(50.0, 100.0)` | Допустимый диапазон стороны качалки `P3–P1`, мм |
| `MIN_TRANSMISSION_DEG` | `35.0` | Минимальный допустимый угол передачи `gamma` (проверяется через `\|sin(gamma)\| >= sin(35 deg)`) для тяги `B–P3` и амортизатора `P2` |
| `TRANSMISSION_WEIGHT` | `500.0` | Вес квадратичного штрафа при падении `min \|sin(gamma)\|` ниже порога |
| `MIN_SHOCK_B_CLEARANCE_MM` | `30.0` | Минимальное допустимое расстояние от точки крепления на раме `B` до отрезка амортизатора `P2–shock_top` на всём ходе, мм |
| `MIN_SHOCK_P1_CLEARANCE_MM` | `30.0` | Минимальное допустимое расстояние от проушины маятника `P1` до отрезка амортизатора `P2–shock_top` на всём ходе, мм |
| `CLEARANCE_WEIGHT` | `5.0` | Вес квадратичного штрафа при уменьшении зазора до `B` или `P1` ниже заданного предела |
| `MAX_P3_ALONG_SWINGARM_MM` | `100.0` | Максимальная допустимая проекция вектора `(P3 - P1)` на единичную ось маятника в сторону задней оси на всём ходе, мм |
| `P3_SWINGARM_WEIGHT` | `5.0` | Вес квадратичного штрафа при превышении вылета `P3` сверх `MAX_P3_ALONG_SWINGARM_MM` |
| `WHEEL_TOP_WEIGHT` | `2.0` | Вес двустороннего квадратичного штрафа, подтягивающего высоту оси колеса на полном сжатии к `wheel_y_max` |

Оптимизация выполняется через `scipy.optimize.minimize` методом `Nelder-Mead` (`maxiter = 450`, `xatol = 0.05`, `fatol = 1e-5`) и минимизирует среднеквадратичную ошибку LR в точках `TARGET`, невязку по полному ходу амортизатора, штраф за углы передачи, штрафы за зазоры амортизатора, штраф за вылет `P3` вдоль маятника и отклонение верхней точки колеса.

### Формула целевой кривой прогрессии (`make_target_curve`)

По определению мгновенное передаточное отношение связывает вертикальное перемещение колеса $y \in [0, Y]$ и сжатие амортизатора $s \in [0, S]$:

$$\text{LR}(y) = \frac{dy}{ds} \quad \Longrightarrow \quad S = \int_{0}^{Y} \frac{dy}{\text{LR}(y)}$$

Чтобы любая целевая кривая гарантированно интегрировалась точно в `shock_stroke` ($S$) на ходе `wheel_travel` ($Y$), функция `make_target_curve` разделяет кривую на начальный масштаб $\text{LR}_0$ и нормированную функцию формы $f(u)$ по безразмерному ходу колеса $u = y / Y \in [0, 1]$:

$$\text{LR}(y) = \text{LR}_0 \cdot f(u), \qquad f(u) = 1 - d \cdot \bigl((1 - k) u + k u^2\bigr)$$

где:

- $d =$ `drop_pct` $/ 100$ — относительное падение LR от полного отбоя ($f(0) = 1$) до полного сжатия ($f(1) = 1 - d$).
- $k =$ `curvature` задаёт форму прогрессии в середине хода:
  - $k = 0$: строго линейное убывание `LR(y)`.
  - $k = 0.35$: плавная выпуклая раллийная арка (более медленное падение LR в зоне сэга и более быстрый рост прогрессии ближе к пробою).
  - $k < 0$: вогнутая кривая с более резкой начальной прогрессией и более пологой концовкой.

Вынос $\text{LR}_0$ за знак интеграла даёт замкнутое решение, которое вычисляется методом трапеций (`np.trapezoid` с откатом на `np.trapz` в NumPy 1.x) на той же сетке из $N$ точек `y = np.linspace(0.0, wheel_travel, n_points)`:

$$\text{LR}_0 = \frac{1}{S} \int_{0}^{Y} \frac{dy}{f(y / Y)}$$

При значениях по умолчанию (`Y = 320.0 mm`, `S = 100.0 mm`, `drop_pct = 26.1`, `curvature = 0.35`, `n_points = 11`) функция `make_target_curve` строит кривую `LR`, плавно снижающуюся с `3.646` на полном отбое до `2.694` на полном сжатии при точном интегральном ходе амортизатора `100.00 mm`.
