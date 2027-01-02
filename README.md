# ProLink Calculator v10

Kinematics solver and geometry optimizer for a moving-pivot Honda Pro-Link rear suspension linkage (swingarm, triangular rocker link, and pull-rod/dogbone).

Available scripts:
- `prolink_calculator-v10_ru-v4.py` — Russian interface, comments, and plot labels.
- `prolink_calculator-v10_en.py` — English interface, comments, and plot labels.

## Installation and Usage

Install the required Python packages:

```bash
py -m pip install numpy scipy matplotlib
```

Run either script:

```bash
py prolink_calculator-v10_en.py
py prolink_calculator-v10_ru-v4.py
```

### Tip for PyCharm Users

- If PyCharm uses high CPU while indexing or inspecting plots, enable **Power Save Mode** (`File -> Power Save Mode`).
- To run the live kinematics animation (`FuncAnimation`) instead of static snapshots inside the IDE tool window, open `Settings -> Tools -> Python Plots`, uncheck **Show plots in tool window**, click **Apply** and **OK**, and re-run the script.

## Input Parameters (`Geometry`)

| Parameter | Default | Description |
| --- | --- | --- |
| `swingarm_length` | `630.0` | Distance from swingarm pivot `(0, 0)` to rear wheel axle, mm |
| `link_length` | `120.0` | Initial pull-rod length (`B–P3`), mm |
| `rocker_pivot_local` | `(200.000, -35.000)` | Swingarm rocker ear `P1` at horizontal swingarm (`0°`), mm |
| `link_anchor_frame` | `(80.000, -141.000)` | Frame pull-rod pivot `B`, mm |
| `shock_top_frame` | `(3.000, 260.000)` | Upper shock mount on frame, mm |
| `p3_side_sign` | `-1` | Side sign of `P3` relative to directed segment `B -> P1` at `0°` |
| `p2_side_sign` | `-1` | Side sign of `P2` relative to directed segment `P1 -> P3` at `0°` |
| `require_p3_right_of_p2` | `True` | Enforces `P3.x > P2.x` at assembly start (`0°`) without coordinate hints |
| `p1_p2`, `p2_p3`, `p3_p1` | `70.0`, `70.0`, `70.0` | Initial triangular rocker side lengths, mm |
| `shock_extended` | `440.0` | Extended eye-to-eye shock length at top-out, mm |
| `shock_stroke` | `100.0` | Total usable shock stroke (`75 mm` free + `~25 mm` bumpstop compression), mm |
| `bumpstop_touch` | `75.0` | Shock compression where bumpstop engagement begins, mm |
| `wheel_travel` | `320.0` | Target vertical rear wheel travel, mm |
| `wheel_y_max` | `100.0` | Target top wheel axle height above swingarm pivot `(0, 0)`, mm |
| `target_drop_pct` | `26.1` | Desired leverage ratio drop from top-out to bottom-out, `%` |
| `target_curvature` | `0.35` | Shape factor (`0` = linear, `0.35` = smooth convex rally arc) |
| `target_points` | `11` | Number of sample points in generated `TARGET` table |

## Optimization Bounds and Constraints

| Constant | Default | Purpose |
| --- | --- | --- |
| `BOUNDS["link_length"]` | `(100.0, 160.0)` | Allowed pull-rod length (`B–P3`), mm |
| `BOUNDS["p1_p2"]`, `BOUNDS["p2_p3"]`, `BOUNDS["p3_p1"]` | `(50.0, 100.0)` | Allowed rocker triangle side lengths, mm |
| `MIN_TRANSMISSION_DEG` | `35.0` | Minimum allowed transmission angle (`35°–145°` window) for `B–P3 / P1–P3` and `shock / P1–P2` |
| `TRANSMISSION_WEIGHT` | `500.0` | Quadratic penalty weight on `sin` shortfall below `sin(35°)` |
| `MIN_SHOCK_B_CLEARANCE_MM` | `30.0` | Minimum distance from shock segment `P2–shock_top` to frame pivot `B`, mm |
| `MIN_SHOCK_P1_CLEARANCE_MM` | `30.0` | Minimum distance from shock segment `P2–shock_top` to swingarm ear `P1`, mm |
| `CLEARANCE_WEIGHT` | `5.0` | Quadratic penalty weight on shock clearance violations |
| `MAX_P3_ALONG_SWINGARM_MM` | `100.0` | Max projection of `(P3 - P1)` along the unit swingarm axis toward the wheel, mm |
| `P3_SWINGARM_WEIGHT` | `5.0` | Quadratic penalty weight on `P3` projection excess |
| `WHEEL_TOP_WEIGHT` | `2.0` | Two-sided penalty weight pulling full-compression axle height to `wheel_y_max` |

## Target Curve Formula (`make_target_curve`)

For normalized wheel travel $u = y / Y \in [0, 1]$ with total wheel travel $Y =$ `wheel_travel`, usable shock stroke $S =$ `shock_stroke`, fractional drop $d =$ `drop_pct` $/ 100$, and curvature $k =$ `curvature`:

$$	ext{LR}(y) = 	ext{LR}_0 \cdot f(u), \qquad f(u) = 1 - d \cdot igl((1 - k) u + k u^2igr)$$

Because shock compression equals the integral of $1 / 	ext{LR}(y)$ over wheel travel, the initial leverage ratio $	ext{LR}_0$ is solved in closed form:

$$	ext{LR}_0 = rac{1}{S} \int_{0}^{Y} rac{dy}{f(y / Y)}$$

With default rally settings ($Y = 320	ext{ mm}$, $S = 100	ext{ mm}$, $d = 0.261$, $k = 0.35$), `make_target_curve` produces a smooth drop from `3.646` at top-out to `2.694` at full compression whose trapezoidal integral matches `100.00 mm` of shock stroke.

---

# ProLink Calculator v10 (Русский)

Расчет кинематики и оптимизация рычажной задней подвески типа Honda Pro-Link (маятник, треугольное коромысло и тяга/линк) с автогенерацией кривой `TARGET` по формуле `make_target_curve`, фиксацией ветви при `0°` без `p2_hint` / `p3_hint` (через знаки сторон `p3_side_sign`, `p2_side_sign` и условие `P3.x > P2.x`), подтяжкой верхней точки оси колеса к `wheel_y_max = 100.0 мм`, ограничением вылета `P3` вдоль оси маятника (`MAX_P3_ALONG_SWINGARM_MM = 100.0 мм`), проверкой углов передачи усилия (`>= 35°`), минимальных зазоров от отрезка амортизатора до точек `B` и `P1` (`>= 30.0 мм`), отметкой касания отбойника (`75 мм`) и отдельным графиком угла между штоком амортизатора и плечом `P1–P2` (`0°–180°`).
