# ProLink Calculator v9

Kinematic solver and geometry optimizer for a moving-pivot Honda Pro-Link rear suspension linkage. Given target wheel travel, effective shock stroke, and desired leverage ratio (LR) progression, the script generates a target `LR(y)` curve automatically, optimizes pull-rod and rocker triangle dimensions while preserving the chosen assembly branch, enforces minimum transmission angles and shock clearances to both frame anchor `B` and swingarm ear `P1`, and plots linkage geometry, animation, leverage ratio, and shock compression with a bump-stop contact marker.

## Files

- `prolink_calculator-v9_ru.py` вЂ” Russian comments, console report, and plot labels
- `prolink_calculator-v9_en.py` вЂ” English comments, console report, and plot labels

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
py prolink_calculator-v9_en.py
py prolink_calculator-v9_ru.py
```

Each run prints the optimized link lengths, reference joint hints at horizontal swingarm (`0 deg`), top-out and full-travel swingarm angles, bump-stop engagement point, RMSE against the target curve, quadratic fit equations, minimum transmission angles, minimum clearances from the shock segment to `B` and `P1`, and a table comparing target vs. actual LR across travel, then opens four Matplotlib windows:

1. Mechanism positions at full top-out, mid-stroke, and full travel.
2. Live kinematics animation with a `[BUMP STOP]` / `[РћРўР‘РћР™РќРРљ]` indicator.
3. Leverage ratio curve with vertically stacked legend and dimension boxes in the bottom-left corner plus the bump-stop contact marker.
4. Shock compression vs. wheel travel curve with full-stroke and bump-stop lines.

### Tip for PyCharm Users

If PyCharm loads the CPU heavily while editing or running the scripts, enable **Power Save Mode** via `File -> Power Save Mode` to pause background indexing and code inspections.

## Geometry Parameters (`Geometry`)

All linear dimensions are in millimeters (`mm`) and angles in degrees (`deg`). Frame-fixed coordinates use the swingarm pivot as the origin `(0, 0)`, with `+X` pointing toward the rear axle at horizontal swingarm (`angle = 0 deg`) and `+Y` pointing upward.

| Parameter | Default | Description |
| --- | --- | --- |
| `swingarm_length` | `630.0` | Distance from swingarm pivot `(0, 0)` to rear axle |
| `link_length` | `120.0` | Initial pull-rod length between frame pivot `B` and rocker joint `P3` |
| `rocker_pivot_local` | `(180.000, -25.000)` | Swingarm-mounted rocker pivot `P1` at horizontal swingarm (`0 deg`) |
| `link_anchor_frame` | `(80.000, -130.000)` | Frame-mounted pull-rod anchor `B` |
| `shock_top_frame` | `(-57.000, 266.000)` | Upper shock mount on the frame |
| `p2_hint` | `(163.974, -86.029)` | Reference position of lower shock joint `P2` at `0 deg` to lock assembly branch |
| `p3_hint` | `(226.706, -68.912)` | Reference position of pull-rod/rocker joint `P3` at `0 deg` to lock assembly branch |
| `p1_p2` | `60.0` | Initial rocker side length between `P1` and `P2` |
| `p2_p3` | `60.0` | Initial rocker side length between `P2` and `P3` |
| `p3_p1` | `60.0` | Initial rocker side length between `P3` and `P1` |
| `shock_extended` | `440.0` | Eye-to-eye shock length at full top-out |
| `shock_stroke` | `100.0` | Total effective shock stroke including bump-stop compression (`75 mm` free + `~25 mm` compressed MCU bump stop from a `40 mm` bump stop) |
| `bumpstop_touch` | `75.0` | Shock compression at initial bump-stop contact (marked on plots, animation, and console output) |
| `wheel_travel` | `320.0` | Target vertical rear-axle travel from full top-out to full bottom-out |
| `target_drop_pct` | `26.1` | Desired LR drop from top-out to bottom-out in percent |
| `target_curvature` | `0.35` | Arch factor controlling mid-stroke shape (`0` = linear, `> 0` = convex rally arch, `< 0` = concave) |
| `target_points` | `11` | Number of sample points generated in the `TARGET` lookup table |

## Optimization Bounds and Constraints

| Constant | Default | Description |
| --- | --- | --- |
| `BOUNDS["link_length"]` | `(100.0, 150.0)` | Allowed range for pull-rod `BвЂ“P3`, mm |
| `BOUNDS["p1_p2"]` | `(50.0, 100.0)` | Allowed range for rocker side `P1вЂ“P2`, mm |
| `BOUNDS["p2_p3"]` | `(50.0, 100.0)` | Allowed range for rocker side `P2вЂ“P3`, mm |
| `BOUNDS["p3_p1"]` | `(50.0, 100.0)` | Allowed range for rocker side `P3вЂ“P1`, mm |
| `MIN_TRANSMISSION_DEG` | `35.0` | Minimum allowed transmission angle `gamma` (enforced via `|sin(gamma)| >= sin(35 deg)`) on both pull-rod `BвЂ“P3` and shock `P2` |
| `TRANSMISSION_WEIGHT` | `500.0` | Quadratic penalty weight applied when `min |sin(gamma)|` drops below threshold |
| `MIN_SHOCK_B_CLEARANCE_MM` | `30.0` | Minimum allowed point-to-segment distance from frame anchor `B` to shock line segment `P2вЂ“shock_top` across travel, mm |
| `MIN_SHOCK_P1_CLEARANCE_MM` | `30.0` | Minimum allowed point-to-segment distance from swingarm ear `P1` to shock line segment `P2вЂ“shock_top` across travel, mm |
| `CLEARANCE_WEIGHT` | `5.0` | Quadratic penalty weight applied when shock-to-`B` or shock-to-`P1` clearance falls below its limit |

Optimization uses `scipy.optimize.minimize` with `Nelder-Mead` (`maxiter = 450`, `xatol = 0.05`, `fatol = 1e-5`), minimizing mean squared LR error at the `TARGET` points, total shock stroke mismatch, transmission-angle penalty, and shock clearance penalties.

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
