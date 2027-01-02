"""
ProLink Calculator v10 (English version: automatic TARGET generation, hint-free
branch selection, wheel top-height targeting, transmission angle checks, shock
clearances to B and P1, P3 swingarm projection limit, bumpstop touch marker,
and shock-to-(P1-P2) transmission angle plot)

Automatically builds the TARGET curve from shock parameters (shock_stroke,
wheel_travel, target_drop_pct, target_curvature), locks the assembly branch at
angle = 0° via directed segment side signs and P3.x > P2.x (no p2_hint /
p3_hint required), pulls the top wheel axle position to wheel_y_max = 100 mm,
limits P3 projection along the swingarm axis to <= 100 mm from P1, checks
transmission angles (>= 35°), enforces minimum clearances from the shock
segment to B (>= 30 mm) and P1 (>= 30 mm), marks bumpstop touch (75 mm shock
compression), and plots the angle between the shock axis and segment P1-P2.

Install dependencies:
    py -m pip install numpy scipy matplotlib

Run:
    py prolink_calculator-v10_en.py
"""

from dataclasses import dataclass, replace
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
from scipy.optimize import minimize


# --------------------------- INPUT PARAMETERS ---------------------------

@dataclass
class Geometry:
    swingarm_length: float = 630.0
    link_length: float = 120.0

    # Coordinates at horizontal swingarm (angle = 0°).
    rocker_pivot_local: tuple = (200.000, -35.000)  # P1: swingarm ear
    link_anchor_frame: tuple = (80.000, -141.000)   # B: frame link pivot
    shock_top_frame: tuple = (3.000, 260.000)       # upper shock mount on frame

    # Branch orientation signs at assembly start (angle = 0°) instead of
    # p2_hint / p3_hint: P3 relative to B -> P1 and P2 relative to P1 -> P3.
    p3_side_sign: int = -1
    p2_side_sign: int = -1
    require_p3_right_of_p2: bool = True

    # Initial triangular rocker side lengths for optimization start
    p1_p2: float = 70.0  # left
    p2_p3: float = 70.0  # bottom
    p3_p1: float = 70.0  # right

    shock_extended: float = 440.0     # extended shock eye-to-eye length, mm
    shock_stroke: float = 100.0       # 75 mm free + ~25 mm bumpstop compression (from 40 mm free height)
    bumpstop_touch: float = 75.0      # bumpstop engagement point on shock shaft, mm
    wheel_travel: float = 320.0       # vertical rear wheel travel, mm
    wheel_y_max: float = 100.0        # target top wheel axle height above swingarm pivot, mm

    # Automatic LR(y) target curve parameters
    target_drop_pct: float = 26.1     # desired LR drop from top-out to bottom-out, %
    target_curvature: float = 0.35    # 0 = linear, 0.35 = smooth rally arc
    target_points: int = 11           # number of points in TARGET table


def make_target_curve(
    wheel_travel: float,
    shock_stroke: float,
    drop_pct: float,
    curvature: float = 0.35,
    n_points: int = 11,
) -> np.ndarray:
    """Build TARGET table [wheel_travel, LR] with exact shock_stroke integral."""
    if wheel_travel <= 0 or shock_stroke <= 0:
        raise ValueError("wheel_travel and shock_stroke must be positive.")
    if not (0.0 <= drop_pct < 95.0):
        raise ValueError("drop_pct must be in [0, 95).")

    y = np.linspace(0.0, wheel_travel, n_points)
    u = y / wheel_travel
    d = drop_pct / 100.0
    shape = 1.0 - d * ((1.0 - curvature) * u + curvature * u**2)
    if np.any(shape <= 0.0):
        raise ValueError("LR curve shape hits zero or negative; reduce drop_pct/curvature.")

    trapz_fn = getattr(np, "trapezoid", None) or np.trapz
    lr0 = float(trapz_fn(1.0 / shape, y) / shock_stroke)
    lr = lr0 * shape
    return np.column_stack([y, lr])


G = Geometry()
TARGET = make_target_curve(
    wheel_travel=G.wheel_travel,
    shock_stroke=G.shock_stroke,
    drop_pct=G.target_drop_pct,
    curvature=G.target_curvature,
    n_points=G.target_points,
)

# Optimization bounds: (min, max) in mm
BOUNDS = {
    "link_length": (100.0, 160.0),
    "p1_p2": (50.0, 100.0),  # left
    "p2_p3": (50.0, 100.0),  # bottom
    "p3_p1": (50.0, 100.0),  # right
}

MIN_TRANSMISSION_DEG = 35.0
MIN_TRANSMISSION_SIN = float(np.sin(np.deg2rad(MIN_TRANSMISSION_DEG)))
TRANSMISSION_WEIGHT = 500.0
CLEARANCE_WEIGHT = 5.0
WHEEL_TOP_WEIGHT = 2.0

MIN_SHOCK_B_CLEARANCE_MM = 30.0   # minimum distance from shock segment to point B
MIN_SHOCK_P1_CLEARANCE_MM = 30.0  # minimum distance from shock segment to point P1

MAX_P3_ALONG_SWINGARM_MM = 100.0  # maximum projection of (P3 - P1) along swingarm axis
P3_SWINGARM_WEIGHT = 5.0


def point_to_segment_distance(point, seg_start, seg_end) -> float:
    """Minimum distance from a point to segment [seg_start, seg_end], mm."""
    seg = seg_end - seg_start
    seg_len_sq = float(np.dot(seg, seg))
    if seg_len_sq < 1e-12:
        return float(np.linalg.norm(point - seg_start))
    t = float(np.clip(np.dot(point - seg_start, seg) / seg_len_sq, 0.0, 1.0))
    proj = seg_start + t * seg
    return float(np.linalg.norm(point - proj))


def min_shock_to_p1_clearance(states) -> float:
    """Minimum clearance between shock segment (P2-shock_top) and P1 over full travel."""
    return min(
        point_to_segment_distance(st["P1"], st["P2"], st["shock_top"])
        for st in states
    )


def min_shock_to_b_clearance(states) -> float:
    """Minimum clearance between shock segment (P2-shock_top) and B over full travel."""
    return min(
        point_to_segment_distance(st["B"], st["P2"], st["shock_top"])
        for st in states
    )


def p3_along_swingarm_offset(st) -> float:
    """Projection of (P3 - P1) onto the unit swingarm axis (from (0, 0) to wheel), mm."""
    wheel = st["wheel"]
    norm = float(np.linalg.norm(wheel))
    if norm < 1e-12:
        return 0.0
    axis = wheel / norm
    return float(np.dot(st["P3"] - st["P1"], axis))


def max_p3_along_swingarm(states) -> float:
    """Maximum P3 offset along the swingarm axis toward the wheel from P1, mm."""
    return max(p3_along_swingarm_offset(st) for st in states)


# --------------------------- GEOMETRY ---------------------------

def vec(p):
    return np.asarray(p, dtype=float)


def cross2d(a, b) -> float:
    return float(a[0] * b[1] - a[1] * b[0])


def rotate(p, angle):
    c, s = np.cos(angle), np.sin(angle)
    return np.array([c * p[0] - s * p[1], s * p[0] + c * p[1]])


def circle_intersections(c0, r0, c1, r1):
    """Return two circle intersection points, or [] if circles do not intersect."""
    delta = c1 - c0
    d = np.linalg.norm(delta)

    if d < 1e-10 or d > r0 + r1 or d < abs(r0 - r1):
        return []

    a = (r0 * r0 - r1 * r1 + d * d) / (2 * d)
    h2 = r0 * r0 - a * a
    if h2 < -1e-8:
        return []

    h = np.sqrt(max(0.0, h2))
    unit = delta / d
    base = c0 + a * unit
    perp = np.array([-unit[1], unit[0]])

    if h < 1e-9:
        return [base]
    return [base + h * perp, base - h * perp]


def choose_nearest(points, hint):
    """Select the intersection point nearest to the previous step point."""
    target = vec(hint)
    return min(points, key=lambda p: np.linalg.norm(p - target))


def pick_by_side(points, origin, target, side_sign: int):
    """Select an intersection point by its side relative to directed segment origin -> target."""
    axis = target - origin
    return max(points, key=lambda p: side_sign * cross2d(axis, p - origin))


def mechanism(angle, g=G, prev_p2=None, prev_p3=None):
    """Compute mechanism joint positions at swingarm angle, locking branch at 0°."""
    p1_local = vec(g.rocker_pivot_local)
    b = vec(g.link_anchor_frame)
    shock_top = vec(g.shock_top_frame)

    p1 = rotate(p1_local, angle)
    wheel = rotate(np.array([g.swingarm_length, 0.0]), angle)

    p3_candidates = circle_intersections(b, g.link_length, p1, g.p3_p1)
    if not p3_candidates:
        raise RuntimeError("Pull-rod and rocker cannot close the mechanism.")
    if prev_p3 is None:
        p3 = pick_by_side(p3_candidates, b, p1, g.p3_side_sign)
    else:
        p3 = choose_nearest(p3_candidates, prev_p3)

    p2_candidates = circle_intersections(p1, g.p1_p2, p3, g.p2_p3)
    if not p2_candidates:
        raise RuntimeError("Triangular rocker cannot reach this position.")
    if prev_p2 is None:
        p2 = pick_by_side(p2_candidates, p1, p3, g.p2_side_sign)
        if g.require_p3_right_of_p2 and p3[0] <= p2[0]:
            raise RuntimeError("Condition P3.x > P2.x violated at assembly start.")
    else:
        p2 = choose_nearest(p2_candidates, prev_p2)

    shock_length = np.linalg.norm(p2 - shock_top)
    return {
        "P1": p1, "P2": p2, "P3": p3, "B": b,
        "wheel": wheel, "shock_top": shock_top,
        "shock_length": shock_length,
    }


def solve_to_angle(target_angle, g=G, steps=240):
    """Continuously track the mechanism from 0° to target_angle."""
    st = mechanism(0.0, g)
    if abs(target_angle) < 1e-12:
        return st

    p2, p3 = st["P2"], st["P3"]
    for a in np.linspace(0.0, target_angle, steps)[1:]:
        st = mechanism(a, g, prev_p2=p2, prev_p3=p3)
        p2, p3 = st["P2"], st["P3"]
    return st


# --------------------------- TRAVEL CALCULATION ---------------------------

def find_full_extension_angle(g=G, a_min=-0.65, a_max=0.45, steps=1201):
    """Find top-out swingarm angle by sweeping from the 0° reference configuration."""
    st_ref = mechanism(0.0, g)

    def sweep(end_angle, n):
        angs = np.linspace(0.0, end_angle, n)
        p2, p3 = st_ref["P2"], st_ref["P3"]
        out = []
        for a in angs:
            try:
                st = mechanism(a, g, prev_p2=p2, prev_p3=p3)
            except RuntimeError:
                break
            p2, p3 = st["P2"], st["P3"]
            out.append((a, st["shock_length"]))
        return out

    neg = sweep(a_min, steps)[::-1]
    pos = sweep(a_max, steps)[1:]
    branch = neg + pos

    candidates = []
    for (a0, l0), (a1, l1) in zip(branch[:-1], branch[1:]):
        f0 = l0 - g.shock_extended
        f1 = l1 - g.shock_extended
        if f0 == 0 or f0 * f1 <= 0:
            t = 0.0 if f1 == f0 else -f0 / (f1 - f0)
            a_root = a0 + t * (a1 - a0)
            if (l1 - l0) / (a1 - a0) < 0:
                candidates.append(a_root)

    if not candidates:
        raise RuntimeError(
            f"Full extension position ({g.shock_extended:.1f} mm) not found."
        )
    return min(candidates, key=abs)


def calculate(g=G, samples=641):
    theta0 = find_full_extension_angle(g)
    st0 = solve_to_angle(theta0, g)
    y0 = st0["wheel"][1]
    y_target = y0 + g.wheel_travel

    ratio = y_target / g.swingarm_length
    if abs(ratio) > 1:
        raise RuntimeError("Target vertical wheel travel is geometrically unreachable.")

    theta1_target = np.arcsin(ratio)
    if theta1_target <= theta0:
        raise RuntimeError("Invalid wheel travel direction.")

    angles = np.linspace(theta0, theta1_target, samples)
    states = []
    valid_angles = []
    prev_p2, prev_p3 = st0["P2"], st0["P3"]
    stopped_early = False

    for a in angles:
        try:
            st = mechanism(a, g, prev_p2=prev_p2, prev_p3=prev_p3)
        except RuntimeError:
            stopped_early = True
            break
        states.append(st)
        valid_angles.append(a)
        prev_p2, prev_p3 = st["P2"], st["P3"]

    if len(states) < 3:
        raise RuntimeError("Mechanism loses closure right after full extension.")

    valid_angles = np.asarray(valid_angles)
    wheel_y = np.array([s["wheel"][1] for s in states])
    wheel_x = np.array([s["wheel"][0] for s in states])
    shock_len = np.array([s["shock_length"] for s in states])

    wheel_travel = wheel_y - wheel_y[0]
    shock_compression = shock_len[0] - shock_len

    d_wheel = np.gradient(wheel_travel, valid_angles, edge_order=2)
    d_shock = np.gradient(shock_compression, valid_angles, edge_order=2)
    lr = np.where(np.abs(d_shock) > 1e-6, d_wheel / d_shock, np.nan)

    return {
        "theta0": theta0,
        "theta1": valid_angles[-1],
        "states": states,
        "wheel_travel": wheel_travel,
        "wheel_x": wheel_x,
        "shock_length": shock_len,
        "shock_compression": shock_compression,
        "lr": lr,
        "stopped_early": stopped_early,
    }


def format_quad_eq(coeffs):
    """Format quadratic polynomial a*x^2 + b*x + c."""
    a, b, c = coeffs
    sign_b = "+" if b >= 0 else "-"
    sign_c = "+" if c >= 0 else "-"
    return f"y = {a:.2e}x^2 {sign_b} {abs(b):.2e}x {sign_c} {abs(c):.3f}"


# --------------------------- TRANSMISSION ANGLES ---------------------------

def abs_sin_angle(u, v):
    cross_2d = abs(u[0] * v[1] - u[1] * v[0])
    denom = float(np.linalg.norm(u) * np.linalg.norm(v))
    if denom < 1e-9:
        return 0.0
    return float(cross_2d / denom)


def vector_angle_deg(u, v) -> float:
    """Full angle between two vectors in [0°, 180°]."""
    denom = float(np.linalg.norm(u) * np.linalg.norm(v))
    if denom < 1e-9:
        return 0.0
    cos_val = float(np.clip(np.dot(u, v) / denom, -1.0, 1.0))
    return float(np.degrees(np.arccos(cos_val)))


def shock_p1_p2_angles_deg(states) -> np.ndarray:
    """Angle at P2 between shock axis (P2 -> shock_top) and segment (P2 -> P1), 0°..180°."""
    return np.array(
        [
            vector_angle_deg(st["shock_top"] - st["P2"], st["P1"] - st["P2"])
            for st in states
        ],
        dtype=float,
    )


def state_transmission_sins(st):
    """Return (|sin γ| for pull-rod, |sin γ| for shock) at a single travel state."""
    s_link = abs_sin_angle(st["P3"] - st["B"], st["P3"] - st["P1"])
    s_shock = abs_sin_angle(st["shock_top"] - st["P2"], st["P2"] - st["P1"])
    return s_link, s_shock


def transmission_stats(states):
    """Return minimum transmission angles (deg) and their |sin| across full travel."""
    pairs = [state_transmission_sins(st) for st in states]
    min_s_link = min(p[0] for p in pairs)
    min_s_shock = min(p[1] for p in pairs)
    return {
        "min_s_link": min_s_link,
        "min_s_shock": min_s_shock,
        "min_deg_link": float(np.degrees(np.arcsin(np.clip(min_s_link, 0.0, 1.0)))),
        "min_deg_shock": float(np.degrees(np.arcsin(np.clip(min_s_shock, 0.0, 1.0)))),
    }


# --------------------------- AUTO-OPTIMIZATION ---------------------------

def optimize_geometry(g_base=G, target_curve=TARGET):
    """Optimize link_length, p1_p2, p2_p3, p3_p1 against target_curve and constraints."""
    bounds = [
        BOUNDS["link_length"],
        BOUNDS["p1_p2"],
        BOUNDS["p2_p3"],
        BOUNDS["p3_p1"],
    ]

    def build_candidate(params):
        link_len, p1_p2, p2_p3, p3_p1 = params
        for val, (lo, hi) in zip(params, bounds):
            if val < lo or val > hi:
                return None

        sides = (p1_p2, p2_p3, p3_p1)
        if max(sides) >= sum(sides) - max(sides) - 3.0:
            return None

        cand = replace(
            g_base,
            link_length=float(link_len),
            p1_p2=float(p1_p2),
            p2_p3=float(p2_p3),
            p3_p1=float(p3_p1),
        )
        try:
            mechanism(0.0, cand)
        except RuntimeError:
            return None
        return cand

    def loss(params):
        cand = build_candidate(params)
        if cand is None:
            return 1e6

        try:
            res = calculate(cand, samples=181)
        except RuntimeError:
            return 1e6

        if res["wheel_travel"][-1] < cand.wheel_travel - 0.5:
            return 1e5 + (cand.wheel_travel - res["wheel_travel"][-1]) * 100.0

        actual_lr = np.interp(target_curve[:, 0], res["wheel_travel"], res["lr"])
        if np.any(np.isnan(actual_lr)):
            return 1e6

        lr_err = np.mean((actual_lr - target_curve[:, 1]) ** 2)
        stroke_err = ((res["shock_compression"][-1] - cand.shock_stroke) / 10.0) ** 2

        t_stats = transmission_stats(res["states"])
        trans_penalty = 0.0
        for s_min in (t_stats["min_s_link"], t_stats["min_s_shock"]):
            if s_min < MIN_TRANSMISSION_SIN:
                trans_penalty += TRANSMISSION_WEIGHT * (MIN_TRANSMISSION_SIN - s_min) ** 2

        min_clearance_b = min_shock_to_b_clearance(res["states"])
        min_clearance_p1 = min_shock_to_p1_clearance(res["states"])
        clearance_penalty = 0.0
        for clearance, limit in (
            (min_clearance_b, MIN_SHOCK_B_CLEARANCE_MM),
            (min_clearance_p1, MIN_SHOCK_P1_CLEARANCE_MM),
        ):
            if clearance < limit:
                clearance_penalty += CLEARANCE_WEIGHT * (limit - clearance) ** 2

        max_p3_proj = max_p3_along_swingarm(res["states"])
        p3_proj_penalty = 0.0
        if max_p3_proj > MAX_P3_ALONG_SWINGARM_MM:
            p3_proj_penalty = P3_SWINGARM_WEIGHT * (
                max_p3_proj - MAX_P3_ALONG_SWINGARM_MM
            ) ** 2

        y_top = float(res["states"][-1]["wheel"][1])
        top_penalty = WHEEL_TOP_WEIGHT * ((y_top - cand.wheel_y_max) / 10.0) ** 2

        return (
            lr_err
            + 0.5 * stroke_err
            + trans_penalty
            + clearance_penalty
            + p3_proj_penalty
            + top_penalty
        )

    x0 = np.array([g_base.link_length, g_base.p1_p2, g_base.p2_p3, g_base.p3_p1])
    opt = minimize(
        loss,
        x0,
        method="Nelder-Mead",
        options={"maxiter": 450, "xatol": 0.05, "fatol": 1e-5},
    )

    best = build_candidate(opt.x)
    return best if best is not None else g_base


# --------------------------- REPORT AND PLOTS ---------------------------

def main():
    target_curve = make_target_curve(
        wheel_travel=G.wheel_travel,
        shock_stroke=G.shock_stroke,
        drop_pct=G.target_drop_pct,
        curvature=G.target_curvature,
        n_points=G.target_points,
    )

    print("Optimizing pull-rod and rocker dimensions for auto-generated TARGET...", flush=True)
    best_g = optimize_geometry(G, target_curve)
    st_zero = mechanism(0.0, best_g)
    result = calculate(best_g, samples=641)

    used_shock = result["shock_compression"][-1]
    remaining = best_g.shock_stroke - used_shock
    y_bot = float(result["states"][0]["wheel"][1])
    y_top = float(result["states"][-1]["wheel"][1])

    bump_wheel = None
    bump_lr = None
    if result["shock_compression"][-1] >= best_g.bumpstop_touch:
        bump_wheel = float(np.interp(
            best_g.bumpstop_touch,
            result["shock_compression"],
            result["wheel_travel"],
        ))
        bump_lr = float(np.interp(
            bump_wheel,
            result["wheel_travel"],
            result["lr"],
        ))

    target_x = target_curve[:, 0]
    target_lr = target_curve[:, 1]
    actual_lr_at_target = np.interp(
        target_x, result["wheel_travel"], result["lr"]
    )
    rmse = float(np.sqrt(np.mean((actual_lr_at_target - target_lr) ** 2)))
    target_poly = np.polyfit(target_x, target_lr, 2)
    valid_mask = np.isfinite(result["lr"])
    actual_poly = np.polyfit(
        result["wheel_travel"][valid_mask],
        result["lr"][valid_mask],
        2,
    )
    target_eq = format_quad_eq(target_poly)
    actual_eq = format_quad_eq(actual_poly)
    t_stats = transmission_stats(result["states"])
    shock_angles_deg = shock_p1_p2_angles_deg(result["states"])
    min_clearance_b = min_shock_to_b_clearance(result["states"])
    min_clearance_p1 = min_shock_to_p1_clearance(result["states"])
    max_p3_proj = max_p3_along_swingarm(result["states"])

    print("\n========== PROLINK CALCULATOR v10 (AUTO-TARGET) ==========")
    print(f"Target curve:                   {target_lr[0]:.3f} -> {target_lr[-1]:.3f} (drop {best_g.target_drop_pct:.1f}%, k = {best_g.target_curvature:.2f})")
    print(f"link_length (B-P3):             {best_g.link_length:.2f} mm")
    print(f"p1_p2 (swingarm ear - shock):   {best_g.p1_p2:.2f} mm")
    print(f"p2_p3 (shock - link):           {best_g.p2_p3:.2f} mm")
    print(f"p3_p1 (link - swingarm ear):    {best_g.p3_p1:.2f} mm")
    print(f"P2 at 0° (computed):            ({st_zero['P2'][0]:.3f}, {st_zero['P2'][1]:.3f})")
    print(f"P3 at 0° (computed):            ({st_zero['P3'][0]:.3f}, {st_zero['P3'][1]:.3f})")
    print(f"Swingarm angle at top-out:      {np.degrees(result['theta0']):.3f}°")
    print(f"Swingarm angle at full travel:  {np.degrees(result['theta1']):.3f}°")
    print(f"Wheel axle (top-out -> bottom): Y = {y_bot:.1f} -> {y_top:.1f} mm (target Y_max = {best_g.wheel_y_max:.1f} mm)")
    print(f"Target wheel travel:            {best_g.wheel_travel:.1f} mm")
    print(f"Computed shock stroke:          {used_shock:.2f} mm")
    print(f"Available shock stroke:         {best_g.shock_stroke:.1f} mm")
    print(f"Remaining shock stroke:         {remaining:.2f} mm")
    if bump_wheel is not None:
        print(
            f"Bumpstop touch ({best_g.bumpstop_touch:.0f} mm):        "
            f"wheel travel {bump_wheel:.1f} mm (LR = {bump_lr:.3f})"
        )
    print(f"Initial LR:                     {result['lr'][0]:.3f}")
    print(f"Final LR:                       {result['lr'][-1]:.3f}")
    print(f"RMSE (actual vs target):        {rmse:.4f}")
    print(f"Target curve polynomial:        {target_eq}")
    print(f"Actual curve polynomial:        {actual_eq}")
    print(f"Min transmission angle (B-P3):  {t_stats['min_deg_link']:.2f}°")
    print(f"Min transmission angle (P2):    {t_stats['min_deg_shock']:.2f}°")
    print(f"Shock — (P1-P2) angle range:    {shock_angles_deg.min():.2f}° .. {shock_angles_deg.max():.2f}°")
    print(f"Min shock clearance to B:       {min_clearance_b:.2f} mm")
    print(f"Min shock clearance to P1:      {min_clearance_p1:.2f} mm")
    print(f"Max P3 offset from P1 (arm):    {max_p3_proj:.2f} mm (limit <= {MAX_P3_ALONG_SWINGARM_MM:.1f} mm)")

    if result["stopped_early"]:
        print(
            f"WARNING: closure limit reached at swingarm angle "
            f"{np.degrees(result['theta1']):.2f}° "
            f"(wheel travel {result['wheel_travel'][-1]:.1f} mm)."
        )

    print("\nActual vs target LR comparison:")
    print("Wheel, mm | Target LR | Actual LR")
    for x, target, actual in zip(target_x, target_lr, actual_lr_at_target):
        print(f"{x:9.0f} | {target:9.3f} | {actual:9.3f}")

    fig, ax = plt.subplots(figsize=(12, 8))
    pivot = np.array([0.0, 0.0])
    ax.scatter(*pivot, marker="x", s=110, color="black", zorder=8,
               label="Swingarm pivot")

    x_top = float(np.sqrt(max(0.0, best_g.swingarm_length**2 - best_g.wheel_y_max**2)))
    ax.axhline(
        best_g.wheel_y_max, color="tab:purple", linestyle="--", linewidth=1.2,
        label=f"Target top wheel height (Y = {best_g.wheel_y_max:.0f} mm)",
    )
    ax.scatter(
        [x_top], [best_g.wheel_y_max], marker="*", s=140, color="tab:purple",
        edgecolors="black", zorder=9,
    )

    sample_indices = [0, len(result["states"]) // 2, -1]
    sample_labels = ["Top-out", "Mid-stroke", "Full travel"]
    sample_styles = ["-", "--", ":"]

    for idx, label, style in zip(sample_indices, sample_labels, sample_styles):
        st = result["states"][idx]
        ax.plot([pivot[0], st["wheel"][0]],
                [pivot[1], st["wheel"][1]],
                color="black", linestyle=style, linewidth=3,
                label=f"Swingarm — {label}")
        ax.plot([pivot[0], st["P1"][0]],
                [pivot[1], st["P1"][1]],
                color="0.45", linestyle=style, linewidth=1.4)
        ax.plot([st["B"][0], st["P3"][0]],
                [st["B"][1], st["P3"][1]],
                color="tab:green", linestyle=style, linewidth=2.5)
        tri = np.vstack([st["P1"], st["P2"], st["P3"], st["P1"]])
        ax.plot(tri[:, 0], tri[:, 1], color="tab:blue",
                linestyle=style, linewidth=2.5)
        ax.plot([st["shock_top"][0], st["P2"][0]],
                [st["shock_top"][1], st["P2"][1]],
                color="tab:red", linestyle=style, linewidth=2)
        for key, marker, size in [
            ("P1", "o", 55), ("P2", "s", 55), ("P3", "^", 55),
            ("B", "D", 45), ("wheel", "o", 65), ("shock_top", "X", 65)
        ]:
            pt = st[key]
            ax.scatter(pt[0], pt[1], marker=marker, s=size,
                       edgecolors="black", linewidths=0.5, zorder=7)

    s0 = result["states"][0]
    for name, text_label, offset in [
        ("P1", "P1: swingarm ear", (7, 8)),
        ("P2", "P2: lower shock", (7, -14)),
        ("P3", "P3: pull-rod/rocker", (7, 8)),
        ("B", "B: frame/pull-rod", (-85, -18)),
        ("wheel", "Wheel axle", (8, 8)),
        ("shock_top", "Upper shock mount", (8, 8)),
    ]:
        pt = s0[name]
        ax.annotate(text_label, pt, xytext=offset, textcoords="offset points",
                    fontsize=8)

    ax.set_title("Pro-Link v10: Optimized Mechanism Positions Across Travel")
    ax.set_xlabel("X, mm")
    ax.set_ylabel("Y, mm")
    ax.axis("equal")
    ax.grid(True)
    ax.legend(loc="best", fontsize=8)
    plt.tight_layout()

    fig_anim, ax_anim = plt.subplots(figsize=(10, 7))
    all_points = np.asarray([
        st[k] for st in result["states"]
        for k in ("wheel", "P1", "P2", "P3", "B", "shock_top")
    ])
    margin = 45
    ax_anim.set_xlim(all_points[:, 0].min() - margin,
                     all_points[:, 0].max() + margin)
    ax_anim.set_ylim(all_points[:, 1].min() - margin,
                     all_points[:, 1].max() + margin)
    ax_anim.set_aspect("equal", adjustable="box")
    ax_anim.grid(True)
    ax_anim.set_xlabel("X, mm")
    ax_anim.set_ylabel("Y, mm")
    ax_anim.set_title("Pro-Link Kinematics Animation")

    swing_line, = ax_anim.plot([], [], color="black", linewidth=4, label="Swingarm")
    rocker_line, = ax_anim.plot([], [], color="tab:blue", linewidth=3, label="Rocker")
    link_line, = ax_anim.plot([], [], color="tab:green", linewidth=3, label="Pull-rod")
    shock_line, = ax_anim.plot([], [], color="tab:red", linewidth=3, label="Shock")
    joint_scatter = ax_anim.scatter([], [], s=55, c="tab:orange",
                                    edgecolors="black", zorder=5)
    labels = {
        key: ax_anim.text(0, 0, key, fontsize=9)
        for key in ("P1", "P2", "P3", "B", "wheel", "shock_top")
    }
    travel_text = ax_anim.text(0.02, 0.96, "", transform=ax_anim.transAxes,
                               va="top", fontsize=10)
    ax_anim.legend(loc="lower right")

    def update(frame):
        st = result["states"][frame]
        swing_line.set_data([0, st["wheel"][0]], [0, st["wheel"][1]])
        tri = np.vstack([st["P1"], st["P2"], st["P3"], st["P1"]])
        rocker_line.set_data(tri[:, 0], tri[:, 1])
        link_line.set_data([st["B"][0], st["P3"][0]],
                           [st["B"][1], st["P3"][1]])
        shock_line.set_data([st["shock_top"][0], st["P2"][0]],
                            [st["shock_top"][1], st["P2"][1]])

        keys = ("P1", "P2", "P3", "B", "wheel", "shock_top")
        joint_scatter.set_offsets(np.array([st[k] for k in keys]))
        for key in keys:
            labels[key].set_position(st[key] + np.array([5, 5]))

        bump_tag = (
            " [BUMPSTOP]"
            if result["shock_compression"][frame] >= best_g.bumpstop_touch
            else ""
        )
        travel_text.set_text(
            f"Wheel travel: {result['wheel_travel'][frame]:.1f} mm    "
            f"Shock stroke: {result['shock_compression'][frame]:.1f} mm{bump_tag}"
        )
        return (swing_line, rocker_line, link_line, shock_line,
                joint_scatter, travel_text, *labels.values())

    animation = FuncAnimation(
        fig_anim, update, frames=len(result["states"]),
        interval=25, blit=False, repeat=True
    )

    fig2, ax2 = plt.subplots(figsize=(10, 5))
    ax2.plot(result["wheel_travel"], result["lr"], label="Actual LR")
    ax2.plot(
        target_curve[:, 0], target_curve[:, 1], "o--",
        label=f"Target LR (auto, -{best_g.target_drop_pct:.1f}%)",
    )
    if bump_wheel is not None:
        ax2.axvline(
            bump_wheel, color="tab:orange", linestyle="--",
            label=f"Bumpstop touch ({best_g.bumpstop_touch:.0f} mm shock / {bump_wheel:.1f} mm wheel)",
        )
        ax2.scatter(
            [bump_wheel], [bump_lr],
            color="tab:orange", s=80, zorder=8, edgecolors="black",
        )
        ax2.annotate(
            f"Bumpstop\n{best_g.bumpstop_touch:.0f} mm shock\n{bump_wheel:.1f} mm wheel",
            xy=(bump_wheel, bump_lr),
            xytext=(10, 14),
            textcoords="offset points",
            fontsize=8.5,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.9, edgecolor="tab:orange"),
            arrowprops=dict(arrowstyle="->", color="tab:orange"),
        )
    params_text = (
        f"link_length (B-P3):            {best_g.link_length:.2f} mm\n"
        f"p1_p2 (swingarm ear - shock):  {best_g.p1_p2:.2f} mm\n"
        f"p2_p3 (shock - link):          {best_g.p2_p3:.2f} mm\n"
        f"p3_p1 (link - swingarm ear):   {best_g.p3_p1:.2f} mm"
    )
    ax2.text(
        0.02, 0.04, params_text,
        transform=ax2.transAxes,
        va="bottom", ha="left",
        fontsize=9, family="monospace",
        bbox=dict(boxstyle="round,pad=0.4", facecolor="white", alpha=0.88, edgecolor="0.7"),
    )
    fit_text = (
        f"RMSE:   {rmse:.4f}\n"
        f"Target: {target_eq}\n"
        f"Actual: {actual_eq}"
    )
    ax2.text(
        0.98, 0.96, fit_text,
        transform=ax2.transAxes,
        va="top", ha="right",
        fontsize=8.5, family="monospace",
        bbox=dict(boxstyle="round,pad=0.4", facecolor="white", alpha=0.88, edgecolor="0.7"),
    )
    ax2.set_xlabel("Wheel travel, mm")
    ax2.set_ylabel("LR = wheel travel / shock stroke")
    ax2.set_title("Leverage Ratio Progression (Auto-Generated TARGET)")
    ax2.grid(True)
    ax2.legend(loc="lower left", bbox_to_anchor=(0.015, 0.28), frameon=True)
    plt.tight_layout()

    fig3, ax3 = plt.subplots(figsize=(10, 5))
    ax3.plot(result["wheel_travel"], result["shock_compression"])
    ax3.axhline(
        best_g.shock_stroke, linestyle="--",
        label=f"Full shock stroke ({best_g.shock_stroke:.0f} mm)",
    )
    ax3.axhline(
        best_g.bumpstop_touch, color="tab:orange", linestyle="--",
        label=f"Bumpstop touch ({best_g.bumpstop_touch:.0f} mm shock)",
    )
    if bump_wheel is not None:
        ax3.axvline(bump_wheel, color="tab:orange", linestyle=":", alpha=0.7)
        ax3.scatter(
            [bump_wheel], [best_g.bumpstop_touch],
            color="tab:orange", s=80, zorder=8, edgecolors="black",
        )
        ax3.annotate(
            f"Bumpstop touch\n({bump_wheel:.1f} mm; {best_g.bumpstop_touch:.0f} mm)",
            xy=(bump_wheel, best_g.bumpstop_touch),
            xytext=(-130, 14),
            textcoords="offset points",
            fontsize=8.5,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.9, edgecolor="tab:orange"),
            arrowprops=dict(arrowstyle="->", color="tab:orange"),
        )
    ax3.set_xlabel("Wheel travel, mm")
    ax3.set_ylabel("Shock compression, mm")
    ax3.set_title("Shock Compression vs Wheel Travel")
    ax3.grid(True)
    ax3.legend()
    plt.tight_layout()

    fig4, ax4 = plt.subplots(figsize=(10, 5))
    ax4.axhspan(45.0, 135.0, color="tab:green", alpha=0.10,
                label="High-durability zone (45°–135°)")
    ax4.axhline(90.0, color="tab:green", linestyle=":", linewidth=1.2,
                label="Optimum (90°)")
    ax4.axhline(MIN_TRANSMISSION_DEG, color="tab:red", linestyle="--", linewidth=1.2,
                label=f"Allowable limits ({MIN_TRANSMISSION_DEG:.0f}° / {180.0 - MIN_TRANSMISSION_DEG:.0f}°)")
    ax4.axhline(180.0 - MIN_TRANSMISSION_DEG, color="tab:red", linestyle="--", linewidth=1.2)
    ax4.plot(result["wheel_travel"], shock_angles_deg, color="tab:blue", linewidth=2.2,
             label="Angle: shock axis — segment P1–P2")
    if bump_wheel is not None:
        bump_angle = float(np.interp(bump_wheel, result["wheel_travel"], shock_angles_deg))
        ax4.axvline(bump_wheel, color="tab:orange", linestyle="--", alpha=0.8,
                    label=f"Bumpstop touch ({bump_wheel:.1f} mm wheel)")
        ax4.scatter([bump_wheel], [bump_angle], color="tab:orange", s=75,
                    zorder=8, edgecolors="black")
        ax4.annotate(
            f"Bumpstop\n{bump_angle:.1f}°",
            xy=(bump_wheel, bump_angle),
            xytext=(10, 12),
            textcoords="offset points",
            fontsize=8.5,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.9, edgecolor="tab:orange"),
            arrowprops=dict(arrowstyle="->", color="tab:orange"),
        )
    ax4.set_ylim(0.0, 180.0)
    ax4.set_xlabel("Wheel travel, mm")
    ax4.set_ylabel("Angle between shock axis and P1–P2, deg")
    ax4.set_title("Transmission Angle Between Shock Axis and Segment P1–P2")
    ax4.grid(True)
    ax4.legend(loc="best", fontsize=8.5)
    plt.tight_layout()

    plt.show()


if __name__ == "__main__":
    main()
