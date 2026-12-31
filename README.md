# ProLink Calculator

AI generated kinematic model and geometry optimizer for a Pro-Link rear suspension with a triangular rocker and frame-mounted link.
Used swingarm from XRV 750 (RA07a)
Target LR is AI generated for rally mode riding

## Features

- Tracks the chosen assembly branch from a reference horizontal swingarm pose (`p2_hint`, `p3_hint` at `0 deg`) to prevent branch flipping.
- Solves full shock extension angle (`shock_extended`) and sweeps through wheel travel (`wheel_travel`).
- Computes local leverage ratio (`LR = d(wheel travel) / d(shock travel)`) with respect to swingarm angle.
- Optimizes `link_length`, `p1_p2`, `p2_p3`, and `p3_p1` against a target `TARGET` leverage ratio curve and full shock stroke using `scipy.optimize.minimize` (`Nelder-Mead`).
- Displays static mechanism positions, a live kinematics animation, the leverage ratio curve with optimized dimensions in the bottom-left corner, and shock compression vs. wheel travel.

## Requirements

- Python 3.9+
- `numpy`
- `scipy`
- `matplotlib`

Install dependencies:

```bash
pip install -r requirements.txt
```

On Windows with the Python launcher:

```bash
py -m pip install -r requirements.txt
```

## Usage

Run the script:

```bash
prolink_calculator-v5_eng.py
```

On Windows:

```bash
prolink_calculator-v5_eng.py
```

If you rename `prolink_calculator-v5_eng.py` to `prolink_calculator.py`, update the command accordingly.

## Configuration

Edit the constants at the top of `prolink_calculator-v5_eng.py`:

- `Geometry`: swingarm length (`swingarm_length`), link length (`link_length`), pivot coordinates at horizontal swingarm (`rocker_pivot_local`, `link_anchor_frame`, `shock_top_frame`), branch hints (`p2_hint`, `p3_hint`), initial rocker side lengths (`p1_p2`, `p2_p3`, `p3_p1`), extended shock length (`shock_extended`), shock stroke (`shock_stroke`), and target wheel travel (`wheel_travel`).
- `TARGET`: `[wheel_travel_mm, target_lr]` points defining the desired progression curve.
- `BOUNDS`: `(min, max)` limits in millimeters for `link_length`, `p1_p2`, `p2_p3`, and `p3_p1`.

## License

Released under the MIT License. See `LICENSE` for details.
