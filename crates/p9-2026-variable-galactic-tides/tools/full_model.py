#!/usr/bin/env python3
"""Full Galactic potential of Bougakov et al. (2026), Sect. 2.

Writes independently calculated trajectories and Cartesian potential Hessians.
Rust rotates the tensors into G1..G6 and does every comparison. The authors'
tabulated series is read only for its positions and times, so that our field
can also be evaluated along their orbit; none of its tide values enter here.

Requires the pinned AGAMA commit f302756 on PYTHONPATH, and numpy.

The axisymmetric part and the bar come from AGAMA, as in the linked example.
The spiral arms have two prescriptions:

  analytic (default)  Eq. 1 evaluated in closed form, as Sect. 2 says ("they
                      are directly computed in our code"), with the radial
                      taper of width 0.5 kpc that section quotes, at both
                      cut-offs of both modes. Force and Hessian are computed
                      here from the expression; no grid is involved.
  solved              what this crate used before the authors' series could be
                      read: the Laplacian density of the same expression cut at
                      |z| = 0.13 kpc and solved globally by AGAMA, with the
                      linked example's taper widths (0.3 and 1.1612 kpc).

Orbits are integrated with fixed-step fourth-order Runge-Kutta. The paper uses
SABA2 with isochrone splitting at 1 Myr; both solve the same equations.
"""
import argparse
import json
import os
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "6")
import numpy as np
import agama
import khalil_potential as k

AGAMA_COMMIT = "f302756b8af2b763db58e278e30478517dc8eea3"
# Sect. 2: scale height, outer cut-offs and taper width that replace the
# linked example's values.
ARM_HEIGHT = 0.260
ARM_OUTER = {2: 12.75, 3: 11.6}
TAPER_WIDTH = 0.5
DENSITY_CUT = 0.130
# Eq. 20-22: Sun at +x in the linked code's counter-clockwise convention, with
# cylindrical velocity (v_R, v_phi, v_z). Eq. 23 is the alternative velocity.
NOMINAL = np.array([8.275, 0.0, 0.0208, -11.1, 250.2, 7.25])
ALTERNATIVE = np.array([8.275, 0.0, 0.0208, -12.9, 250.2, 7.78])
SIGMA = np.array([0.1, 0.0, 0.01, 1.25, 3.0, 0.6])
# Strengths stay constant; the example's growth factor belongs to its
# distribution-function calculation.
STEADY = np.array([[0.0, 1.0, 1.0], [1.0, 1.0, 1.0]])
# mode: amplitude, pattern speed, pitch, phase, inner cut-off, example widths
ARMS = {
    2: (k.A_2, k.Omegas_2, k.pitch_angle_2, k.phi0_2, k.R_cutoff_arms_2, k.width_R_inner_2, k.width_R_outer_2),
    3: (k.A_3, k.Omegas_3, k.pitch_angle_3, k.phi0_3, k.R_cutoff_arms_3, k.width_R_inner_3, k.width_R_outer_3),
}
SAMPLES = 1001


def arm_gradient(mode, xyz, times):
    """Closed-form gradient of Eq. 1 with the Sect. 2 taper, (km/s)^2/kpc.

    The terms follow the derivative bookkeeping of the linked example's
    Laplacian (tools/khalil_potential.py), with the rotation made explicit.
    """
    amplitude, speed, pitch, phase, inner, _, _ = ARMS[mode]
    radius = np.hypot(xyz[:, 0], xyz[:, 1])
    azimuth = np.arctan2(xyz[:, 1], xyz[:, 0])
    z = xyz[:, 2]
    inside = (radius - inner) / TAPER_WIDTH
    outside = (ARM_OUTER[mode] - radius) / TAPER_WIDTH
    rise = 0.5 * (1 + np.tanh(inside))
    fall = 0.5 * (1 + np.tanh(outside))
    taper = rise * fall
    d_taper = (0.5 / TAPER_WIDTH / np.cosh(inside) ** 2) * fall - (0.5 / TAPER_WIDTH / np.cosh(outside) ** 2) * rise

    wavenumber = mode / (radius * np.sin(pitch))
    d_wavenumber = -wavenumber / radius
    damping = 1 + 0.3 * wavenumber * ARM_HEIGHT
    reduction = 1 / damping + wavenumber * ARM_HEIGHT
    d_reduction = d_wavenumber * ARM_HEIGHT - 0.3 * ARM_HEIGHT * d_wavenumber / damping**2
    beta = wavenumber * ARM_HEIGHT * (1 + 0.4 * wavenumber * ARM_HEIGHT)
    d_beta = d_wavenumber * ARM_HEIGHT + 0.8 * ARM_HEIGHT**2 * wavenumber * d_wavenumber
    scale = -amplitude / (k.R0 * wavenumber * reduction)
    d_scale = -scale * (d_wavenumber / wavenumber + d_reduction / reduction)

    angle = mode * (azimuth - speed * times + np.log(radius / k.R0) / np.tan(pitch) - phase)
    wave, d_wave_radius, d_wave_azimuth = np.cos(angle), -np.sin(angle) * mode / (np.tan(pitch) * radius), -np.sin(angle) * mode

    u = z * wavenumber / beta
    sech, tanh = 1 / np.cosh(u), np.tanh(u)
    vertical = sech**beta
    d_vertical_radius = vertical * (d_beta * np.log(sech) - z * tanh * (d_wavenumber - wavenumber * d_beta / beta))
    d_vertical_z = -wavenumber * tanh * vertical

    envelope = taper * scale
    d_envelope = d_taper * scale + taper * d_scale
    d_radius = d_envelope * wave * vertical + envelope * d_wave_radius * vertical + envelope * wave * d_vertical_radius
    d_azimuth = envelope * d_wave_azimuth * vertical / radius
    d_z = envelope * wave * d_vertical_z
    cos, sin = xyz[:, 0] / radius, xyz[:, 1] / radius
    return np.column_stack((d_radius * cos - d_azimuth * sin, d_radius * sin + d_azimuth * cos, d_z))


def arms_gradient(xyz, times):
    return sum(arm_gradient(mode, xyz, times) for mode in ARMS)


def arms_hessian(xyz, times, step=1e-5):
    """Central differences of the closed-form gradient: xx, yy, zz, xy, yz, zx."""
    columns = []
    for axis in range(3):
        offset = np.zeros(3)
        offset[axis] = step
        columns.append((arms_gradient(xyz + offset, times) - arms_gradient(xyz - offset, times)) / (2 * step))
    return np.column_stack(
        (
            columns[0][:, 0],
            columns[1][:, 1],
            columns[2][:, 2],
            0.5 * (columns[0][:, 1] + columns[1][:, 0]),
            0.5 * (columns[1][:, 2] + columns[2][:, 1]),
            0.5 * (columns[2][:, 0] + columns[0][:, 2]),
        )
    )


class Model:
    """An AGAMA potential plus, optionally, the closed-form arms."""

    def __init__(self, potential, analytic_arms):
        self.potential = potential
        self.analytic_arms = analytic_arms

    def acceleration(self, xyz, time):
        times = np.full(len(xyz), time)
        force = self.potential.force(xyz, t=times)
        return force - arms_gradient(xyz, times) if self.analytic_arms else force

    def hessian(self, xyz, times):
        tensor = -self.potential.eval(xyz, der=True, t=times)
        return tensor + arms_hessian(xyz, times) if self.analytic_arms else tensor

    def integrate(self, initial, time_unit_myr, substeps):
        """Back 1 Gyr for a batch of initial conditions; states every 1 Myr."""
        state = np.atleast_2d(np.array(initial, dtype=float))
        step = -1.0 / time_unit_myr / substeps
        history = [state.copy()]

        def rate(time, y):
            return np.hstack((y[:, 3:], self.acceleration(y[:, :3], time)))

        for index in range((SAMPLES - 1) * substeps):
            time = index * step
            k1 = rate(time, state)
            k2 = rate(time + step / 2, state + step / 2 * k1)
            k3 = rate(time + step / 2, state + step / 2 * k2)
            k4 = rate(time + step, state + step * k3)
            state = state + step / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            if (index + 1) % substeps == 0:
                history.append(state.copy())
        times = -np.arange(SAMPLES) / time_unit_myr
        return times, np.array(history).transpose(1, 0, 2)


def rounded(array, digits=10):
    """Nested lists at a fixed number of significant digits, to keep the artifact small."""
    return json.loads(json.dumps(np.asarray(array).tolist()), parse_float=lambda text: float(f"{float(text):.{digits}g}"))


def orbit_record(model, times, state, time_unit_myr):
    return dict(
        times_myr=rounded(times * time_unit_myr),
        positions_kpc=rounded(state[:, :3]),
        hessian=rounded(model.hessian(state[:, :3], times), 8),
    )


def tide_parameters(xyz, raw):
    """G1..G6 in Eq. 3-5's frame (x' to the Galactic centre); mirrors full_model.rs."""
    tensor = raw[:, [0, 3, 5, 3, 1, 4, 5, 4, 2]].reshape(-1, 3, 3)
    radial = xyz / np.linalg.norm(xyz, axis=1)[:, None]
    azimuthal = np.column_stack((-xyz[:, 1], xyz[:, 0], np.zeros(len(xyz))))
    azimuthal /= np.linalg.norm(azimuthal, axis=1)[:, None]
    basis = np.stack((-radial, -azimuthal, np.cross(radial, azimuthal)), axis=2)
    rotated = np.einsum("nji,njk,nkl->nil", basis, tensor, basis)
    return np.stack((rotated[:, 0, 0], rotated[:, 1, 1], rotated[:, 2, 2], rotated[:, 0, 1], rotated[:, 0, 2], rotated[:, 1, 2]), axis=1)


def sample_record(model, times, state):
    raw = model.hessian(state[:, :3], times)
    g = tide_parameters(state[:, :3], raw)
    density = (raw[:, 0] + raw[:, 1] + raw[:, 2]) / (4 * np.pi * agama.G) / 1e9
    ratios = np.max(np.abs(g[:, [0, 1, 3, 4, 5]] / g[:, 2:3]), axis=0)
    # Positional, in the field order of full_model.rs's Sample: G3 extrema,
    # density extrema (Msun/pc^3), largest |Gi/G3| for i = 1, 2, 4, 5, 6.
    return [rounded([g[:, 2].min(), g[:, 2].max()], 6), rounded([density.min(), density.max()], 6), rounded(ratios, 5)]


def published_rows(path, time_unit_myr):
    rows = np.array([line.split(",") for line in Path(path).read_text().splitlines() if line[:1] in "-0123456789"], dtype=float)
    return rows[:, 1:4], rows[:, 0] * 1000 / time_unit_myr


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", required=True)
    parser.add_argument("--refine", type=int, default=1, help="multiplies every AGAMA grid size")
    parser.add_argument("--substeps", type=int, default=10, help="Runge-Kutta steps per Myr")
    parser.add_argument("--samples", type=int, default=32)
    parser.add_argument("--arms", choices=["analytic", "solved"], default="analytic")
    parser.add_argument("--published", help="reduced nominal series; our fields are evaluated at its rows")
    parser.add_argument("--published-alternative", help="reduced alternative series, likewise")
    parser.add_argument("--nominal-only", action="store_true", help="write only the nominal orbit (convergence file)")
    args = parser.parse_args()
    k.GRID_REFINEMENT = args.refine
    time_unit_myr = agama.getUnits()["time"]

    # Sect. 2: CylSpline for the disks, Multipole for the spheroids.
    disks = agama.Density(k.stellar_disk_params, k.gas_disk_params)
    spheroids = agama.Density(k.bulge_params, k.DM_halo_params)
    smooth = agama.Potential(
        agama.Potential(
            type="CylSpline", density=disks, Rmin=0.01, Rmax=100.0, zmin=0.01, zmax=30.0, gridSizeR=60 * args.refine, gridSizeZ=60 * args.refine, mmax=0
        ),
        agama.Potential(type="Multipole", density=spheroids, lmax=12, gridSizeR=80 * args.refine, rmin=0.001, rmax=1000.0),
    )
    bar = k.get_bar_potential(smooth, STEADY, k.mpars, k.R_max, k.phi_bar, k.Omegab, k.modes, k.ksi)
    with_bar = agama.Potential(smooth, bar)
    axisymmetric = Model(smooth, False)
    barred = Model(with_bar, False)

    def solved():
        arms = [
            k.get_spiral_potential(STEADY, mode, a, speed, pitch, phase, k.R0, inner, ARM_OUTER[mode], DENSITY_CUT, w_in, w_out, ARM_HEIGHT)
            for mode, (a, speed, pitch, phase, inner, w_in, w_out) in ARMS.items()
        ]
        return Model(agama.Potential(with_bar, *arms), False)

    full = solved() if args.arms == "solved" else Model(with_bar, True)
    print("Potential built; integrating", flush=True)

    draws = NOMINAL + np.random.default_rng(20261231).normal(size=(args.samples, 6)) * SIGMA
    batch = [NOMINAL] if args.nominal_only else np.vstack((NOMINAL, ALTERNATIVE, draws))
    times, full_states = full.integrate(batch, time_unit_myr, args.substeps)
    result = dict(
        agama_commit=AGAMA_COMMIT,
        time_unit_myr=time_unit_myr,
        agama_g=agama.G,
        refine=args.refine,
        substeps=args.substeps,
        arms=args.arms,
        initial=NOMINAL.tolist(),
        nominal=orbit_record(full, times, full_states[0], time_unit_myr),
    )
    if not args.nominal_only:
        sun = NOMINAL[None, :3]
        _, smooth_states = axisymmetric.integrate(np.vstack((NOMINAL, draws)), time_unit_myr, args.substeps)
        _, barred_states = barred.integrate(NOMINAL, time_unit_myr, args.substeps)
        trace = lambda xyz: float(np.sum(full.hessian(xyz, np.zeros(1))[0, :3]) / (4 * np.pi * agama.G) / 1e9)
        result.update(
            alternative_initial=ALTERNATIVE.tolist(),
            density_solar=trace(sun),
            density_plane=trace(np.array([[8.275, 0.0, 0.0]])),
            alternative=orbit_record(full, times, full_states[1], time_unit_myr),
            axisymmetric=orbit_record(axisymmetric, times, smooth_states[0], time_unit_myr),
            barred=orbit_record(barred, times, barred_states[0], time_unit_myr),
            # Eq. 20-22's independent Gaussians with a seed of our own; the
            # paper's million-orbit sample is not published.
            ensemble=[sample_record(full, times, state) for state in full_states[2:]],
            ensemble_axisymmetric=[sample_record(axisymmetric, times, state) for state in smooth_states[1:]],
        )
        if args.published:
            xyz, at = published_rows(args.published, time_unit_myr)
            result["at_published"] = dict(
                axisymmetric=rounded(axisymmetric.hessian(xyz, at), 8),
                barred=rounded(barred.hessian(xyz, at), 8),
                analytic_arms=rounded(Model(with_bar, True).hessian(xyz, at), 8),
                solved_arms=rounded(solved().hessian(xyz, at), 8),
            )
        if args.published_alternative:
            xyz, at = published_rows(args.published_alternative, time_unit_myr)
            result["at_published_alternative"] = rounded(full.hessian(xyz, at), 8)
    Path(args.out).write_text(json.dumps(result, separators=(",", ":")) + "\n")
    print("wrote", args.out, flush=True)


if __name__ == "__main__":
    main()
