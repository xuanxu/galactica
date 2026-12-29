from argparse import ArgumentParser
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.interpolate import interp1d
from galactica.galaxy import Galaxy


def precompute_death_rates(g, t_grid, psi_halo_interp, psi_disk_interp):
    D1h = np.array([g.death_rate(t, psi_halo_interp, 0.15, 4.0) for t in t_grid])
    D2h = np.array([g.death_rate(t, psi_halo_interp, 4.0, 100.0) for t in t_grid])
    D1d = np.array([g.death_rate(t, psi_disk_interp, 0.15, 4.0) for t in t_grid])
    D2d = np.array([g.death_rate(t, psi_disk_interp, 4.0, 100.0) for t in t_grid])
    kw = dict(bounds_error=False, fill_value=0.0)
    return (interp1d(t_grid, D1h, **kw), interp1d(t_grid, D2h, **kw),
            interp1d(t_grid, D1d, **kw), interp1d(t_grid, D2d, **kw))


def run_model(g, params, t_span, t_eval, death_rate_interps=None):
  solution = solve_ivp(g.evolution_step, t_span, g.initial_values(), args=(params,), t_eval=t_eval, method='Radau')
  if not solution.success:
      raise RuntimeError(f"Integration failed at R={params['radius']} kpc: {solution.message}")
  sfr_halo, sfr_disk = g.star_formation_rates(solution.y, params)
  return solution, sfr_halo, sfr_disk


def total_time_steps():
  """
  The stellar_lifetime of the most massive star considered (120 Msun) is around 3*10e6 years, i.e. 0.003 Gyrs,
  so our time step should be smaller than that because their contribution would be otherwise canceled.
  Taking 0.002 Gyrs as delta(t) we get: 13.2/0.002 = 6600 time steps.
  """
  return 6600


def write_radial_grid(g, time_eval, output_dir):
    """Solve the current equations independently at each integer radius in kpc."""
    output_dir.mkdir(parents=True, exist_ok=True)
    time_span = (time_eval[0], time_eval[-1])
    header = ("time_gyr,disk_H_gas,disk_H2_gas,disk_low_mass_stars,disk_massive_stars,"
              "disk_stars_remnants,halo_H_gas,halo_low_mass_stars,halo_massive_stars,"
              "halo_stars_remnants,sfr_halo,sfr_disk")
    for radius in range(1, g.params["max_radio"] + 1):
        params = g.parameters(radius)
        solution, sfr_halo, sfr_disk = run_model(g, params, time_span, time_eval)
        data = np.column_stack((solution.t, solution.y.T, sfr_halo, sfr_disk))
        np.savetxt(output_dir / f"R{radius:02d}.csv", data, delimiter=",", header=header, comments="")


def main():
    parser = ArgumentParser(description="Simulate spiral galaxy evolution.")
    parser.add_argument("--output-dir", type=Path,
                        help="Write one CSV per integer radius in kpc instead of plotting.")
    args = parser.parse_args()
    g = Galaxy()
    time_span = [0, 13.2]
    time_eval = np.linspace(time_span[0], time_span[1], total_time_steps())
    if args.output_dir is not None:
        write_radial_grid(g, time_eval, args.output_dir)
        return

    params = g.parameters(g.params["region_galactocentric_radio_kpc"])
    solution, sfr_halo, sfr_disk = None, None, None
    death_rates_interps = None

    for pass_num in range(1, 4):
        print(f"Pass {pass_num}/3...")
        if solution is not None:
            psi_halo_interp = interp1d(solution.t, sfr_halo, bounds_error=False, fill_value=0.0)
            psi_disk_interp = interp1d(solution.t, sfr_disk, bounds_error=False, fill_value=0.0)
            death_rates_interps = precompute_death_rates(g, time_eval, psi_halo_interp, psi_disk_interp)

        solution, sfr_halo, sfr_disk = run_model(g, params, time_span, time_eval, death_rates_interps)

    plot_results(solution, sfr_halo, sfr_disk)


def plot_results(solution, sfr_halo, sfr_disk):
    t = solution.t
    y = solution.y

    fig, (plot_disk, plot_halo, plot_sf) = plt.subplots(3, 1, figsize=(10, 11), sharex=True)

    plot_disk.set_title("Disk evolution")
    plot_disk.plot(t, y[0], label='Diffuse gas')
    plot_disk.plot(t, y[1], label='Molecular gas')
    plot_disk.plot(t, y[2], label='Low mass stars')
    plot_disk.plot(t, y[3], label='Massive stars')
    plot_disk.plot(t, y[4], label='Remnants')
    plot_disk.set_xlabel("Time (Gyr)")
    plot_disk.set_ylabel("Mass (Msun)")
    plot_disk.legend(fontsize=8)
    plot_disk.grid()

    plot_halo.set_title("Halo evolution")
    plot_halo.plot(t, y[5], label='Diffuse gas')
    plot_halo.plot(t, y[6], label='Low mass stars')
    plot_halo.plot(t, y[7], label='Massive stars')
    plot_halo.plot(t, y[8], label='Remnants')
    plot_halo.set_xlabel("Time (Gyr)")
    plot_halo.set_ylabel("Mass (Msun)")
    plot_halo.legend(fontsize=8)
    plot_halo.grid()

    plot_sf.set_title("Star Formation History")
    plot_sf.plot(t, sfr_halo, label='SFR halo (Ψ_H)')
    plot_sf.plot(t, sfr_disk, label='SFR disk (Ψ_D)')
    plot_sf.set_xlabel("Time (Gyr)")
    plot_sf.set_ylabel("SFR (Msun / time unit)")
    plot_sf.legend()
    plot_sf.grid()


    plt.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
