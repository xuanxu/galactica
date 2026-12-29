import numpy as np
import pytest

from galactica.galaxy import Galaxy
from galactica.model import write_radial_grid


def test_radius_changes_halo_factors_without_changing_defaults():
    g = Galaxy()
    default = g.params["region_galactocentric_radio_kpc"]
    assert g.parameters(default)["star_formation_in_halo"] == g.star_formation_in_halo_factors()
    inner = g.parameters(1)["star_formation_in_halo"][0]
    outer = g.parameters(16)["star_formation_in_halo"][0]
    assert inner > outer > 0
    assert g.volume_disk(16) == pytest.approx(16 * g.volume_disk(1))
    assert g.params["region_galactocentric_radio_kpc"] == default


def test_radial_output(tmp_path):
    g = Galaxy()
    times = np.linspace(0, 0.1, 5)
    output_dir = tmp_path / "grid"
    write_radial_grid(g, times, output_dir)
    paths = sorted(output_dir.glob("*.csv"))
    assert [p.name for p in paths] == [f"R{r:02d}.csv" for r in range(1, 17)]
    rates = []
    for path in paths:
        data = np.genfromtxt(path, delimiter=",", names=True)
        np.testing.assert_allclose(data["time_gyr"], times)
        assert len(data.dtype.names) == 12
        rates.append(data["sfr_halo"][0])
    assert np.all(np.diff(rates) < 0)
