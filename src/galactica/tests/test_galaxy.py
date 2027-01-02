import pytest
import galactica
from galactica import galaxy, settings


def test_default_initializing():
    g = galaxy.Galaxy()
    assert g.params == settings.default_settings()


def test_default_settings_are_local_to_each_galaxy(monkeypatch):
    first = galaxy.Galaxy()
    second = galaxy.Galaxy()
    height = first.params["disk_height_kpc"]
    original_volume = second.volume_disk()

    monkeypatch.setitem(first.params, "disk_height_kpc", 2 * height)

    assert first.volume_disk() == 2 * original_volume
    assert second.volume_disk() == original_volume


def test_initial_values_use_galaxy_masses():
    params = settings.default_settings()
    params.update(disk_mass=2e11, halo_virial_mass=8e11)
    g = galaxy.Galaxy(params)

    expected = settings.default_initial_values()
    expected[0], expected[5] = 2e11, 8e11
    assert g.initial_values() == expected

    g.params["disk_mass"] = 0
    assert g.initial_values()[0] == 0


def test_initial_values_keep_defaults_for_unspecified_masses():
    params = settings.default_settings()
    del params["halo_virial_mass"]
    params["disk_mass"] = 3e11
    initial = galaxy.Galaxy(params).initial_values()

    assert initial[5] == settings.default_settings()["halo_virial_mass"]
    assert initial[0] == 3e11
    assert "halo_virial_mass" not in params
