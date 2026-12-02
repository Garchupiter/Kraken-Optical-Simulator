"""A mirror takes its reflectance from the ray's power once, and a reflected ray goes on in the medium it came through.

``__CollectData`` wrote a MIRROR's reflectance both as the surface's share (``tt``) and as what the medium before it lets
through (``BULK_TRANS``), and multiplied them: an aluminium mirror kept R**2 of the light. The glass before a mirror was not
counted, and the medium after a reflection was taken as the mirror's (no absorption), so a Mangin mirror's glass absorbed
nothing on the way back.
"""
import numpy as np


def _plane(thickness, glass, diameter=40.0):
    import KrakenOS as Kos

    surface = Kos.surf()
    surface.Rc = 0.0
    surface.Thickness = thickness
    surface.Glass = glass
    surface.Diameter = diameter
    return surface


def _system(*rows):
    import KrakenOS as Kos

    return Kos.system([_plane(20.0, "AIR"), *rows], Kos.Setup(), build=0)


def _aluminium(system, wavelength, outside=1.0):
    """Normal-incidence reflectance of the setup's first metal (aluminium) seen from a medium of index ``outside``."""
    setup = system.SETUP
    n = float(np.interp(wavelength, setup.W_met[0], setup.N_met[0]))
    k = float(np.interp(wavelength, setup.W_met[0], setup.K_met[0]))
    return ((n - outside) ** 2 + k ** 2) / ((n + outside) ** 2 + k ** 2)


def _through(system, wavelength):
    system.Trace([0.0, 1.0, 0.0], [0.0, 0.0, 1.0], wavelength)
    return float(np.ravel(system.TT)[-1])


def test_a_mirror_takes_its_reflectance_once():
    for wavelength in (0.45, 0.55, 0.80):
        system = _system(_plane(-30.0, "MIRROR"), _plane(0.0, "AIR"))
        reflectance = _aluminium(system, wavelength)
        np.testing.assert_allclose(_through(system, wavelength), reflectance, rtol=0.0, atol=1e-12)


def test_two_mirrors_take_their_reflectances_once_each():
    system = _system(_plane(-30.0, "MIRROR"), _plane(30.0, "MIRROR"), _plane(0.0, "AIR"))
    np.testing.assert_allclose(_through(system, 0.55), _aluminium(system, 0.55) ** 2, rtol=0.0, atol=1e-12)


def test_a_mangin_mirror_absorbs_both_ways():
    system = _system(_plane(8.0, "SF66"), _plane(-8.0, "MIRROR"), _plane(-30.0, "AIR"), _plane(0.0, "AIR"))
    got = _through(system, 0.40)
    index, alpha = float(system.N_Prec[1]), float(system.AlphaPrecal[1])
    assert alpha > 0.01                                       # SF66 absorbs at 0.40 um
    face = 1.0 - ((index - 1.0) / (index + 1.0)) ** 2         # in and out through the front face
    expected = face ** 2 * np.exp(-2.0 * alpha * 8.0) * _aluminium(system, 0.40, index)
    np.testing.assert_allclose(got, expected, rtol=0.0, atol=1e-12)
