"""Published Ustinov–Vashchenko–Polyakov predictions and exact limiting cases."""
from itertools import product

import numpy as np
import pytest

from mixture_isotherms.lattice.ustinov_cavity import UstinovCavity, train


def test_source_nax_160k_nitrogen_argon():
    # Ustinov et al. (2001), 10.1023/A:1009561830576. Figure 2 marker
    # centres, digitized in Delta F/(n k_B T); physical reference is 1 kPa.
    # The caption's curve numbers appear transposed: the lower-energy
    # squares reproduce N2's pure curve in Fig. 1 (also checked below).
    # n=13 is the largest common plotted occupancy. No binary data are fitted.
    energy = np.array([
        [-6.57, -5.99, -4.40, -2.97, -1.95, -1.24, -.63, -.04, .48, .88, 1.29, 2.64, 7.02],
        [1.15, 1.84, 2.39, 2.83, 3.16, 3.43, 3.64, 3.84, 4.02, 4.24, 4.48, 4.78, 5.19],
    ])
    n = np.arange(1, 14)
    # Eq. 1: log(Q_n f_bar^n) = n[1 - energy_n + ln(f_bar/0.01)].
    log_q = np.column_stack((np.zeros(2), n * (1 - energy + np.log(100))))
    model = UstinovCavity(.59, np.diff(log_q, axis=1))
    np.testing.assert_allclose(model.loadings([.1, 0]), [3.95, 0], atol=.09)
    np.testing.assert_allclose(model.loadings([0, .1]), [0, 1.48], atol=.05)

    # Fig. 3, fixed total N2 series containing nine points (kPa). The
    # independent targets are the nine vertices of the published model
    # line (Fig. 5, curve 1), not the measured squares in that figure.
    p_kpa = np.array([[2.204, 4.124], [2.204, 7.830], [2.150, 11.722],
                      [2.150, 16.726], [2.416, 21.081], [2.150, 28.865],
                      [2.735, 41.189], [3.531, 50.178], [4.274, 59.537]])
    published = [35.17, 34.29, 33.58, 32.88, 30.22, 31.52, 26.98, 23.58, 21.68]
    loadings = np.array([model.loadings(p / 100) for p in p_kpa])
    selectivity = loadings[:, 0] / loadings[:, 1] * p_kpa[:, 1] / p_kpa[:, 0]
    np.testing.assert_allclose(selectivity, published, rtol=.04)


def test_direct_enumeration_and_exchange_symmetry():
    constants = np.array([[4., 1.3, 0.2], [0.6, 0.8, 2.2]])
    f = [.55, 1.4]
    model = UstinovCavity(.7, np.log(constants))
    total = 1.
    counts = np.zeros(2)
    for n in range(1, 4):
        for labels in product((0, 1), repeat=n):
            weight = np.prod([f[gas] * constants[gas, k] for k, gas in enumerate(labels)])
            total += weight
            counts += weight * np.bincount(labels, minlength=2)
    np.testing.assert_allclose(model.loadings(f), .7 * counts / total, rtol=1e-13)
    swapped = UstinovCavity(.7, np.log(constants[::-1]))
    np.testing.assert_allclose(swapped.loadings(f[::-1]), model.loadings(f)[::-1])
    assert np.all(model.loadings([0, 0]) == 0)
    assert model.loadings([0, np.finfo(float).max])[1] == pytest.approx(2.1)
    with pytest.raises(ValueError, match="finite nonnegative"):
        model.loadings([np.nan, .2])


def test_training_on_unary_data_recovers_mixture_and_range():
    n = np.arange(1, 6)
    energies = np.array([2 - n * .27, -1.3 + n * .18])
    log_q = np.column_stack((np.zeros(2), n * energies))
    model = UstinovCavity(.63, np.diff(log_q, axis=1))
    p = np.geomspace(.001, 12, 25)
    pure = [(p, [model.loadings([f, 0])[0] for f in p]),
            (p, [model.loadings([0, f])[1] for f in p])]
    inputs = {"cage_density_mol_kg": .63, "max_occupancy": 5, "free_energy_degree": 1}
    predict = train("Ustinov_cavity", pure, model_inputs=inputs)
    for f in ([.7, .16], [0, 1], [1, 0], [0, 0]):
        np.testing.assert_allclose(predict(f)[:2], model.loadings(f), atol=1e-9)
        assert not predict(f)[2]
    assert predict([20, .1])[2]
    with pytest.raises(ValueError, match="free_energy_degree"):
        train("Ustinov_cavity", pure, model_inputs=dict(inputs, free_energy_degree=5))
    with pytest.raises(ValueError, match="exceeds"):
        train("Ustinov_cavity", pure, model_inputs=dict(inputs, cage_density_mol_kg=.01))
