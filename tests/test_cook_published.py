"""Cook–Basmadjian's graphical construction as reproduced by Danner (1966).

https://preserve.lehigh.edu/system/files/derivatives/coverpage/427064.pdf
"""

import numpy as np
import pytest

from mixture_isotherms.equal_loading.cook_basmadjian import _mean_log_pressure, train


def test_danner_5a_oxygen_carbon_monoxide_published_construction():
    # Appendix A.5, run 54: O2 pressure (mmHg), volume (standard cc/g).
    p_o2 = np.array([0, 2.6, 9, 17.2, 29.3, 47, 72.3, 106, 160.7, 215.9,
                     290.3, 429.2, 578.8, 742.5, 881.1, 1003.7, 1151.2])
    v_o2 = np.array([0, 8.250, 18.076, 28.359, 41.117, 54.570, 67.294,
                     77.427, 86.875, 92.495, 97.511, 103.179, 107.017,
                     110.037, 112.120, 113.587, 115.056])
    # Fig. 5.16a: ordinate, log10[p_O2(v)/p_CO(v)], read from the
    # author's curve. Use that curve to reconstruct the inverse CO isotherm,
    # including the author's low-pressure continuation. An interpolation
    # from the origin to the sparse raw CO measurements changes the integral.
    v_scan = [0, 5, 10, 20, 40, 60, 80, 90, 95, 98, 100, 103, 107,
              110, 110.7, 111.8, 112.5]
    log10_ratio = [1.71, 1.70, 1.69, 1.66, 1.60, 1.54, 1.44, 1.40,
                   1.33, 1.23, 1.13, .90, .59, .24, .12, .054, 0.]
    v_co = np.linspace(0, v_scan[-1], 901)
    p_co = np.interp(v_co, v_o2, p_o2) / 10**np.interp(v_co, v_scan, log10_ratio)

    # Table 4.3 gives the pure-component loading at 1 atm. Table 5.2 gives the
    # limiting relative volatilities for O2/CO on 5A at -200 F.
    for limit, reported in ((110.7, 29.51), (111.8, 28.51)):
        log_alpha = (_mean_log_pressure(v_o2, p_o2, limit) -
                     _mean_log_pressure(v_co, p_co, limit))
        assert np.exp(log_alpha) == pytest.approx(reported, rel=.025)

    # Predicted x_O2 and total volume at equimolar feed, 1 atm, from the
    # published endpoints and the straight lines of Eqs. 5.33–5.36.
    bar_per_mmhg, stp_molar_volume = 1.01325/760, 22.414
    curves = [(p_o2*bar_per_mmhg, v_o2/stp_molar_volume),
              (p_co*bar_per_mmhg, v_co/stp_molar_volume)]
    q1, q2, outside = train("Cook_Basmadjian", curves)([1.01325/2]*2)
    assert not outside
    assert q1/(q1+q2) == pytest.approx(.0337, abs=.002)
    assert (q1+q2)*stp_molar_volume == pytest.approx(111.6, abs=.6)
