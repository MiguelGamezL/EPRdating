import numpy as np
import pytest

from eprdating import bootstrap_De, fit_dose_response


def synthetic(model_De=150.0, Imax=1000.0, D0=2000.0, noise=0.01, seed=1):
    rng = np.random.default_rng(seed)
    D = np.array([0, 50, 100, 200, 400, 800, 1600, 3200, 6400, 10000], float)
    I = Imax * (1 - np.exp(-(D + model_De) / D0))
    return D, I * (1 + noise * rng.standard_normal(D.size))


def test_sse_recovers_De():
    D, I = synthetic(noise=0.0)
    r = fit_dose_response(D, I, "SSE")
    assert r.De == pytest.approx(150.0, rel=1e-4)
    assert r.params["D0"] == pytest.approx(2000.0, rel=1e-4)


def test_noisy_fit_within_uncertainty():
    D, I = synthetic(noise=0.01, seed=7)
    r = fit_dose_response(D, I, "SSE", weighting="1/I^2")
    assert abs(r.De - 150.0) < 4 * r.De_sigma
    assert r.r2 > 0.999


@pytest.mark.parametrize("model", ["EXPLIN", "DSE", "LIN"])
def test_other_models_run(model):
    D, I = synthetic(noise=0.005)
    if model == "LIN":
        D, I = D[:5], I[:5]
    r = fit_dose_response(D, I, model)
    assert 100 < r.De < 200


def test_max_dose_cut_and_errors():
    D, I = synthetic()
    r = fit_dose_response(D, I, "SSE", max_dose=3200)
    assert r.dose.max() == 3200
    with pytest.raises(ValueError):
        fit_dose_response(D[:3], I[:3], "SSE")
    with pytest.raises(ValueError):
        fit_dose_response(D, I, "NOPE")


def test_samples_and_bootstrap():
    D, I = synthetic(noise=0.01, seed=3)
    r = fit_dose_response(D, I, "SSE")
    s = r.De_samples(2000, np.random.default_rng(0))
    assert np.std(s) == pytest.approx(r.De_sigma, rel=0.1)
    b = bootstrap_De(r, n=100, seed=0)
    assert b.size > 90 and abs(np.median(b) - r.De) < 3 * r.De_sigma


def test_linear_fit_with_a_noisy_low_dose_end():
    # the first four points alone fall with dose; the fit must still start inside its bounds
    D = np.arange(0, 181, 20.0)
    I = np.array([0.9, 0.3, 0.2, 0.5, 1.37, 1.2, 1.38, 2.25, 1.99, 1.80])
    f = fit_dose_response(D, I, "LIN", De_min=-np.inf)
    assert np.isfinite(f.De)
    assert list(f.params.values())[1] > 0


def test_series_with_repeated_doses():
    # several natural aliquots first, as in a planned series
    d = np.array([0, 0, 0, 0, 0, 100, 400, 1200, 2500, 2500.0])
    y = 7 * (1 - np.exp(-(d + 60) / 900))
    for model in ("SSE", "EXPLIN"):
        assert fit_dose_response(d, y, model=model).De == pytest.approx(60, rel=1e-3)
    with pytest.raises(ValueError, match="different doses"):
        fit_dose_response([0, 0, 0, 100, 100], [1, 1, 1, 2, 2.0])


@pytest.mark.parametrize("model", ["SSE", "EXPLIN", "DSE", "LIN"])
def test_units_do_not_change_the_fit(model):
    """In Gy or kGy, and whatever the size of the intensities, the same De."""
    from eprdating.doseresponse import MODELS

    true = {"SSE": (900.0, 1.0, 2500.0), "EXPLIN": (900.0, 1.0, 1500.0, 1e-4),
            "DSE": (900.0, 0.6, 800.0, 1.0, 20000.0), "LIN": (900.0, 1e-3)}[model]
    dose = np.array([0, 0, 200, 500, 1000, 2000, 4000, 8000, 16000, 32000], float)
    y = MODELS[model](dose, *true)
    noisy = y * (1 + 0.01 * np.random.default_rng(3).standard_normal(y.size))
    ref = fit_dose_response(dose, noisy, model, weighting="1/I^2")
    for k, g in ((1e-3, 1.0), (1e-3, 1e6), (1.0, 1e-5), (1e3, 1e4)):
        exact = fit_dose_response(k * dose, g * y, model)
        assert exact.De / k == pytest.approx(true[0], rel=1e-4)
        f = fit_dose_response(k * dose, g * noisy, model, weighting="1/I^2")
        assert f.De / k == pytest.approx(ref.De, rel=1e-4)
        assert f.De_sigma / k == pytest.approx(ref.De_sigma, rel=1e-2)


def test_the_fit_reaches_the_minimum():
    """A series where the fit used to stop at 729 Gy, with exact data of 711 Gy."""
    r = np.random.default_rng(593)
    De, D0 = 711.266, 711.266 * 5.2
    dose = np.concatenate([np.zeros(3), np.geomspace(0.2 * De, 4 * De, 6)])
    for scale in 10.0 ** r.uniform(-3, 6, 12):
        f = fit_dose_response(dose, scale * (1 - np.exp(-(dose + De) / D0)), "SSE")
        assert f.De == pytest.approx(De, rel=1e-6)
