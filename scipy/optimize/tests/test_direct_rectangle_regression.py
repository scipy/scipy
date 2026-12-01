from scipy.optimize import direct

def test_direct_rejects_ineligible_rectangles():
    def objective(x):
        return (x[0] - 0.45)**2 + (x[1] - 0.6)**2
    result = direct(objective, [(0, 1), (0, 1)], locally_biased=False, maxfun=100)
    assert result.nfev <= 101
    assert result.fun < 1e-6
