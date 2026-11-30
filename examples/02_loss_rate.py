"""Example 2: the loss rate k of one drydown, and why its ratio is conservative (only numpy).

k = [(theta_a - theta_b) / dt] / (mean theta - theta_w) for each pair of consecutive overpasses. If water above the
floor decays exponentially with time scale tau, k = (2 / dt) tanh(dt / 2 tau): always below 1 / tau.
Run from the repository root: python examples/02_loss_rate.py
"""
import numpy as np

theta_w, theta_0 = 0.05, 0.32          # dry floor and first overpass after rain, m3 m-3
days = np.array([0.0, 2.0, 5.0, 8.0])  # SMAP overpasses


def k_pairs(theta, t):
    a, b = theta[:-1], theta[1:]
    return (a - b) / np.diff(t) / np.maximum((a + b) / 2 - theta_w, 0.005)


for name, tau in (("grassland", 8.0), ("cropland", 7.0)):
    theta = theta_w + (theta_0 - theta_w) * np.exp(-days / tau)
    k = k_pairs(theta, days)
    theory = 2 / np.diff(days) * np.tanh(np.diff(days) / (2 * tau))
    assert np.allclose(k, theory)
    print(f"{name:9s} tau = {tau:.0f} d  1/tau = {1 / tau:.4f}  k per pair = {np.round(k, 4)}")
print("\nTrue ratio of 1/tau: %.3f; ratio of k at dt = 3 d: %.3f (closer to 1)" % (
    8 / 7, np.tanh(3 / 14) / np.tanh(3 / 16)))
