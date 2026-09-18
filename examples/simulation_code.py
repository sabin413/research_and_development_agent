import numpy as np
import pandas as pd


def thomas_solve(a, b, c, d):
    """
    Solve tridiagonal system using the Thomas algorithm.
    a: sub-diagonal (length n, a[0] unused)
    b: main diagonal (length n)
    c: super-diagonal (length n, c[-1] unused)
    d: right-hand side (length n)
    """
    n = len(d)
    cp = np.empty(n)
    dp = np.empty(n)

    cp[0] = c[0] / b[0]
    dp[0] = d[0] / b[0]

    for i in range(1, n):
        denom = b[i] - a[i] * cp[i - 1]
        cp[i] = c[i] / denom if i < n - 1 else 0.0
        dp[i] = (d[i] - a[i] * dp[i - 1]) / denom

    x = np.empty(n)
    x[-1] = dp[-1]
    for i in range(n - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]

    return x


def solve(lam, L=8.0, n_points=801, n_steps=15000, t_max=300.0, n_snapshots=50):
    """
    Solve the coupled Stefan-type heat conduction / phase-change problem
    using the IMEX finite-difference scheme described in the formulation.

    Parameters
    ----------
    lam : float
        Latent heat / Stefan parameter (lambda).
    L : float
        Domain length (x in [0, L]).
    n_points : int
        Number of spatial grid points (N+1), including boundaries.
    n_steps : int
        Number of time steps.
    t_max : float
        Final simulation time.
    n_snapshots : int
        Number of snapshots (approx.) to save into the output DataFrame.

    Returns
    -------
    pandas.DataFrame
        Long-format DataFrame with columns: x, t, T, phi
    """
    N = n_points - 1  # index of last grid point
    dx = L / N
    dt = t_max / n_steps
    r = dt / dx ** 2

    x = np.linspace(0.0, L, N + 1)

    # --- Initial conditions ---
    T = np.zeros(N + 1)
    T[0] = -1.0
    phi = np.zeros(N + 1)

    # --- Build tridiagonal matrix coefficients (constant in time) ---
    a = np.zeros(N + 1)  # sub-diagonal
    b = np.zeros(N + 1)  # main diagonal
    c = np.zeros(N + 1)  # super-diagonal

    # Row 0: Dirichlet
    b[0] = 1.0
    c[0] = 0.0

    # Interior rows
    for i in range(1, N):
        a[i] = -r
        b[i] = 1.0 + 2.0 * r
        c[i] = -r

    # Row N: Neumann (ghost point folded)
    a[N] = -2.0 * r
    b[N] = 1.0 + 2.0 * r

    # --- Determine snapshot schedule ---
    snapshot_steps = np.unique(
        np.linspace(0, n_steps, min(n_snapshots, n_steps + 1), dtype=int)
    )
    snapshot_set = set(snapshot_steps.tolist())

    records = []

    # Save initial state (n=0, t=0)
    if 0 in snapshot_set:
        t_val = 0.0
        for xi, Ti, phii in zip(x, T, phi):
            records.append((xi, t_val, Ti, phii))

    # --- Time stepping loop ---
    for n in range(1, n_steps + 1):
        f = (1.0 - phi) * np.maximum(-T, 0.0)  # reaction term, using old T, phi

        # Build RHS
        rhs = T + dt * lam * f
        rhs[0] = -1.0  # Dirichlet override

        T_new = thomas_solve(a, b, c, rhs)

        # Explicit phi update using OLD T, phi
        phi = phi + dt * f
        phi = np.clip(phi, 0.0, 1.0)

        T = T_new

        if n in snapshot_set:
            t_val = n * dt
            for xi, Ti, phii in zip(x, T, phi):
                records.append((xi, t_val, Ti, phii))

    df = pd.DataFrame(records, columns=["x", "t", "T", "phi"])
    return df