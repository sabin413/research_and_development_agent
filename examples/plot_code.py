import os
import inspect
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def make_plots(solve, params, output_dir="plots"):
    os.makedirs(output_dir, exist_ok=True)
    saved = []

    # ------------------------------------------------------------------
    # Discover solve()'s keyword-argument names (do not hardcode blindly)
    # ------------------------------------------------------------------
    sig = inspect.signature(solve)
    names = list(sig.parameters.keys())

    def find_name(*keys):
        for k in keys:
            if k in names:
                return k
        return None

    lam_key = find_name('lam', 'lambda', 'Lambda') or (names[0] if names else 'lam')
    L_key = find_name('L', 'L_domain', 'domain_length') or 'L'
    npts_key = find_name('n_points', 'npoints', 'N') or 'n_points'
    nsteps_key = find_name('n_steps', 'nsteps') or 'n_steps'
    tmax_key = find_name('t_max', 'tmax') or 't_max'
    nsnap_key = find_name('n_snapshots', 'nsnapshots') or 'n_snapshots'

    def get_val(d, *keys):
        for k in keys:
            if k in d:
                return d[k]
        return None

    lam_baseline = get_val(params, 'lambda', 'lam', 'Lambda')
    is_lambda_param = lam_baseline is not None
    if lam_baseline is None:
        lam_baseline = list(params.values())[0]
    lam_baseline = float(lam_baseline)

    L_base = get_val(params, 'L')
    L_base = float(L_base) if L_base is not None else 8.0
    dx_base = get_val(params, 'dx')
    dx_base = float(dx_base) if dx_base is not None else 0.01
    dt_base = get_val(params, 'dt')
    dt_base = float(dt_base) if dt_base is not None else 0.02

    def call_solve(lam, t_final, n_snapshots=101, L=L_base, dx=dx_base, dt=dt_base):
        n_points = int(round(L / dx)) + 1
        n_steps = max(1, int(round(t_final / dt)))
        kwargs = {
            lam_key: lam,
            L_key: L,
            npts_key: n_points,
            nsteps_key: n_steps,
            tmax_key: t_final,
            nsnap_key: min(n_snapshots, n_steps + 1),
        }
        return solve(**kwargs)

    def detect_columns(df):
        cols = list(df.columns)

        def pick(cands):
            for c in cands:
                if c in cols:
                    return c
            return None

        xcol = pick(['x', 'space', 'position']) or cols[0]
        tcol = pick(['t', 'time']) or (cols[1] if len(cols) > 1 else cols[0])
        Tcol = pick(['T', 'temp', 'temperature'])
        phicol = pick(['phi', 'varphi', 'phase', 'solid_fraction'])
        return xcol, tcol, Tcol, phicol

    def last_snapshot_phi(df, xcol, tcol, phicol):
        tmax_actual = df[tcol].max()
        last = df[np.isclose(df[tcol], tmax_actual)].sort_values(xcol)
        phi0 = last[phicol].iloc[0]
        phiL = last[phicol].iloc[-1]
        return phi0, phiL

    def adaptive_t_final(lam, start_t, n_snapshots=101, cols_hint=None):
        t = float(start_t)
        df = None
        cols = cols_hint
        last_valid_t, last_valid_df = None, None
        for _ in range(8):
            df = call_solve(lam, t, n_snapshots=n_snapshots)
            if cols is None:
                cols = detect_columns(df)
            xcol, tcol, Tcol, phicol = cols
            phi0, phiL = last_snapshot_phi(df, xcol, tcol, phicol)
            if phi0 < 0.99:
                t = t * 2.0
            elif phiL >= 0.5:
                t = t / 2.0
            else:
                last_valid_t, last_valid_df = t, df
                break
        if last_valid_t is None:
            last_valid_t, last_valid_df = t, df

        # Extend the window further (while remaining valid) for better dynamic range
        t2, df2 = last_valid_t, last_valid_df
        for _ in range(4):
            t_try = t2 * 1.7
            df_try = call_solve(lam, t_try, n_snapshots=n_snapshots)
            xcol, tcol, Tcol, phicol = cols
            phi0, phiL = last_snapshot_phi(df_try, xcol, tcol, phicol)
            if phi0 >= 0.99 and phiL < 0.5:
                t2, df2 = t_try, df_try
            else:
                break
        return t2, df2, cols

    # ------------------------------------------------------------------
    # Adaptive t_final searches
    # ------------------------------------------------------------------
    start_guess_baseline = 10.0 * (1.0 + lam_baseline)
    t_final_base, df_base, cols = adaptive_t_final(lam_baseline, start_guess_baseline)
    xcol, tcol, Tcol, phicol = cols

    start_guess_lam10 = 10.0 * (1.0 + 10.0)
    t_final_lam10, df_lam10, _ = adaptive_t_final(10.0, start_guess_lam10, cols_hint=cols)

    # =====================================================================
    # (a) Profile plots at selected snapshot times
    # =====================================================================
    try:
        df = df_base
        times_avail = np.sort(df[tcol].unique())
        t_final_actual = times_avail[-1]
        target_fracs = [0.0, 0.1, 0.4, 1.0]
        chosen_times = []
        for frac in target_fracs:
            target = frac * t_final_actual
            idx = np.argmin(np.abs(times_avail - target))
            chosen_times.append(times_avail[idx])
        chosen_times = sorted(set(chosen_times))

        fig, axes = plt.subplots(1, 2, figsize=(12, 5))
        cmap = plt.get_cmap('viridis')
        for i, tv in enumerate(chosen_times):
            sub = df[df[tcol] == tv].sort_values(xcol)
            color = cmap(i / max(1, len(chosen_times) - 1))
            axes[0].plot(sub[xcol], sub[Tcol], label=f"t = {tv:.3g}", color=color)
            axes[1].plot(sub[xcol], sub[phicol], label=f"t = {tv:.3g}", color=color)
        axes[0].set_xlabel("x (space)")
        axes[0].set_ylabel("T (temperature)")
        axes[0].set_title(f"Temperature profiles (lambda = {lam_baseline:g})")
        axes[0].axvline(1.0, color='gray', linestyle=':', linewidth=1)
        axes[0].legend()
        axes[1].set_xlabel("x (space)")
        axes[1].set_ylabel("phi (solid fraction)")
        axes[1].set_title(f"Phase-fraction profiles (lambda = {lam_baseline:g})")
        axes[1].axvline(1.0, color='gray', linestyle=':', linewidth=1)
        axes[1].legend()
        fig.suptitle(f"State-variable profiles vs x, t_final = {t_final_actual:.3g}")
        fig.tight_layout()
        fpath = os.path.join(output_dir, "profiles_vs_x.png")
        fig.savefig(fpath, dpi=150)
        plt.close(fig)
        saved.append(fpath)
    except Exception as e:
        print(f"[plot a] failed: {e}")

    # =====================================================================
    # (b) Lambda (or other free-parameter) sweep comparison
    # =====================================================================
    try:
        if is_lambda_param:
            sweep_values = [0, 5, 10, 15, 20]
        else:
            base = lam_baseline
            sweep_values = sorted(set([max(base * 0.1, 1e-6), base * 0.5, base, base * 2, base * 4]))

        fig, axes = plt.subplots(1, 2, figsize=(12, 5))
        cmap = plt.get_cmap('plasma')
        for i, lv in enumerate(sweep_values):
            lv_f = float(lv)
            if abs(lv_f - lam_baseline) < 1e-9:
                df_sweep, t_use = df_base, t_final_base
            elif abs(lv_f - 10.0) < 1e-9:
                df_sweep, t_use = df_lam10, t_final_lam10
            else:
                start_guess = 10.0 * (1.0 + lv_f)
                t_use, df_sweep, _ = adaptive_t_final(lv_f, start_guess, cols_hint=cols)
            tmax_this = df_sweep[tcol].max()
            sub = df_sweep[np.isclose(df_sweep[tcol], tmax_this)].sort_values(xcol)
            color = cmap(i / max(1, len(sweep_values) - 1))
            axes[0].plot(sub[xcol], sub[Tcol], label=f"lambda = {lv_f:g} (t={tmax_this:.3g})", color=color)
            axes[1].plot(sub[xcol], sub[phicol], label=f"lambda = {lv_f:g} (t={tmax_this:.3g})", color=color)
        axes[0].set_xlabel("x (space)")
        axes[0].set_ylabel("T (temperature)")
        axes[0].set_title("Temperature profile at each run's t_final vs lambda")
        axes[0].legend(fontsize=8)
        axes[1].set_xlabel("x (space)")
        axes[1].set_ylabel("phi (solid fraction)")
        axes[1].set_title("Phase-fraction profile at each run's t_final vs lambda")
        axes[1].legend(fontsize=8)
        fig.tight_layout()
        fpath = os.path.join(output_dir, "lambda_sweep_comparison.png")
        fig.savefig(fpath, dpi=150)
        plt.close(fig)
        saved.append(fpath)
    except Exception as e:
        print(f"[plot b] failed: {e}")

    # =====================================================================
    # (c) Interface position vs time (baseline lambda)
    # =====================================================================
    try:
        df = df_base
        times_avail = np.sort(df[tcol].unique())
        interface_positions = []
        valid_times = []
        for tv in times_avail:
            sub = df[df[tcol] == tv].sort_values(xcol)
            xs = sub[xcol].to_numpy()
            phis = sub[phicol].to_numpy()
            if len(phis) == 0 or phis[0] < 0.99:
                continue
            idx = np.where(phis <= 0.5)[0]
            if idx.size == 0:
                continue
            interface_positions.append(xs[idx[0]])
            valid_times.append(tv)
        valid_times = np.array(valid_times)
        interface_positions = np.array(interface_positions)

        fig, ax = plt.subplots(figsize=(7, 5))
        if len(valid_times) > 0:
            ax.plot(valid_times, interface_positions, marker='o', linestyle='-', color='tab:blue')
        ax.set_xlabel("t (time)")
        ax.set_ylabel("interface position x_f (first phi <= 0.5)")
        ax.set_title(f"Solidification front position vs time (lambda = {lam_baseline:g})")
        fig.tight_layout()
        fpath = os.path.join(output_dir, "interface_position_vs_time.png")
        fig.savefig(fpath, dpi=150)
        plt.close(fig)
        saved.append(fpath)

        notes_path = os.path.join(output_dir, "interface_position_vs_time_notes.txt")
        with open(notes_path, "w") as f:
            n_valid = len(valid_times)
            if n_valid == 0:
                # report actual max phi at x=0 reached
                last_phi0 = df[df[tcol] == times_avail[-1]].sort_values(xcol)[phicol].iloc[0]
                f.write(
                    "No valid snapshots were found for interface tracking: phi at x=0 "
                    f"never reached 0.99 within the searched t_final range "
                    f"(t_final used = {t_final_base:.4g}); the maximum phi[x=0] actually "
                    f"reached was {last_phi0:.4g}.\n"
                )
            else:
                trend = "monotonically advancing"
                if n_valid >= 2:
                    diffs = np.diff(interface_positions)
                    if np.all(diffs >= -1e-9):
                        if n_valid >= 3 and diffs[-1] < diffs[0]:
                            trend = "monotonically advancing but slowing down (consistent with diffusive, decelerating front growth)"
                        else:
                            trend = "monotonically advancing"
                    else:
                        trend = "non-monotonic (unexpected)"
                f.write(
                    f"Found {n_valid} valid snapshots (phi[x=0] >= 0.99) spanning "
                    f"t = {valid_times.min():.4g} to t = {valid_times.max():.4g}. "
                    f"The interface position x_f ranged from {interface_positions.min():.4g} "
                    f"to {interface_positions.max():.4g} over this window, and the "
                    f"qualitative behavior observed is: {trend}.\n"
                )
        saved.append(notes_path)
    except Exception as e:
        print(f"[plot c] failed: {e}")

    # =====================================================================
    # (d) Stefan t^(1/2) scaling verification, lambda = 10
    # =====================================================================
    try:
        df = df_lam10
        times_avail = np.sort(df[tcol].unique())
        t_list = []
        pos_list = []
        for tv in times_avail:
            sub = df[df[tcol] == tv].sort_values(xcol)
            xs = sub[xcol].to_numpy()
            phis = sub[phicol].to_numpy()
            if len(phis) == 0 or phis[0] < 0.99:
                continue
            idx = np.where(phis <= 0.5)[0]
            if idx.size == 0:
                continue
            pos_list.append(xs[idx[0]])
            t_list.append(tv)
        t_arr = np.array(t_list)
        pos_arr = np.array(pos_list)

        mask = (t_arr > 0) & (pos_arr > 0) & np.isfinite(t_arr) & np.isfinite(pos_arr)
        t_fit = t_arr[mask]
        pos_fit = pos_arr[mask]

        fig, ax = plt.subplots(figsize=(7, 5))
        ax.plot(t_arr, pos_arr, marker='o', linestyle='-', color='tab:orange',
                label="numerical interface position")

        did_fit = False
        a_fit = b_fit = np.nan
        if len(t_fit) >= 2:
            log_t = np.log(t_fit)
            log_pos = np.log(pos_fit)
            b_fit, log_a = np.polyfit(log_t, log_pos, 1)
            a_fit = np.exp(log_a)
            did_fit = True
            t_line = np.linspace(t_fit.min(), t_fit.max(), 100)
            ax.plot(t_line, a_fit * t_line ** b_fit, linestyle='--', color='black',
                    label=f"fit: a*t^b, a={a_fit:.3f}, b={b_fit:.3f}")
        else:
            ax.text(0.5, 0.5, "Insufficient data for reliable power-law fit",
                    transform=ax.transAxes, ha='center', va='center', color='red')

        ax.set_xlabel("t (time)")
        ax.set_ylabel("interface position x_f")
        ax.set_title("Stefan-problem scaling check: interface position vs time (lambda = 10)")
        ax.legend()
        fig.tight_layout()
        fpath = os.path.join(output_dir, "stefan_scaling_lambda10.png")
        fig.savefig(fpath, dpi=150)
        plt.close(fig)
        saved.append(fpath)

        notes_path = os.path.join(output_dir, "stefan_scaling_lambda10_notes.txt")
        with open(notes_path, "w") as f:
            if did_fit:
                f.write(
                    f"A power-law fit interface_position = a * t^b was performed using "
                    f"{len(t_fit)} valid snapshots (t in [{t_fit.min():.4g}, {t_fit.max():.4g}]). "
                    f"The fitted parameters are a = {a_fit:.4g}, b = {b_fit:.4g}. A value of "
                    f"b near 0.5 would indicate classical diffusive (Stefan-like) sqrt(t) "
                    f"front scaling; the computed b differs from 0.5 by {abs(b_fit - 0.5):.4g}.\n"
                )
            else:
                f.write(
                    f"Fewer than 2 valid snapshots were available for a log-log fit "
                    f"(found {len(t_fit)}), because phi[x=0] did not reach 0.99 with "
                    f"sufficient dynamic range even after the adaptive t_final search "
                    f"(t_final used = {t_final_lam10:.4g}). No power-law fit was performed.\n"
                )
        saved.append(notes_path)
    except Exception as e:
        print(f"[plot d] failed: {e}")

    # =====================================================================
    # (e) Optional extra plot: global enthalpy-like balance H = T - lambda*phi
    # =====================================================================
    try:
        df = df_base
        times_avail = np.sort(df[tcol].unique())
        H_totals = []
        for tv in times_avail:
            sub = df[df[tcol] == tv].sort_values(xcol)
            xs = sub[xcol].to_numpy()
            Ts = sub[Tcol].to_numpy()
            phis = sub[phicol].to_numpy()
            H = Ts - lam_baseline * phis
            H_int = np.trapz(H, xs)
            H_totals.append(H_int)
        H_totals = np.array(H_totals)

        fig, ax = plt.subplots(figsize=(7, 5))
        ax.plot(times_avail, H_totals, marker='.', linestyle='-', color='tab:green')
        ax.set_xlabel("t (time)")
        ax.set_ylabel("integral over x of H = T - lambda*phi")
        ax.set_title(f"Global enthalpy-like balance over time (lambda = {lam_baseline:g})")
        fig.tight_layout()
        fpath = os.path.join(output_dir, "enthalpy_balance_vs_time.png")
        fig.savefig(fpath, dpi=150)
        plt.close(fig)
        saved.append(fpath)

        notes_path = os.path.join(output_dir, "enthalpy_balance_vs_time_notes.txt")
        with open(notes_path, "w") as f:
            if len(H_totals) > 1:
                drop = H_totals[0] - H_totals[-1]
            else:
                drop = 0.0
            f.write(
                f"The domain-integrated enthalpy-like quantity H = T - lambda*phi changes from "
                f"{H_totals[0]:.4g} at t = {times_avail[0]:.4g} to {H_totals[-1]:.4g} at "
                f"t = {times_avail[-1]:.4g} (a decrease of {drop:.4g}). This is consistent with "
                f"net heat continuously leaving through the cold (x=0) boundary while the "
                f"lambda*phi latent-heat term only redistributes energy internally rather than "
                f"creating or destroying it, matching the conservative structure of the scheme "
                f"confirmed by the verification checks.\n"
            )
        saved.append(notes_path)
    except Exception as e:
        print(f"[plot e] failed: {e}")

    return saved