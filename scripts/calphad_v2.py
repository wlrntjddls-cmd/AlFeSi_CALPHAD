"""
Al-Fe-Si Ternary Alloy — CALPHAD Equilibrium Calculation v2
=============================================================
Uses pycalphad with corrected database.

For the Al-rich corner (Al > 95 wt%), the stable phases are:
  - LIQUID (above liquidus)
  - FCC_A1 (primary Al, dominant)
  - AL13FE4 (theta, Al3Fe intermetallic)
  - DIAMOND_A4 (Si)
  - AL8FE2SI (alpha-AlFeSi, hexagonal, Chinese-script)
  - AL3FESI (beta-AlFeSi, Al4.5FeSi, needle)

Databases:
  - mc_al_v2.037.tdb (Povoden-Karadeniz, TU Wien, 2025) — MatCalc format
  - COST 507 parameters used for pycalphad-compatible TDB
"""

import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import warnings
warnings.filterwarnings('ignore')

from pycalphad import Database, equilibrium, variables as v

BASE = os.path.dirname(os.path.abspath(__file__))
DB_PATH = os.path.join(BASE, '..', 'database', 'AlFeSi.tdb')
FIG_DIR = os.path.join(BASE, '..', 'results')
os.makedirs(FIG_DIR, exist_ok=True)


def wt_to_mol(wt_Al, wt_Fe, wt_Si):
    M_Al, M_Fe, M_Si = 26.982, 55.845, 28.086
    n_Al = wt_Al / M_Al
    n_Fe = wt_Fe / M_Fe
    n_Si = wt_Si / M_Si
    n_tot = n_Al + n_Fe + n_Si
    return n_Al / n_tot, n_Fe / n_tot, n_Si / n_tot


def run_equilibrium_scan(db, wt_Fe, wt_Si, T_start_C, T_end_C, T_step_C):
    """Run equilibrium at each temperature, return results list."""
    wt_Al = 100.0 - wt_Fe - wt_Si
    x_Al, x_Fe, x_Si = wt_to_mol(wt_Al, wt_Fe, wt_Si)

    comps = ['AL', 'FE', 'SI', 'VA']
    phases = list(db.phases.keys())

    temperatures_C = np.arange(T_start_C, T_end_C - 0.5, -T_step_C)
    results = []

    for T_C in temperatures_C:
        T_K = T_C + 273.15
        try:
            eq = equilibrium(db, comps, phases,
                           {v.X('FE'): x_Fe, v.X('SI'): x_Si,
                            v.T: T_K, v.P: 101325, v.N: 1})

            Phase_arr = eq.Phase.values.squeeze()
            NP_arr = eq.NP.values.squeeze()

            stable = {}
            if Phase_arr.ndim == 0:
                ph = str(Phase_arr).strip()
                if ph and ph not in ('', 'nan'):
                    np_val = float(NP_arr) if np.isscalar(NP_arr) or NP_arr.ndim == 0 else float(NP_arr.flat[0])
                    if np_val > 1e-6:
                        stable[ph] = np_val
            else:
                for i in range(len(Phase_arr)):
                    ph = str(Phase_arr[i]).strip()
                    if ph and ph not in ('', 'nan'):
                        np_val = float(NP_arr[i]) if i < len(NP_arr) else 0
                        if np_val > 1e-6:
                            stable[ph] = np_val

            dominant = max(stable, key=stable.get) if stable else 'N/A'
            results.append({'T_C': T_C, 'phases': stable, 'dominant': dominant})

        except Exception as e:
            results.append({'T_C': T_C, 'phases': {}, 'dominant': 'ERR'})

    return results


def print_results_table(results, title=""):
    """Print results in a formatted table."""
    print(f"\n  {'T(C)':>6s} | {'Stable Phases (fraction)':50s} | {'Dominant':15s}")
    print(f"  {'-'*6} | {'-'*50} | {'-'*15}")
    for r in results:
        if r['phases']:
            ps = ', '.join([f"{k}({v_:.4f})" for k, v_ in
                           sorted(r['phases'].items(), key=lambda x: -x[1])])
        else:
            ps = 'No data'
        print(f"  {r['T_C']:6.0f} | {ps:50s} | {r['dominant']:15s}")


def plot_pycalphad_results(results, save_path, title=""):
    """Plot phase fractions from pycalphad results."""
    # Collect all phase names
    all_phases = set()
    for r in results:
        all_phases.update(r['phases'].keys())

    if not all_phases:
        print("  No phase data to plot")
        return

    T_arr = np.array([r['T_C'] for r in results])
    phase_data = {}
    for ph in all_phases:
        phase_data[ph] = np.array([r['phases'].get(ph, 0) for r in results])

    colors = {'LIQUID': 'red', 'FCC_A1': 'blue', 'BCC_A2': 'gray',
              'DIAMOND_A4': 'orange', 'AL13FE4': 'green', 'AL5FE2': 'olive',
              'AL2FE': 'brown', 'AL8FE2SI': 'purple', 'AL9FE2SI2': 'cyan',
              'AL3FESI': 'magenta'}

    fig, ax = plt.subplots(figsize=(12, 7))
    bottom = np.zeros_like(T_arr)

    for ph in sorted(all_phases, key=lambda x: -np.max(phase_data[x])):
        color = colors.get(ph, 'gray')
        ax.fill_between(T_arr, bottom, bottom + phase_data[ph],
                        alpha=0.4, color=color, label=ph)
        ax.plot(T_arr, bottom + phase_data[ph], color=color, linewidth=1)
        bottom += phase_data[ph]

    ax.set_xlabel('Temperature (C)', fontsize=13)
    ax.set_ylabel('Phase Fraction (mole)', fontsize=13)
    ax.set_title(title or 'Phase Fractions vs Temperature (pycalphad)',
                fontsize=14, fontweight='bold')
    ax.legend(fontsize=10)
    ax.set_xlim(max(T_arr), min(T_arr))
    ax.set_ylim(0, 1.05)
    ax.grid(True, alpha=0.3)

    plt.tight_layout()
    fig.savefig(save_path, dpi=200, bbox_inches='tight', facecolor='white')
    print(f"  Saved: {save_path}")
    plt.close(fig)


def run_fe_scan(db, T_C, wt_Si, Fe_range):
    """Scan Fe content at fixed T and Si."""
    results = []
    comps = ['AL', 'FE', 'SI', 'VA']
    phases = list(db.phases.keys())
    T_K = T_C + 273.15

    for wt_Fe in Fe_range:
        wt_Al = 100.0 - wt_Fe - wt_Si
        x_Al, x_Fe, x_Si = wt_to_mol(wt_Al, wt_Fe, wt_Si)

        try:
            eq = equilibrium(db, comps, phases,
                           {v.X('FE'): x_Fe, v.X('SI'): x_Si,
                            v.T: T_K, v.P: 101325, v.N: 1})

            Phase_arr = eq.Phase.values.squeeze()
            NP_arr = eq.NP.values.squeeze()

            stable = {}
            if Phase_arr.ndim == 0:
                ph = str(Phase_arr).strip()
                if ph and ph not in ('', 'nan'):
                    np_val = float(NP_arr) if np.isscalar(NP_arr) or NP_arr.ndim == 0 else float(NP_arr.flat[0])
                    if np_val > 1e-6:
                        stable[ph] = np_val
            else:
                for i in range(len(Phase_arr)):
                    ph = str(Phase_arr[i]).strip()
                    if ph and ph not in ('', 'nan'):
                        np_val = float(NP_arr[i]) if i < len(NP_arr) else 0
                        if np_val > 1e-6:
                            stable[ph] = np_val

            dominant = max(stable, key=stable.get) if stable else 'N/A'
            results.append({'Fe_wt': wt_Fe, 'phases': stable, 'dominant': dominant})

        except:
            results.append({'Fe_wt': wt_Fe, 'phases': {}, 'dominant': 'ERR'})

    return results


# ══════════════════════════════════════════════════════════════════
# MAIN
# ══════════════════════════════════════════════════════════════════

if __name__ == '__main__':
    print("=" * 70)
    print("  Al-Fe-Si CALPHAD CALCULATION v2")
    print("=" * 70)

    db = Database(DB_PATH)
    print(f"  Database: {DB_PATH}")
    print(f"  Phases: {sorted(db.phases.keys())}")

    # ── Task 1: Al-1Fe-1Si, cooling 1000->400C, 5C steps ──
    print("\n" + "=" * 70)
    print("  TASK 1: Phase fractions vs Temperature")
    print("  Composition: Al-1Fe-1Si (wt%)")
    print("  Temperature: 1000C -> 400C, 5C steps")
    print("=" * 70)

    results_T = run_equilibrium_scan(db, wt_Fe=1.0, wt_Si=1.0,
                                      T_start_C=1000, T_end_C=400, T_step_C=5)
    print_results_table(results_T)
    plot_pycalphad_results(results_T,
                           os.path.join(FIG_DIR, 'pycalphad_phase_vs_T.png'),
                           'Al-1Fe-1Si (wt%): Phase Fractions vs Temperature\n(pycalphad equilibrium)')

    # ── Task 2: Fe scan at 500C, Si=1wt% ──
    print("\n" + "=" * 70)
    print("  TASK 2: Phases vs Fe content at T=500C, Si=1wt%")
    print("=" * 70)

    Fe_range = np.arange(0.2, 5.1, 0.2)
    results_Fe = run_fe_scan(db, T_C=500, wt_Si=1.0, Fe_range=Fe_range)

    print(f"\n  {'Fe wt%':>7s} | {'Stable Phases':50s} | {'Dominant':15s}")
    print(f"  {'-'*7} | {'-'*50} | {'-'*15}")
    for r in results_Fe:
        if r['phases']:
            ps = ', '.join([f"{k}({v_:.4f})" for k, v_ in
                           sorted(r['phases'].items(), key=lambda x: -x[1])])
        else:
            ps = 'No data'
        print(f"  {r['Fe_wt']:7.1f} | {ps:50s} | {r['dominant']:15s}")

    # Plot Fe scan
    all_phases_fe = set()
    for r in results_Fe:
        all_phases_fe.update(r['phases'].keys())

    if all_phases_fe:
        fig, ax = plt.subplots(figsize=(12, 6))
        colors = {'LIQUID': 'red', 'FCC_A1': 'blue', 'BCC_A2': 'gray',
                  'DIAMOND_A4': 'orange', 'AL13FE4': 'green',
                  'AL8FE2SI': 'purple', 'AL9FE2SI2': 'cyan',
                  'AL3FESI': 'magenta', 'AL5FE2': 'olive', 'AL2FE': 'brown'}

        Fe_arr = np.array([r['Fe_wt'] for r in results_Fe])
        for ph in sorted(all_phases_fe):
            y = np.array([r['phases'].get(ph, 0) for r in results_Fe])
            if np.max(y) > 0.001:
                ax.plot(Fe_arr, y, '-o', linewidth=2, markersize=3,
                       color=colors.get(ph, 'gray'), label=ph)

        ax.set_xlabel('Fe (wt%)', fontsize=13)
        ax.set_ylabel('Phase Fraction (mole)', fontsize=13)
        ax.set_title('Stable Phases vs Fe Content (T=500C, Si=1wt% fixed)\npycalphad equilibrium',
                    fontsize=14, fontweight='bold')
        ax.legend(fontsize=10)
        ax.grid(True, alpha=0.3)
        plt.tight_layout()
        path = os.path.join(FIG_DIR, 'pycalphad_phase_vs_Fe.png')
        fig.savefig(path, dpi=200, bbox_inches='tight', facecolor='white')
        print(f"  Saved: {path}")
        plt.close(fig)

    # ── Task 3: Fe scan at multiple temperatures ──
    print("\n" + "=" * 70)
    print("  TASK 3: Phase map (Fe vs T), Si=1wt%")
    print("=" * 70)

    T_scan = [700, 650, 600, 577, 550, 500, 450]
    Fe_scan = np.arange(0.5, 5.1, 0.5)

    print(f"\n  {'T(C)':>6s} | {'Fe wt%':>7s} | {'Dominant Phase':15s} | {'All Phases':40s}")
    print(f"  {'-'*6} | {'-'*7} | {'-'*15} | {'-'*40}")

    for T_C in T_scan:
        res = run_fe_scan(db, T_C=T_C, wt_Si=1.0, Fe_range=Fe_scan)
        for r in res:
            if r['phases']:
                ps = '+'.join(sorted(r['phases'].keys()))
            else:
                ps = 'N/A'
            print(f"  {T_C:6.0f} | {r['Fe_wt']:7.1f} | {r['dominant']:15s} | {ps:40s}")

    print("\n  All calculations done!")
