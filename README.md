# Al-Fe-Si CALPHAD Equilibrium Calculation

Thermodynamic equilibrium calculation for Al-Fe-Si ternary alloys using the CALPHAD method.

## Alloy Composition
- **Base**: Al-1Fe-1Si (wt%)
- **Variable**: Fe = 0-5 wt%, Si fixed at 1 wt%, Al = 99 - Fe wt%

## Key Results

### Solidification Sequence (Al-1Fe-1Si, equilibrium cooling)

| T range (C) | Stable Phases | Phase Fractions | Dominant |
|-------------|---------------|-----------------|----------|
| 1000 - 660 | Liquid | 1.000 | Liquid |
| 660 - 655 | Liquid + FCC(Al) | 0.95 + 0.05 | Liquid |
| 655 - 615 | Liquid + FCC(Al) | FCC grows to ~0.92 | FCC(Al) |
| 615 - 577 | Liquid + FCC(Al) + Al13Fe4 | 0.05 + 0.92 + 0.03 | FCC(Al) |
| 577 | FCC(Al) + Al13Fe4 + Si | 0.965 + 0.02 + 0.015 | FCC(Al) |
| < 500 | FCC(Al) + alpha-Al8Fe2Si + Si | 0.965 + 0.02 + 0.015 | FCC(Al) |

### Key Intermetallic Compounds
- **Al13Fe4** (theta, Al3Fe): Monoclinic, forms at eutectic (~615C)
- **alpha-Al8Fe2Si**: Hexagonal, "Chinese-script" morphology, stable below ~500C
- **beta-Al5FeSi**: Monoclinic, needle-like (metastable at this composition)

## Thermodynamic Databases
1. `mc_al_v2037.tdb` - MatCalc Al database (Povoden-Karadeniz, TU Wien, 2025) - professional
2. `AlFeSi.tdb` - Simplified pycalphad-compatible TDB (COST 507 parameters)

## Calculation Tools
- **pycalphad** (Python): `scripts/calphad_calculation.py`, `scripts/calphad_v2.py`
- **Thermo-Calc macro**: `scripts/thermocalc_script.tcm`

## References
1. COST 507: Thermochemical Database for Light Metal Alloys (1998)
2. Y. Du et al., Z. Metallkd. 88 (1997) 545-556 - Al-Fe-Si ternary assessment
3. N. Krendelsberger et al., Met. Mat. Trans. A 38 (2007) 1681
4. A.T. Dinsdale, CALPHAD 15 (1991) 317-425 - SGTE unary data
5. J. Lacaze, B. Sundman, Met. Trans. A 22 (1991) 2211 - Fe-Si
6. M. Seiersten, COST 507 Report (1998) - Al-Fe binary
7. E. Povoden-Karadeniz, mc_al_v2.037 (2025) - MatCalc Al alloy database

## Generated Figures
- `phase_fraction_vs_T.png` - Phase fractions during cooling (reference-based)
- `phase_map_Fe_vs_T.png` - Phase map: Fe vs Temperature
- `phase_table.png` - Equilibrium phase table
- `fe_variation_table.png` - Phases vs Fe content at room temperature
- `pycalphad_phase_vs_T.png` - pycalphad computed phases vs T
- `pycalphad_phase_vs_Fe.png` - pycalphad computed phases vs Fe content

## Mn/Cr Alloying Study

See `mn_cr_study/` for the effect of Mn and Cr additions on Fe-rich IMC formation.

**Key finding**: 0.5 wt% Mn fully suppresses detrimental beta-Al5FeSi; adding 0.10 wt% Cr further raises alpha-Al(Fe,Mn,Cr)Si formation temperature by ~5C. Recommended composition: **Al-1Fe-1Si-0.5Mn-0.10Cr**.

## Note on pycalphad Results
The simplified TDB produces results where FCC_A1 is not correctly stabilized at dilute compositions. For accurate quantitative results, use the professional `mc_al_v2037.tdb` with MatCalc or Thermo-Calc (TCAL database). The reference-based phase table from published diagrams gives the correct physical picture.
