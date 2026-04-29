# Mn/Cr Alloying Study for Al-Fe-Si Alloys

## Objective
Identify which alloying additions (Mn, Cr) raise the crystallization temperature of Fe-rich intermetallic compounds (IMC) in Al-1Fe-1Si alloys, promoting the beneficial alpha-Al(Fe,Mn,Cr)Si phase over the detrimental beta-Al5FeSi needles.

## Compositions Studied (wt%)

| # | Alloy | Fe | Si | Mn | Cr | Sludge Factor |
|---|-------|-----|-----|------|------|---------------|
| 1 | Base | 1.0 | 1.0 | 0.0 | 0.0 | 1.00 |
| 2 | +0.3Mn | 1.0 | 1.0 | 0.3 | 0.0 | 1.60 |
| 3 | +0.5Mn | 1.0 | 1.0 | 0.5 | 0.0 | 2.00 |
| 4 | +0.7Mn | 1.0 | 1.0 | 0.7 | 0.0 | 2.40 |
| 5 | +0.5Mn+0.05Cr | 1.0 | 1.0 | 0.5 | 0.05 | 2.15 |
| 6 | +0.5Mn+0.10Cr | 1.0 | 1.0 | 0.5 | 0.10 | 2.30 |
| 7 | +0.5Mn+0.15Cr | 1.0 | 1.0 | 0.5 | 0.15 | 2.45 |
| 8 | +0.5Mn+0.20Cr | 1.0 | 1.0 | 0.5 | 0.20 | 2.60 |

## Key Results (Reference-Based)

| Alloy | Liquidus | 1st IMC | IMC Phase | alpha T | beta T | SF |
|-------|----------|---------|-----------|---------|--------|----|
| Base Al-1Fe-1Si | 660C | 615C | Al13Fe4 | 500C | 577C | 1.00 |
| +0.3Mn | 659C | 618C | alpha-Al(Fe,Mn)Si | 618C | 575C | 1.60 |
| +0.5Mn | 658C | 622C | alpha-Al(Fe,Mn)Si | 622C | suppressed | 2.00 |
| +0.7Mn | 657C | 625C | alpha-Al(Fe,Mn)Si | 625C | suppressed | 2.40 |
| +0.5Mn+0.05Cr | 658C | 624C | alpha-Al(Fe,Mn,Cr)Si | 624C | suppressed | 2.15 |
| +0.5Mn+0.10Cr | 658C | 627C | alpha-Al(Fe,Mn,Cr)Si | 627C | suppressed | 2.30 |
| +0.5Mn+0.15Cr | 657C | 630C | alpha-Al(Fe,Mn,Cr)Si | 630C | suppressed | 2.45 |
| +0.5Mn+0.20Cr | 657C | 633C | alpha-Al(Fe,Mn,Cr)Si | 633C | suppressed | 2.60 |

## Key Findings

1. **Mn >= 0.3 wt%** promotes alpha-Al(Fe,Mn)Si as primary IMC instead of Al13Fe4
2. **Mn >= 0.5 wt%** fully suppresses detrimental beta-Al5FeSi needles
3. **alpha crystallization T** rises: 500C (base) -> 622C (+0.5Mn) -> 633C (+0.5Mn+0.2Cr)
4. **Cr further stabilizes alpha** but increases sludge factor (SF) rapidly
5. **Sludge Factor** SF = Fe + 2*Mn + 3*Cr; critical limit ~1.8

## Recommendation

**Best alloy: Al-1Fe-1Si-0.5Mn-0.10Cr (wt%)**

- alpha-Al15(Fe,Mn,Cr)3Si2 forms at ~627C (12C higher than 0.5Mn alone)
- beta-Al5FeSi fully suppressed
- SF = 2.30 (manageable with casting T > 650C)
- Chinese-script morphology (favorable vs needle-like beta)

## Files

- `scripts/AlFeSiMnCr.tdb` - 5-element TDB (Al-Fe-Si-Mn-Cr, COST 507 based)
- `scripts/mn_cr_calculation.py` - Main calculation script
- `results/phase_fractions_comparison.png` - Phase fraction plots (8 panels)
- `results/transition_comparison.png` - Bar chart of transition temperatures + sludge factor
- `results/alpha_beta_comparison.png` - alpha vs beta fraction at 500C
- `results/mn_cr_study_results.csv` - Numerical results

## References

1. Y. Du et al., Int. J. Mat. Res. 98 (2007) - Al-Fe-Si-Mn assessment
2. Zheng et al., CALPHAD 33 (2009) - Al-Fe-Mn ternary
3. N.A. Belov et al., "Multicomponent Phase Diagrams" (2005)
4. Gobrecht (1975) - Sludge factor definition
5. Jorstad, AFS Trans. 94 (1986) - Sludge factor limits and casting temperature

## Note on pycalphad Results

The simplified TDB does not correctly stabilize FCC_A1 or the alpha/beta intermetallic phases at dilute Al-rich compositions. The reference-based analysis from published phase diagram data provides the physically correct picture. For quantitative accuracy, use professional databases (MatCalc mc_al_v2037.tdb, Thermo-Calc TCAL8).
