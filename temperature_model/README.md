# Temperature-forced two-strain dengue model, Hermosillo 2010

Same compartments as the manuscript and `geo_stego_py`, with host and vector incubation added.
It is fitted directly to **weekly incidence** (negative binomial) by parallel-tempered MCMC.

| File | Purpose |
|---|---|
| `model.py` | ODE, thermal traits, forcing variants, R0(t) |
| `fit.py` | `python fit.py --data repo\|r --reporting vague\|informed\|fixed` |
| `recover.py` | Simulate from known parameters, refit, check coverage |
| `dhf_fraction.py` | Test whether the DHF share is constant |
| `tables.py` | Writes `../tables/tbl_model_comparison.tex` and `../tables/tbl_estimates.tex` |
| `plot.py`, `test_model.py` | Manuscript figures; tests (`python -m pytest`) |

**Variants:** `constant`, `thermal` (published traits at outdoor temperature), `abundance`
(thermal + temperature-driven recruitment, 14-day lag), `microclimate` (traits at a damped
temperature), `gaussian` (bell curve in daily temperature), `free` (random-walk beta(t)).

**Suffixes:** none = two serotypes, 10% prior immunity, equal seeding; `_2f` = two serotypes with both
free; `_1s` = one serotype, constant DHF share. The manuscript is based on `_1s` and `_2f`.

**Fixed, not estimated:** N = 648,861, the 2010 census population (`POB1`) of the 273 AGEBs with at least
one case, summed from `casos_dengue_2010_AGEB2010.dbf`; the earlier value 283,492 appears in no repository
and its subset was never identified. Only p x N is identifiable, so the vague-reporting fits are unchanged
apart from p; the 3% fits change. The fits at N = 283,492 are kept in `results/N_283492/`. Also fixed: sigma = 1; 5-day infectious and 5.9-day latent periods; 3-day floor on mosquito lifespan.

**Data**
- `weekly_cases.csv`: `*_repo` from geo_stego_py `data/unused/*.dat`; `*_r` from the R project's CSV (`../archive/EstimationDengueHemorrhagic/`).
  They disagree (2,335 vs 916 DF cases over the full year; 2,332 vs 913 in weeks 27-52, as in the manuscript,
  where they are series A and B); Saul confirmed on
  2026-12-30 that A (`*_repo`) is the correct one. The manuscript uses only A; the fits to B are kept in `results/`.
- `hermosillo_era5_hourly_2010.csv`: ERA5 via Open-Meteo (CC BY 4.0). Reanalysis, not a station.
- Thermal responses: Table 3 of doi 10.1038/s41467-021-21496-7, checked against
  the article on 2027-01-01. The MDR exponent is misprinted there; 7.86e-05 is the value in the authors' code
  (github.com/jms5151/SEI-SEIR_Arboviruses).

**Known limits:** the free-reporting fits of `free_1s`, `microclimate_1s` and (series r) `gaussian_1s` are
bimodal and not converged. The un-suffixed two-serotype fits overshoot the peak because 10% immunity is too
restrictive; do not use them to judge temperature forcing. Only p x N is identifiable.
