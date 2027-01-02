# Handoff, 2027-01-01

Last session ended with everything committed and pushed (`3adc608`), the tree clean and no jobs running.
To resume: read this file, then go to "Start here".

## State
- The manuscript builds with `latexmk -pdf main.tex` (15 pages, no errors or undefined references).
  `main.pdf` is up to date with the sources.
- Layout: `main.tex`, `setup.tex`, the `.bib` and the class are in the root; the text is in `sections/`, tables in `tables/`
  (Figure 2 is also there, in `tbl_model_variables_description.tex`), figures in `figures/`. `archive/` holds files the
  manuscript does not use.
- Model code, data and saved fits are in `temperature_model/` (see its README). All 6 tests pass
  (`cd temperature_model && python3 -m pytest`). No fits are running or need rerunning; everything in
  `results/` was produced at `N_HOST` = 648,861.
- Work is on the branch `revision-2026-12`, pushed to `origin`. `master` still has the manuscript from before this
  work (`8fe0b9b`); nothing has been merged.
- `tables/tbl_estimates.tex` was reformatted by hand. Running `tables.py` overwrites it (same numbers, old layout).

## Done on 2026-12-30
- `main.tex` tidied; the content of the document did not change.
- Only case series A is reported. The series B fits are kept in `temperature_model/results/`.
- DHF has its own recovery: Y^[h] -> (alpha) -> R_H -> (alpha_h) -> R_C, in eq. 2.3, the R0 section, both tables and
  Figure 2. R_C holds everyone who has recovered, including DHF patients after R_H.

## Done on 2026-12-31
- 1/alpha_h = 4 days (range 3-5), citing WHO 2009: parameter table, assumption list and `.bib`. No refit.
- Figure 2 caption and the `S` row restored; redraw note removed.
- N_H = 283,492 is the population of the affected census areas only (Saul); stated in the data section and parameter table.
- Files moved into folders, `setup.tex` cleaned, `.gitignore` added. The PDF is identical before and after the move.
  `paralist` looks unused but sets the list spacing: keep it.

## Done on 2027-01-01
- Thermal coefficients (`tbl:traits` and `model.py`) checked against Caldwell et al. 2021, Table 3: all 24 match. The
  development-rate exponent is misprinted there (7.86e-054); the authors' code has 7.86e-05. Their text also quotes other
  lifespan parameters (-1.24, 16.63, 31.85), but their table and code agree with ours. Orange box removed.

## Done on 2027-01-01 (second part)
- Provenance of the case data established from the nominal records in the sibling repos
  (`Two-Strains-Dengue-HMS-Model/python_code/data/reference/raw_data/casos_dengue_2010_AGEB2010.csv`, also in
  `legacyStochasticSearchDengue-HMS-2010`): 2,728 rows, all Hermosillo, all CONFIRMADO, each with onset date
  (`I_CUADRO`), onset week (`S_E__INICI`), FD/FHD, AGEB and coordinates. Rebuilding the weekly series from them
  gives 2,332 DCF and 392 DHF in weeks 27-52: series A. **Cases are dated by onset, and confirmed by NS1, IgM or
  isolation.** 418 hospitalised, 4 deaths, 25 isolates, all DENV-1. This is the data of Reyes-Castro et al. 2017
  (N=2730) and of Montoya et al. 2021.
- Series B: agrees with A up to week 28, then falls to about a third of it; it is an incomplete extract of the
  later weeks, not a different definition. The manuscript now says so. (The old R program fitted weeks 35-40,
  the growth phase.)
- Literature search for question 3 done; see "Evidence found for f and p" below.

## Done on 2027-01-01 (third part): refit at N_H = 648,861
Saul asked to refit with the 2010 census population. `N_HOST` in `model.py` is now 648,861, the sum of `POB1`
over the 273 AGEBs with at least one case, recomputed from `casos_dengue_2010_AGEB2010.dbf` (the CSV mangles
`CVEGEO`). The figure 283,492 appears in none of the five sibling repositories, and no subset of the AGEBs
reproduces it (>=8 cases gives 294,580; "Muy bajo" marginalisation gives 293,636), so it was dropped.
Every `repo` and `r` fit, both tables, the figure and the two recovery checks were rerun. The fits at the old
value are kept in `temperature_model/results/N_283492/`.

What changed:
- **Free reporting: nothing but p.** WAIC, attack rates and R_0 are the same to within Monte Carlo error, and p
  falls by exactly 283,492/648,861 = 0.437 (1.17 % -> 0.52 %). This is Proposition `prop:ident` in practice: only
  p*N_H is identified. The one exception is `free_1s`, which was already flagged as bimodal and has now settled in
  the other mode.
- **3 % reporting: the case for forcing roughly doubles.** Thermal traits go from -12.3 (4.3) to -24.7 (12.2) WAIC
  units against no forcing, the bell curve from -31.6 to -58.7, the free beta(t) from -69.6 to -96.6. The attack
  rate implied by 3 % reporting is now 0.14, not 0.31, so the forced models no longer have to infect most of the
  city. The model without forcing overshoots the total sevenfold (was threefold).
- **But the shape still fails.** Thermal traits now match the total (2,223 against 2,332) while underestimating
  weeks 38-43 by a factor of two and peaking in week 45. Said so in the results and the discussion.
- Text updated by hand: `results.tex` (peak 326, p near 0.5 %, WAIC 8.7 (6.5), sevenfold overshoot, 25 (12) and
  97 (14), optimum 29.7 C, all four forecast densities), `discussion.tex` (0.5 %, one host in seven, the timing
  paragraph), `materials_and_methods.tex`, `tableParameters.tex`, the Figure 3 caption (only the unforced model
  now leaves the axis). The abstract and conclusions needed no change.
- Recovery checks rerun: coverage 18-20/20 (one serotype) and 19-20/20 (two), as before.

## Start here
Four orange boxes are left in the PDF: two in `materials_and_methods.tex` (the map symbols, and station
temperatures / ovitraps / fumigation), one in `introduction.tex` (the literature-gap claim) and one in
`tableParameters.tex` (serology for f and p). The first, second and fourth need Saul; the third is ours.

1. **Ask Saul** (nothing else is blocked on him):
   - Where did 283,492 come from? It is now replaced by 648,861, but if it was a patch population, an urban
     locality or another census product, that is worth a sentence, since N_H sets the scale of p and the attack rate.
   - Whether to replace the illustrative 3 % reporting with the ~8 % implied by the Morelos cohort below. A refit,
     about 25 minutes for `repo` and `r` at 14 workers.
   - The map symbols and shading, and any station temperatures, ovitrap counts or fumigation dates for autumn 2010.
2. **Do without him:** the systematic literature search behind the gap claim in `introduction.tex`. This is the
   last orange box that does not need an answer from Saul, and it is needed before submission.
3. Also still ours: the starred (non-converged) fits in the model-comparison table, and the coauthor items below.

### Evidence found for f and p (2027-01-01, exhaustive search)
- **No serosurvey exists for Hermosillo or Sonora.** Searched PubMed (3 queries), Consensus (100 papers), and the
  web in English and Spanish. The Reyes-Castro 2015 dissertation and the Ernst group's Hermosillo papers are about
  vectors, knowledge and spraying, not serology. Sonora state bulletins give cases, not serology.
- Nearest serology: Matamoros, Tamaulipas 2004, 78 % of adults with past infection (Brunkard et al. 2007,
  doi 10.3201/eid1310.061586); Yucatan, 73.6 % all ages (Pavia-Ruz et al. 2018, doi 10.4269/ajtmh.17-0382);
  Jalisco cohort, 19.4 % IgG at enrolment (doi 10.1371/journal.pone.0250253). The first two are long-endemic
  regions, so they bound f from above rather than estimate it.
- Reporting: Morelos prospective cohort, 21 % of symptomatic infections reported (expansion factor 4.7), 61 % of
  infections asymptomatic (Undurraga et al. 2015, doi 10.1371/journal.pntd.0003547). Together about 8 % of
  infections reported, against the 3 % we fix. Cited in the discussion.
- All four references are now in the `.bib` and cited.

### References for alpha_h
- WHO 2009, pp. 25-27 (read in the document): critical phase 24-48 h from about the end of fever, then recovery 48-72 h,
  so 3-5 days. The 4 days is our midpoint, not a WHO number. The `WHO` key in the `.bib` is the 1997 edition.
- Nuraini et al. 2007 (already in the `.bib`): severe DHF class that does not infect mosquitoes; no separate rate.
- Raza et al. 2014, doi 10.1371/journal.pone.0089868, Table 3: hospital stay 4.90 days (DHF) against 3.56 (DF).
- Gubler et al. 1979, Am J Trop Med Hyg 28:701-710 (abstract only): viremia 5-6 days in some patients; supports 1/alpha = 5.
- Against: Suaya et al. 2009, Am J Trop Med Hyg 80:846-855: illness 11.0 days hospitalized, 11.9 ambulatory.

## Questions for Saul (orange boxes in the PDF)
1. ANSWERED and closed. Series A (2,332 DCF, 392 DHF) is correct and is the only one used. Its source, case
   definition and onset dating were recovered from the nominal records (see above), and series B is an incomplete
   extract of the later weeks. No orange box left.
2. ANSWERED 2026-12-31 and 2027-01-01: N_H is the affected census areas, 2010 census, and series A does not count
   cases from outside them. Refitted at N_H = 648,861; the orange box is gone.
3. STILL OPEN, and the one that matters most: it decides between depletion and falling transmission.
   (`tableParameters.tex`) The exhaustive search below found no serosurvey for Hermosillo or Sonora, so this now
   rests on what Saul knows of unpublished state data or of the share of secondary infections among the 2010 cases.
4. Map: meaning of the symbols and shading; do cases have onset dates and AGEB codes?
   (`materials_and_methods.tex`)
5. Station temperatures, ovitrap counts or fumigation dates for autumn 2010? (`materials_and_methods.tex`)
6. Should the B-PINN of geo_stego_py be kept as a second estimation method? (not in the manuscript)
7. DHF recovery (decided by Saul, 2026-12-30): DHF hosts stop transmitting at rate alpha, then pass through a
   non-infectious class R_H and recover at alpha_h into R_C. Fits stay valid; the code lumps R_H with R_C. Value set on
   2026-12-31: 1/alpha_h = 4 days.
8. Naming: a reader may take R_C as "recovered from DCF" and R_H as "recovered from DHF". Is the current meaning intended?

## Work that does not need those answers
- Systematic search for the literature gap claimed in `introduction.tex`.
- Coauthors: agree on the new title and on withdrawing the claim that the results suggest DENV-2;
  complete the author placeholders in `frontmatter.tex`.
- Fits starred in the model-comparison table have not converged.

## After the answers
- 3: replace the illustrative 3 % reporting and the prior on f.
- 4: fit the neighbourhood network model sketched in `complex_network.tex`.
