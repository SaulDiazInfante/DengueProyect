# Handoff, 2026-12-30

## State
- The manuscript builds with `latexmk -pdf main.tex` (14 pages, no errors or undefined references).
  `main.pdf` (30 Dec, 12:42) is up to date with the sources.
- Model code, data and saved fits are in `temperature_model/` (see its README). All 6 tests pass
  (`cd temperature_model && python3 -m pytest`). No fits are running or need rerunning.
- Committed on the local branch `revision-2026-12` (not pushed). `master` still has the manuscript from before this work
  (`8fe0b9b`).
- `tbl_estimates.tex` was reformatted by hand. Running `tables.py` overwrites it (same numbers, old layout).

## Done on 2026-12-30
- `main.tex` tidied; the content of the document did not change.
- Only case series A is reported. The series B fits are kept in `temperature_model/results/`.
- DHF has its own recovery: Y^[h] -> (alpha) -> R_H -> (alpha_h) -> R_C, in eq. 2.3, the R0 section, both tables and
  Figure 2. R_C holds everyone who has recovered, including DHF patients after R_H.

## Start here tomorrow
1. **Value of alpha_h.** Proposal: 1/alpha_h = 4 days (range 3-5), citing WHO 2009. If accepted: fill the row in
   `tableParameters.tex`, add the entry below to the `.bib`, cite it, and remove the orange box. No refit needed.
2. **Figure 2 caption** (next section): needs a yes from Saul, then it is a paste (tested in a copy: it builds).
3. **Tidy the project** (optional): move files into `sections/ tables/ figures/ archive/`, clean `setup.tex` and add a
   `.gitignore`.
4. **Series B**: which figure and which weeks (question 1 below).

### References for alpha_h
- WHO 2009, pp. 25-27 (read in the document): critical phase 24-48 h from about the end of fever, then recovery 48-72 h,
  so 3-5 days. The 4 days is our midpoint, not a WHO number. The `WHO` key in the `.bib` is the 1997 edition.
- Nuraini et al. 2007 (already in the `.bib`): severe DHF class that does not infect mosquitoes; no separate rate.
- Raza et al. 2014, doi 10.1371/journal.pone.0089868, Table 3: hospital stay 4.90 days (DHF) against 3.56 (DF).
- Gubler et al. 1979, Am J Trop Med Hyg 28:701-710 (abstract only): viremia 5-6 days in some patients; supports 1/alpha = 5.
- Against: Suaya et al. 2009, Am J Trop Med Hyg 80:846-855: illness 11.0 days hospitalized, 11.9 ambulatory.

```bibtex
@book{WHO2009,
  author    = {{World Health Organization}},
  title     = {Dengue: Guidelines for Diagnosis, Treatment, Prevention and Control},
  publisher = {World Health Organization},
  address   = {Geneva},
  year      = {2009},
  note      = {WHO/HTM/NTD/DEN/2009.1},
  isbn      = {978-92-4-154787-1}
}
```

## Figure 2 caption: `tbl_model_variables_description.tex`
A save at 14:26 on 29 Dec brought back the old Figure 2 caption and the old "redraw" note, and turned
"Hosts never infected" into "Honfected". The figure itself is the new one, so caption and figure disagree.
Reload open `.tex` files in the editor
before saving. Unless the change was intended, replace everything above `\begin{table}` with:

```latex
%!TEX root = main.tex
\begin{figure}[htb]
    \centering
    \includegraphics[width=0.8\textwidth]{disiase_flow.pdf}
    \caption{Flow diagram of the two-serotype model, \cref{eqn:vector,eqn:model_two_strains1}. Squares are
    mosquito classes and circles are host classes; red marks \ac{DHF}. Hosts in $R_H$ are still
    ill but no longer infectious. Labels are per-capita rates, except
    for the recruitment $\Lambda_M$. The infection rates $A_i$ and $B_i$ (\cref{eqn:forces}) couple the two
    populations: $A_i$ depends on the hosts, and $B_i$ on the mosquitoes, infectious with serotype $i$. Dashed
    classes are absent from the one-serotype model, where hosts with past \ac{DENV-1} infection are
    immune.}\label{fig:disiaseflow}
\end{figure}
```

and set the row for `$S$` to `Hosts never infected`.

## Questions for Saul (orange boxes in the PDF)
1. ANSWERED 2026-12-30: series A (2,332 DCF, 392 DHF) is correct; the manuscript now uses only A.
   Still open: is B (913, 173) the set of mapped cases? Saul described it as the growth phase, but its counts run
   to week 52. Also open for A: source, case definition, and whether cases are dated by onset or by notification. (`materials_and_methods.tex`)
2. What does N_H = 283,492 represent? (`tableParameters.tex`)
3. Any evidence on seroprevalence, past DENV-1 outbreaks, or the reporting rate? (`tableParameters.tex`)
   This matters most: it decides between depletion and falling transmission.
4. Map: meaning of the symbols and shading; do cases have onset dates and AGEB codes?
   (`materials_and_methods.tex`)
5. Station temperatures, ovitrap counts or fumigation dates for autumn 2010? (`materials_and_methods.tex`)
6. Should the B-PINN of geo_stego_py be kept as a second estimation method? (not in the manuscript)
7. DHF recovery (decided by Saul, 2026-12-30): DHF hosts stop transmitting at rate alpha, then pass through a
   non-infectious class R_H and recover at alpha_h into R_C. Fits stay valid; the code lumps R_H with R_C. Still open: the value of
   alpha_h and its source (proposal under "Start here tomorrow").
8. Naming: a reader may take R_C as "recovered from DCF" and R_H as "recovered from DHF". Is the current meaning intended?

## Work that does not need those answers
- Systematic search for the literature gap claimed in `introduction.tex`.
- Check the thermal coefficients (`tbl:traits`) against Caldwell et al. 2021, Table 3.
- Coauthors: agree on the new title and on withdrawing the claim that the results suggest DENV-2;
  complete the author placeholders in `frontmatter.tex`.
- Fits starred in the model-comparison table have not converged.

## After the answers
- 1 or 2: update `temperature_model/data/weekly_cases.csv` or `N_HOST` in `model.py`, then rerun `fit.py`,
  `plot.py` and `tables.py`. Numbers quoted in the text of `results.tex`, `discussion.tex` and
  `frontmatter.tex` are typed by hand and must be updated too.
- 3: replace the illustrative 3 % reporting and the prior on f.
- 4: fit the neighbourhood network model sketched in `complex_network.tex`.
