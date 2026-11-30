Code for the simulation studies in Section 3 of the manuscript *Event-Driven Design of Active-Controlled HIV Prevention Trials With a Counterfactual Placebo*, and R functions to design and analyze such a trial.

- `accf_methods.R`: functions implementing the designed method. 
  - `accf_design()` gives the required number of events and the enrollment size, from the closed-form formula under constant hazards or the general formula when the active-control hazard varies over time. 
  - `accf_test()` gives the test statistic (T_C or T_TV) and the decision. 
  - `accf_optimal_pA()` gives the randomization ratio that minimizes the required number of events under constant hazards.
- `accf_example.R`: one trial designed and analyzed, illustrates usage of functions in `accf_methods.R`.
- `accf_simulation.R`: scenario settings, trial simulation and the simulation driver. 
- `ACCF_simulations.Rmd`: reproduces the tables and figures of Sections 3.1 to 3.5, in the order of the manuscript. `ACCF_simulations.html` is the knitted report.
- `results/`: saved results, 50,000 replicates per design. `figures/`: the three simulation figures as PNG files at 300 dpi and as TIFF files at 800 dpi (the format the journal asks for).
- To reproduce: knit `ACCF_simulations.Rmd` from this folder. With `rerun <- FALSE` (the default) it uses the saved results and takes under a minute. With `rerun <- TRUE` it runs the simulations again: about 1 hour on one core with 50,000 replicates (Section 3.4 about 28 minutes, Sections 3.3 and 3.5 about 12 minutes each, Sections 3.1 and 3.2 about 2 minutes each). 
  - Setting `n_rep <- 1000` gives a quick check in about 2 minutes. Results are saved separately for each number of replicates, so this does not overwrite the saved results.
