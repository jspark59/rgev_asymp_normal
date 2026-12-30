[README_rgev_asymp_normal.md](https://github.com/user-attachments/files/37031673/README_rgev_asymp_normal.md)
# rgev_asymp_normal

R code for the simulation study in

> Jihong Park, Yire Shin, and Jeong-Soo Park.
> *Asymptotic Properties of the Maximum Likelihood Estimator in r-Largest Generalized Extreme-Value Models.*
> Preprint: arXiv:2610.21161.

The code reproduces Figure 1 of the paper and Tables S2 and S3 of the Supplementary Material.

## Files

| File | Description |
|---|---|
| `rgev_information.R` | Fisher information of the rGEV model and asymptotic standard errors of the shape parameter and the 100-year return level |
| `rgev_simulation.R` | Generation of rGEV samples and maximum likelihood estimation |
| `run_asd.R` | Computes the asymptotic standard errors and writes `asd_table.csv` (Table S2) |
| `run_sim.R` | Runs the simulation and writes `sim_results.csv` (Table S3) |
| `fig_sim.R` | Draws Figure 1 from `sim_results.csv` |
| `asd_table.csv` | Asymptotic standard errors |
| `sim_results.csv` | Simulation results |

## How to run

Put all files in one folder and set it as the working directory. Then run

```r
source("run_asd.R")   # asymptotic standard errors
source("run_sim.R")   # simulation (takes some time)
source("fig_sim.R")   # Figure 1
```

## Simulation design

- Location 0, scale 1, shape k0 in {-0.4, -0.3, -0.2, 0, 0.2, 0.4}
- Number of order statistics r in {1, 3, 5, 7}
- Number of blocks n in {50, 200}
- 2000 replications for each setting

The sign convention is k = -gamma, so k0 < 0 corresponds to heavy tails.

## Notes

`run_sim.R` uses `parallel::mclapply` with `mc.cores = 2`.
On Windows, set `mc.cores = 1`, because `mclapply` does not support more than one core there.

Only base R and the `parallel` package (included in base R) are needed.

## Contact

Yire Shin (shinyire87@gmail.com)
