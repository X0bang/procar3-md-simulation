# proCAR3 MD Simulation

Reproducible molecular-simulation workflows for proCAR3 constructs. The project
contains all-atom MD, umbrella-sampling, coarse-grained MD, single-helix
sampling, analysis scripts, and research reports.

## Layout

- `01-md_stimulation/`: all-atom oligomer simulations and stability analysis.
- `02-umbrella_sampling/`: umbrella-sampling workflow and WHAM analysis.
- `03-CG-MD/`: coarse-grained system preparation, production, and analysis.
- `04-umbrella_sampling-single-helix/`: single-helix sampling experiments.
- `05-umbrella_sampling-single-helix-v2/`: revised workflow planning.
- `Report-*`: dated summaries and figures.

Large trajectories and generated simulation outputs are retained in project
storage rather than Git. See the plans and Slurm scripts within each workflow
for execution details.
