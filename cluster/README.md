# SLURM job scripts

Job scripts used on the INAF/UniBo cluster (account `astro`, blade nodes).

| File | What it does |
|---|---|
| `launch_all.sh` | Writes and submits one BitVF job per DM subsample (2.5%, 5%, 10%, 20%) |
| `submit_recon_array.job` | SLURM array job that runs `run_aletheia_recon` over 50 realisations in 5 tasks |

Both expect the compiled drivers from `../cbl_drivers/` (`run_aletheia_bitvf`, `run_aletheia_recon`) in the directory you submit from, and write to `results/` and `logs/` there.
