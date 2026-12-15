# CosmoBolognaLib C++ drivers

Small C++ programs built against CosmoBolognaLib (CBL). Compile them with the CBL headers and libraries on your include and library paths.

| File | What it does |
|---|---|
| `run_aletheia_bitvf.cpp` | Runs BitVF on one Aletheia tracer catalogue: `./run_aletheia_bitvf <input_catalog> <output_prefix>` |
| `run_aletheia_recon.cpp` | Runs BitVF on a range of realisations: `./run_aletheia_recon <input_prefix> <output_prefix> <start_idx> <end_idx>` |
| `aletheia_bitvf.ini` | Example BitVF parameter file (10% DM subsample, Nrec 50, threshold 1e-3) |
| `first_cosmo.cpp` | Writes the linear growth history to `growth_history.txt` (plotted by `plot_growth.py` at the repository root) |

Paths inside these files are relative to the directory you run the binary from.
