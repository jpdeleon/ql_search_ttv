# Hard rules

- Do not overload the server. Use up to 30 cores only and nice=18.
- use uv not pip
- Never overload external servers (MAST, NASA Exoplanet Archive, ExoFOP, Gaia,
  VizieR, Zenodo, ...). At most 4 concurrent requests per service, and never
  query from inside a many-worker pool: fetch first with a few threads, cache
  the results locally, then compute from the cache. Back off exponentially on
  HTTP 429 or 5xx (honour Retry-After) and give up after a few attempts.
  Prefer one bulk or TAP query over a loop of per-object requests, and never
  re-download what is already cached.

# Run outputs

- After each run, summarize the inputs processed, results, failures or missing data,
  and where to find the outputs. Remove obsolete generated products within that
  run's scope. Preserve source data, current figures, and inspection notes.

## Catalog runs

- Give each catalog run a single output directory. Put benchmark outputs from
  `ql run --ttv-search` under `benchmarks/<catalog_run>/` and discovery
  outputs under `results/<catalog_run>/`. Reuse the existing directory on a
  resume. Give comparisons that must coexist distinct run names.
- Keep the input catalog snapshot in `catalog/` or its existing `data/`
  location. Reference it from the run summary. Use `cache/` for reusable
  downloads and `runs/` for scratch work. Keep the aggregate results and
  summary at the output directory root. Group target figures, fit outputs
  and logs below it by planet or TIC, with method and sector in the path or
  filename wherever they distinguish fits.
- Write or refresh a readable summary at the run root after every completed or
  partial run. Update the existing report when one exists. Record the catalog
  and selection, date, software revision, command or key settings, and whether
  the run is complete. Report counts for planned, processed, failed, missing
  and pending targets. Identify the counting unit (planet, host or sector)
  and give each recovery or detection rate as a numerator and denominator.
  Link the aggregate table, per-target figures and failure details using
  relative paths. Compare reruns on the same targets and decision rule.
- For example, `benchmarks/agol_quicklook_post112/` keeps its per-planet
  `agol2025_quicklook.csv`, `summary.json` and `rerun_comparison.md` at the
  root and the method-specific fits and figures under `TOI-1130_c/`.
- Remove superseded generated files only within the targets and methods
  actually rerun. A one-target replay updates that target and its scoped
  summary and preserves the full-catalog totals. Keep `for_manual_vetting/`
  figure-only and limited to new TTV candidates after excluding benchmark
  targets. Keep HDF5 files with their run products.

# Running parallel jobs on the shared server

The server (`muscat-ut3`) has 2 sockets x 32 cores x 2 hyperthreads: 64 physical
cores, 128 logical CPUs, shared by many users. "Cores" above means logical CPUs.

Limiting the number of worker processes is not enough: libraries (BLAS, numba,
torch, joblib) start their own thread pools, and load counts runnable threads.
30 workers x 128 threads each has driven the load past 400. Use all four layers:

1. **Hard CPU ceiling enforced by the kernel: CPU affinity.** Pin the job to
   N logical CPUs, preferably the least busy ones, so two jobs do not stack:
   `taskset -c <cpu list> <command>` (`scripts/limits.sh` does this). Every
   process and thread of the job inherits it. Cap memory too:
   `systemd-run --user --scope -p MemoryMax=40G <command>`.
   Do **not** rely on `systemd-run -p CPUQuota=`: this server delegates only the
   `memory` and `pids` cgroup controllers to users, so a CPU quota is accepted
   and then silently ignored (the scope has no `cpu.max`).
2. **One thread per process**, set before numpy is imported:
   `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`,
   `NUMEXPR_NUM_THREADS`, `VECLIB_MAXIMUM_THREADS`, `NUMBA_NUM_THREADS` = 1, plus
   `torch.set_num_threads(1)` if torch is used. The login environment sets
   `OMP_NUM_THREADS=100`, so never rely on inherited values.
3. **Low priority:** `nice -n 18` and `ionice -c3`.
4. **Workers = ceiling.** Never start more worker processes than the CPUs the job is pinned to.

Example (`scripts/limits.sh` applies all four: least-busy CPUs, memory cap,
one thread per process, niceness 18):

```
scripts/limits.sh 30 .venv/bin/python -m ttvsurvey inject --workers 30
```

Verify after start-up:

- `ps -u $USER -o nlwp,pcpu,args` shows 1-2 threads per worker, at most ~100% CPU each.
- `taskset -cp <pid>` lists at most 30 CPUs; `uptime` load stays well below 128; stop the job at once if it does not.
- Run only one large job at a time, and watch load and free memory while it runs.
