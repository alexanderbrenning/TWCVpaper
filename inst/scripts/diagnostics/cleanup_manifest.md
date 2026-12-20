# Local cleanup and release inventory

Run only after preserving an independent backup and verifying `check_final_results.R`. These are recommendations based on the supplied source snapshots, not a live inventory of your checkout. Inspect `git status --short --untracked-files=all` and `git ls-files` before staging any changes.

| Path | Action |
|---|---|
| `sim_analysis_pre_rk_robust/` | Move outside the repository; retain privately until release is verified. |
| `sim_analysis_rk_robust/` | Compare staged RK files with authoritative `sim_analysis/`; move outside repo if identical. |
| `sim_analysis_publish_tmp/` | Investigate if present; never automatically remove interrupted publication state. |
| `sim_analysis/old_prediction_audit.csv`, `repair_status.csv` | Preserve privately with repair history; not needed by final analysis. |
| `inst/scripts/sim_02b_repair_rk.R`, `sim_02c_publish_rk.R` | Archive historical scripts outside repository. |
| root `audit_saved_validation.R`, `audit_shrinkage_coverage.R`, `plot_publication_diagnostics.R` | Remove old root copies after confirming replacement files are present. |
| `README_v5-14.md` | Remove after replacing canonical README. |
| `.Rproj.user/`, `.Rhistory`, `.RData` | Local IDE/session state; exclude from release. |
| `sim_figures/sfig2c.png` | Superseded optional figure; archive or remove if present. |
| `sim_figures/sfig4.png`, `sfig4a.png`, `sfig4b.png` | Retain only if regenerated with corrected case weights. |
| `validation_audit/shrinkage_coverage/diagnostic_issues.csv` | Keep current header-only file after successful audit. |
| `sim_simulations/`, `sim_analysis/`, `vs_results/`, `no2_results/`, `no2_analysis/` | Authoritative realized results; retain, or archive separately; never delete as cleanup. |
| `sim_aggregated/`, `vs_summary/`, `no2_summary/`, `validation_audit/` | Retain final summaries and detailed plots; archive large per-replicate RDS separately if necessary. |
| `inst/extdata/`, `inst/data_preparation/source_data/` | Essential archived inputs/provenance; do not remove. Verify data licences. |

Use `cleanup_local.R` for a dry run and optional guarded move into an external backup directory. It does not modify Git index or history. After inspecting the result, use `git add -A` selectively or stage specific changes. Do not use `git clean -fdx`.

Suggested ignore additions (merge with your existing `.gitignore`, do not replace it):

```gitignore
.Rproj.user/
.Rhistory
.RData
sim_analysis_pre_rk_robust/
sim_analysis_rk_robust/
sim_analysis_publish_tmp/
renv/library/
renv/staging/
```

Large final result directories can be ignored in Git only after preserving them in a separate checksummed archive. Ignore rules do not untrack already committed files. Do not change history just to shrink the final snapshot.

Release checks: final figure inventory; numerical summaries; final audit; package metadata and dependency review; current environment lockfile; data redistribution permissions (especially virtual-species climate input and boundary); final version-specific Zenodo DOI. Keep published historical snapshots intact.
