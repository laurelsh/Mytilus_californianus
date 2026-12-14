# Current R figure rendering

The four R files in this directory are exact copies of the sources executed in the completed run `peerj_r_figures._fcmvdug`. The driver `render_figures.R` receives `SCRIPT_DIRECTORY DATA_ROOT OUTPUT_DIRECTORY`; `DATA_ROOT` is the root of this archive, not a second `inputs/` directory. The output directory must already exist and be empty of these figure outputs.

Use `bash reproduce_figures.sh` from the archive root to provide those paths and a fresh output directory. The current source/data folders and supplied figures remain unchanged.

`execution_source_pins.json` records the executed R source hashes. `plotting_input_pins.json` maps the 19 data tables to their canonical paths in this archive. `native_execution/cluster_package_manifest.json` is the original cluster-package manifest retained as evidence: its historical `inputs/` prefix refers to the same 19 tables now located directly under the archive root. It is not the integrity catalog for this reorganized archive; use the root `SHA256SUMS.txt` for that purpose.

The native output log contains no warnings or errors. `native_execution/COMPLETED.txt` records the completion-time reminder to visually review exports; it does not claim that a future reproduction has been visually checked. The package versions and full R session information are retained.
