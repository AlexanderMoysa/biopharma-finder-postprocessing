# Performance controls (v0.4.24)

The app executes the selected main analysis section, not all five sections. The Disulfide Mapping and full-page UV mapping workspaces stop the hidden main page from executing. A reopened project with a saved UV workspace rebuilds the applied selection once. The existing project widget memory retains applied filters and column selections; apply pending table edits before navigation or saving.

## Exports

Press **Prepare · Download …** to generate a file, then the displayed Download button. Exports are not generated on unrelated widget changes. A new rerun requires preparing the file again, preventing stale downloads. Unchanged data may be served from the bounded calculation cache. Batch ZIPs and project archives use their explicit preparation controls.

## SS calculation

Adding/removing bonds and changing the expected definition do not run the analytical pair calculation. Confirm the bond table, select RAW pairs and click **Run Disulfide Mapping**. Select **SS calculation workers** = 1 (default) or 2. Two spawned processes are used only for at least two uncached independent pair tasks; completed results are stored in the parent session. Preparation, UV mapping, widget handling and plotting stay in the main process. Startup and serialization overhead may make parallel execution slower on small experiments. If startup fails, unfinished pure calculations run serially. Worker settings are saved with the project; cache contents are not.

## Monitor

Enable **Performance monitor** in the sidebar. Server timings include cache lookup, serialization and calculations; browser rendering/transfer is excluded. **Clear calculation cache** drops the session-local cache. Cache uses complete argument values and returns isolated copies; results are evicted at 48 entries or 128 MiB. No persistent or cross-user cache. Reopening/replacing BF input clears transient caches.

## Other improvements

Hide the import/alignment tools and component table when not needed. The source CSV audit is shown on request. Only requested exports are serialized. The adaptive chromatogram still renders all original UV points; this release avoids downsampling to retain exact display and arbitrary zoom. Browser rendering and transport may remain a bottleneck. Use native Plotly view if preferred.
