# Reproducible frame selection from an observed window

Select one set of indices per source, parent and history window. Apply those indices to every species and spatial observable belonging to that trajectory. The half-open window uses zero-based row indices. Timestep IDs may have unequal spacing. Frames in the window must have strictly increasing integer IDs.

```python
from pilotsio.sampling import select_frames

selection = select_frames(
    observed_steps, start=128, stop=256, budget=16,
    strategy="spaced", parent_id=parent_id, source_sha256=verified_digest,
)
profiles = species_counts[selection["frame_indices"]]
```

`recent` takes the latest requested number of frames. `spaced` includes the two endpoints and places interior frames at even index intervals, rounding to the nearest integer with ties to even. Both policies select the final observation when the budget is one. The full-window budget selects the identical frames in both policies. A budget counts frames accessed as labels. Runtime and trajectory-generation cost require their own measurements.

The caller verifies the digest of the immutable source bytes. When that source contains multiple trajectories, give each a unique parent or series identity. The receipt includes the source hash, parent ID, absolute frame indices, timestep IDs, policy, budget, window bounds and selection hash. The hashed UTF-8 payload is the JSON object with keys `frame_indices`, `parent_id`, `source_sha256` and `step_ids`, sorted lexicographically, using separators `,` and `:` with Unicode characters unescaped and no trailing newline. Equal selections on the same parent and source have the same hash. Keep the entire receipt to record the acquisition policy.

The command line reads a JSON array of timestep IDs and writes a JSON receipt to stdout.

```bash
python -m pilotsio.sampling steps.json --start 128 --stop 256 --budget 16 \
    --strategy spaced --parent-id liquid-run7 --source-sha256 "$source_digest"
python -m unittest discover -s tests -p test_sampling.py
```
