# Where to pick up

Last updated: 2026-11-09

## State right now

Working and tested:
- circular map with fluid zoom and pan (60 fps)
- fixed-size labels
- drag-to-select on the ring
- enzymes, ORFs, primers with Tm, digest and gel
- **editing** with annotations kept in sync, undo/redo, GenBank and FASTA export

Tests:
- `cargo test -p ori-core`: 35 pass
- `cargo test -p ori-app --no-default-features`: 4 pass
- The browser tests in `tools/e2e/` all pass with no console errors.

**Nothing is committed yet.** The repo has no commits; every file is untracked. Commit before starting the next feature.

## Next steps (in order)

1. **Base-level view.** When zoomed in, or in a panel under the map, show the A/C/G/T letters with both strands, a translation and position numbers, and let the user click or shift-click to select exact bases. Editing works today but needs precise selection.
   - Hook it up through the existing `Sel::Region` and `ori.selection`. The edit box in `details.rs` already works on any region.
2. **Gibson / Golden Gate assembly.** Pick a vector (opened at a site or region) and one or more inserts. Ori designs the primers with overlaps (Gibson) or BsaI/BsmBI overhangs (Golden Gate) and produces the assembled plasmid with features carried over.
   - Reuse `primer::design_pcr`, `Plasmid::replace` and `enzymes::find_sites`.
3. **SnapGene `.dna` import.** Many labs only have `.dna` files.
4. **Linear map** for linear sequences. Today everything is drawn as a circle.
5. **Auto-annotation** (finding AmpR, ori, lacZα and similar in unannotated files) is **on hold**. Don't restart the old approach.
   - The downloaded files in `tools/refs/` are unused.

Smaller loose ends:
- After a Delete, nothing is selected. It might be nicer to leave a cursor at the deletion point.
- The undo history stores whole plasmid copies. That's fine for plasmids, but would get heavy for 100 kb+ sequences.
- The notice bar under the map stays until dismissed.

## Running it

```sh
cd ori-app
dx serve --platform web --port 8080      # http://localhost:8080/?sample=pbr322
```

The dx CLI 0.7.10 needs rustc ≥ 1.88 (`rustup update stable`).

To run the browser tests, start dx serve first, then:

```sh
cd tools/e2e
uv run --no-project --with playwright python drive3.py <screenshot-dir>
```

| script | covers |
|---|---|
| `drive.py` | zoom and pan frame timing |
| `drive2.py` | fixed-size labels, drag-select |
| `drive3.py` | edit, undo/redo, annotate, save/reopen |

The tests use the installed Edge (`channel="msedge"`), so no browser download is needed.

## How the code is laid out

- **`ori-core`**: all the biology. It has no UI.
  - `plasmid.rs`: model and loaders
  - `edit.rs`: `replace`, `insert`, `delete` with feature remapping and an `EditReport`
  - `genbank.rs`: export
  - also `enzymes`, `orf`, `primer`, `digest`, `dna`
  - Coordinates are 0-based half-open. A region through the origin on a circular plasmid has `end <= start`.
- **`ori-app`**: the Dioxus web UI.
  - `main.rs`: the `Ori` context. Signals hold state, and memos compute sites, ORFs and primer hits.
    - `ori.edit()` and `ori.annotate()` are the only ways the plasmid changes. Each pushes an undo step.
    - `doc` is bumped only on load. It keys the map, so edits keep the zoom.
  - `map.rs`: the SVG map. Geometry is memoized and ignores hover, selection and zoom.
    - Highlighting is generated CSS on `data-key`.
    - Zoom is a CSS transform. `--inv` keeps labels a constant size.
  - `details.rs`: the selection card and `EditBox`.
  - `panels.rs`: the Features, Enzymes, Primers and Digest tabs.
  - `gel.rs`: the gel image.

## Gotchas

- In this Windows setup, bash heredocs that contain quotes or `\n` break. Write scripts to a file and run them instead.
- gb-io keeps line breaks inside multi-line qualifiers. `clean_qualifier` in `plasmid.rs` normalises them. Without that, GenBank export doesn't re-import.
- pBR322 has both a gene and a CDS named `tet`. Anything that lists features by label should de-duplicate.
