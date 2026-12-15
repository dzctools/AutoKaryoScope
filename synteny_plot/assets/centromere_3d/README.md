# Offline 3D Coordinate Composition

## Integration Contract

The existing `synteny_plot.centromere_detail_view.render_detail(data)` returns
the complete HTML. No caller-side JavaScript registration, CDN, HTTP server,
asset-copy step, module import map, or metadata migration is required for 3D.
`centromere_3d.components()` supplies markup plus script; the vendor bundle is
base64-embedded as inert text and executed only on the first 3D tab activation.
Three.js and Lucide full license texts are also embedded in the generated HTML.
Source assets must be packaged in wheels/sdists as `assets/centromere_3d/*`.
The main agent owns `setup.py`, rebuild, wheel checks, and output manifests.

Keep the original `centromere_data/*.js` candidate shards beside the generated
page, as before. They use the existing file-compatible loader and four-candidate
cache. Opening the 3D tab requests the selected partner shard, not every shard.
No changes are made to the builder, atlas, CLI, Overview/Complex defaults,
chromosome order, display orientation, or input evidence. This implementation
does not rewrite the release HTML or metadata. QA prepares isolated copies.

## Evidence And Limits

- X is native genomic coordinate translated by each supplied window start.
  Both loci share a bp-to-world scale, retain increasing native coordinates,
  and have individually labeled native window endpoints. Relative origins,
  Y/Z layer spacing, camera position, thickness, and separation have no
  biological spatial interpretation. This is not chromosome folding or DNA.
- Candidate bars use the reported candidate interval and predictor source.
  Annotation bars use reported intervals and exact source/type labels. No
  inferred repeat class, invented bases, consensus expansion, or deduplication.
- PAF quadrilaterals retain supplied fragment endpoints, strand, source/line,
  coordinateMethod, and original comparison metadata. They are envelopes,
  including any already-reported endpoint interpolation, not basewise CIGAR,
  copy orthology, centromere function, or a measure of biological distance.
- Candidate/repeat/PAF layers are initially on. Supplementary `tracks` are off
  but individually selectable and are not deleted from the model. Original
  valid `#RRGGBB` item colors are retained; other colors use a category fallback.
  All item fields/values remain in the inspector and matching-record TSV.
  Uniform bar height is explicitly a record-span display, not a score plot.
- Unknown annotations, loading, failed shards, supplied-empty annotations,
  and unselected/unreported PAF data have distinct states. RepeatSummary alone
  is never expanded into invented intervals. No matrix cells become 3D bars.
- All duplicate records remain in the model/table/export. Overlaps occupy
  deterministic presentation sublayers capped at eight; visual occlusion and
  subpixel intervals remain possible. No biological-copy interpretation.
- Rendering is capped at 20,000 WebGL or 2,500 fallback records, with an explicit
  drawn/filtered count. Candidate and PAF records get render priority; all
  matching records remain paginated/exportable. Export is filtered, not an
  implied export of unchecked categories. Search covers track names and values.
- Rendering occurs only on changes, not an idle/autorotation loop. Hidden tabs
  stop rendering. DPR is capped at 2. Geometry/materials are disposed on rebuild;
  full scene bounds are refit after asynchronous shard expansion or resize.
  Manual rotation/zoom/pan can intentionally move parts outside the canvas;
  Reset restores the complete framing. Mobile touch and keyboard selection
  remain available. Only this 3D tab collapses its coordinate/layer controls by
  default on mobile. The complete canvas is scroll-reachable above the fixed
  inspector, verified with DOM bounds in collapsed and expanded states.
  Dense scenes need zoom or table inspection.
- WebGL2 creation failure or context loss produces selectable 2D intervals,
  a usable evidence table and TSV, explicit status, and Retry 3D. A still-lost
  context cannot be treated as successful recovery. Shard decompression still
  has the pre-existing DecompressionStream browser requirement. WebGL fallback
  does not fabricate records when a shard cannot be decoded.

## Skills Read, Not Installed

### frontend-design

Official source, read on 2026-11-26:
https://github.com/anthropics/skills/blob/main/skills/frontend-design/SKILL.md

Actual use: subject-specific scientific-tool layout; the coordinate evidence is
the primary experience; quiet existing typography, small controls, semantic
colors, no hero/cards/decoration; screenshot critique before completion; short
failure/missing states and keyboard focus. Palette: white `#ffffff`, surface
`#f7f9fa`, text `#253541`, TRF teal `#087f8c`, known-repeat rose `#c75c75`,
candidate violet `#7560a3`, supplementary green `#577c38`, reverse-PAF ochre.
The existing Arial family is deliberately retained for integration continuity.
The design plan was revised after real-data screenshots: supplementary tracks
became opt-in, track input colors were retained, and camera/label fit uses all
visible loci. No skill installation or source-provided scripts were executed.

### hyperframes-animation

Official historical source actually read (the named skill is absent on current
`main`; its raw URL returned 404):
https://github.com/heygen-com/hyperframes/blob/v0.7.0/skills/hyperframes-animation/SKILL.md

Three.js adapter actually read:
https://github.com/heygen-com/hyperframes/blob/v0.7.0/skills/hyperframes-animation/adapters/three.md

Verified tag commit: `a97f80433f25521025aba71486a74744489a72b7`.
Current primary contract checked for context:
https://github.com/heygen-com/hyperframes/blob/main/skills/hyperframes/SKILL.md

Actual use: choose Three.js for camera-driven 3D, establish deterministic layout
from evidence, render explicit state changes without a free-running animation
clock, preload local assets before drawing, and visually validate frames.
Limits: this is an interactive scientific viewer, not an HTML-to-video
composition. No HyperFrames runtime/GSAP, paused film timeline, `hf-seek`,
telemetry, installer, update script, cloud renderer, or CDN example was executed
or installed. Pixel ratio adapts to the browser (capped at 2), unlike a fixed
video render. No claim of HyperFrames lint/validate certification is made.
Prototype skill review belongs to the independent reviewer, not this change.

## Dependencies And Reproduction

Only official npm registry distributions were downloaded, with lifecycle scripts
disabled; this was not a skill installation. See `vendor-manifest.json` for exact
versions, repository/tarball URLs, npm SHA-512 integrity, individual source
SHA-256 hashes, license hashes, and the generated bundle SHA-256.

- Three.js 0.180.0, MIT: https://github.com/mrdoob/three.js/tree/r180
- OrbitControls from that same Three.js version (no mixed-version addons).
- Lucide 0.468.0, ISC with Feather MIT attribution: https://github.com/lucide-icons/lucide
- esbuild 0.25.10, MIT, build-only: https://github.com/evanw/esbuild/tree/v0.25.10
- Three.js API checked: https://threejs.org/docs/pages/OrbitControls.html

The bundle is 517,357 bytes; SHA-256:
`10be4ff2e6df98ad89253ad51be1feb84a613da63c1dca8572b0c730fb0dd1b0`.
It contributes approximately 690 KB of inert base64 plus the small view script
to each HTML. It is lazily parsed/executed, but not lazily read from disk.

Rebuild only from a previously installed official npm prefix containing the
exact pinned versions, its `package-lock.json`, and optional esbuild platform
binary. `build_vendor.cjs` itself never downloads or installs anything:

```sh
node synteny_plot/assets/centromere_3d/build_vendor.cjs /path/to/npm-prefix
```

## Focused QA

Verified runtime: `/opt/homebrew/bin/node` (24.4.1), Playwright 1.62.1 at
`/path/to/node_modules/playwright`,
`channel: 'chrome'`. `PLAYWRIGHT_PATH` overrides the package path.

From the software directory, prepare an absent temporary directory:

```sh
python3 -m unittest discover -s tests -p 'test_centromere_3d.py' -v
python3 -m unittest discover -s tests -p 'test_centromere_detail_view.py' -v
PYTHONPATH=. python3 tests/test_centromere_3d.py --prepare ../html_final /tmp/unique-3d-qa
/opt/homebrew/bin/node qa_3d.cjs /tmp/unique-3d-qa ../qa3d
```

Or test a main-generated final HTML directly while using isolated edge fixtures:

```sh
/opt/homebrew/bin/node qa_3d.cjs ../html_final ../qa3d /tmp/unique-3d-qa
```

Preparation reads source JSON and copies shards without transforming metadata.
Synthetic edge/dense fixtures are isolated QA states, never release evidence.
The harness reports missing fixture coverage as skipped, rather than silently
claiming it. Screenshots, real WebGL renderer/version, pixel counts/hashes,
provenance/interaction checks, viewport-bound checks, and failures/results are
written to the selected QA output. It blocks HTTP(S) during real-data tests.
The first verified run used Apple M4 ANGLE Metal WebGL2, not a mock or 2D canvas.
See the generated `results.json` for final measured results rather than treating
this note as a substitute for a fresh browser run.
