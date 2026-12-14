## v0.3.0

### Changes

- The reader distinguishes split sites from special positions and preserves mixed oxidation states.
- The reader scales overfull sites to full occupancy and reports `overfull-site`. It corrects cell lengths within 1% and angles within 1° to match symmetry.
- Diagnostics flag averaged modulated structures and omitted magnetic moments. Composite modulated structures remain unsupported.
- Python includes type stubs and raises specific `OSError` subclasses for file errors.

### Upgrade notes

- In Rust, remove `CifOptions::occupancy_tolerance` and add a fallback arm when matching `Error`, `SymmetrySource` or `DiagnosticKind`.
- Python properties such as `structure.sites` and `site.species` now return tuples. Use `list(...)` for a mutable copy.
