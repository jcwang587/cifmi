# Changelog

## 0.3.0

- Rust callers should remove `CifOptions::occupancy_tolerance` and add a fallback arm when matching `Error`, `SymmetrySource` or `DiagnosticKind`. These enums are now non-exhaustive.
- In Python, sequences such as `structure.sites` and `site.species` are now tuples. Use `list(...)` for a mutable copy. The package ships type stubs, and objects compare and hash by value.
- cifmi scales overfull sites to full occupancy and reports `overfull-site`, even when the total exceeds the previous limit of 1.1.
- cifmi symmetrizes the cell within 1% in length and 1° in angle. A change beyond the precision of the reported values gives a `cell-symmetry-mismatch` diagnostic.
- Modulated crystals are read as average structures and magnetic crystals without their moments. Check `ignored-modulation` and `ignored-magnetism` in the diagnostics. Composite modulated structures remain unsupported.
- The reader uses the declared composition, site multiplicities and coordinate precision to distinguish split positions from special positions and to resolve repeated atom rows.
- Mixed oxidation states stay distinct. Equivalent charge spellings such as `Li+` and `Li1+` use the same oxidation number.
- Cartesian coordinates use the file's transformation. The reader rejects singular transformations, negative occupancies and malformed numeric values.
- Python releases the GIL during reading and writing. File errors raise the corresponding `OSError` subclass in Python, and missing files or directories yield `ENOENT` in Node.js.

## 0.2.1

- PyPI has wheels for Linux and Windows on Arm64, so pip installs cifmi there without Rust.
- Python 3.10 is no longer supported. pip on Python 3.10 keeps installing 0.2.0.
- Node.js 18 is no longer supported. On Node.js 18, `npm install cifmi` keeps installing 0.2.0.

## 0.2.0

- cifmi writes crystal structures as CIF 1.1, with `write_cif` and `write_cif_str` in Rust and Python and `writeCifFile` and `writeCifStr` in Node.js.
- `Structure::new` in Rust and `cifmi.Structure` in Python build a structure to write from its cell, operations and sites.
- Space groups are written in the International Tables' current symbols, with the e glide where a group has one, and reading takes either spelling.
- Breaking: displacements are held and written as U in Å², as `u_iso` in Rust and Python and `uIso` in Node.js in place of `b_iso` and `bIso`.
- Breaking: a structure built from its parts has the new symmetry source `SymmetrySource::Given`.
- Coordinates at thirds stay on their special positions, so the text cifmi writes reads back as the same structure.
- Sites that end on one position are read as one site and reported as `merged-sites`.
- Reading keeps an atom type's own oxidation number when the file also lists a charged type of the same element.
- On npm, the binaries are the platform packages `@cifmi/cifmi-<platform>`, and installing `cifmi` adds the one for the system.

## 0.1.0

- First release: a reader of CIF 1.1 and 2.0 files into crystal structures, for Rust, Python and Node.js.
