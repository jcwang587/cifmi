# cifmi design

cifmi reads CIF files into crystal structures and writes crystal structures
as CIF: a Rust library with Python and Node.js bindings, giving one
structure for one file, and one text for one structure, in every runtime.
This document records the evidence behind it, the requirements, the rules
it reads files and writes structures by, its data model, and how it is
validated.

Status: cifmi reads files as §6 describes, validated on 6,000 and 10,000
random COD files and on the whole archive (§2), and writes structures as §7
describes, validated by writing and reading back 50,000 random COD files and
the whole archive (§7).

## 1. Why another reader

CIF readers disagree. On 6,000 random COD files, two widely used readers
built different structures for about 10% of files. Most differences were
position offsets below 1e-4, invisible in a viewer. About 2% differed
visibly: one refused 60 files that the other accepts ("the symmetry does
not fit the listed atoms"), showed 46 that it rejects, and built a
different number of atoms for 10. Each reader settles what a file leaves
open by rules of its own, mostly unstated, so the structure depends on the
program that read it. cifmi reads every file by explicit crystallographic
rules and reports every choice the file leaves open.

## 2. Evidence

The same seeded sample of 6,000 of the 521,901 CIFs in a COD archive
(`cod-rev297631-2025.02.07.zip`) is used throughout.

Speed on the sample: cifmi natively 6.4 s, compiled to WebAssembly in
Node 8.2 s.

What the files contain:

| Feature | Files |
| --- | ---: |
| Symmetry operations listed | 5,956 |
| ... of which do not close as a group | 0 |
| Hall symbol given | 5,975 |
| Hall symbol only, no operations | 22 |
| Hermann-Mauguin symbol only | 17 |
| No symmetry at all | 5 |
| DDLm data names (`_atom_site.fract_x`) | 28 |
| `_atom_site_symmetry_multiplicity` given | 2,749 |
| Formula and Z given | 5,968 |
| Anisotropic displacement loop | 5,280 |
| A `data_` line inside a text field (an embedded reflection file) | 15 |
| More than one data block | 0 |

77 files of the sample need a rule of their own:

- 38 have a site whose occupancies add up to more than 1. In 7 the file
  lists atoms again at symmetry-equivalent positions (a listing already
  partly expanded, labels such as `Br1F*`), whose rows add up to 2, 4,
  12 or 60. 24 are over by at most 0.064, from rounding or refinement; 8 of
  these are AMCSD entries whose occupancies are padded with zeros
  (`0.91200`), so the listed digits do not tell rounding apart. 7 are over by
  0.2 to 2.2, errors in the file (an O site at occupancy 2, O and F both at 1
  on one site, a water pseudo-atom at 3.2).
- 15 embed the refinement's reflection file in a text field
  (`_iucr_refine_fcf_details`, `_shelx_fcf_file`), whose `data_` line is
  text, not a new block.
- 22 list only placeholder coordinates (`? ? ? ?`), 1 has no cell, and 1
  names its atoms with the placeholder type `M`.

Special positions: of 435,418 sites in the sample, snapping within 0.05 Å
merges images at 75. At 65 the occupancy forbids separate atoms there; their
offsets, up to 0.024 Å (median 0.0013 Å), are rounding or unconstrained
refinement. At the other 10 (occupancy 0.04 to 0.5) separate atoms are
possible. Where the file lists a site symmetry order or multiplicity, it says
which (two sites on the special position, two off it). Where the declared
formula decides, offsets up to 0.0105 Å are on the special position, and one
of 0.021 Å is an atom split around it, as SHELX writes a solvent molecule
straddling an inversion centre (`PART -1`).

Rows at symmetry-equivalent positions add their occupancies: the declared
formula agrees in 39 of 40 files where that matters. SHELX lists the
two H atoms of a CH₂ on a mirror at half occupancy each, and their sum is one
full atom at each position. Only where the sum overfills a site (2, 4, 12,
60 above) does a row repeat an atom.

By its first rules, cifmi read 5,968 of the 6,000 files and refused 32: 24
with no positions or no cell, 2 modulated structures, and 6 with errors in
them (sites at 1.2 to 2 full, a placeholder element); modulated structures
and overfull sites are read since (§12). Among the files read are the 60
with SHELX half-atom pairs, the 40 overfull by rounding or with an embedded
reflection file, and the 7 listings already expanded. Where the reading of
a file was in doubt and its declared formula × Z could decide, the formula
sided with cifmi's reading in 15 files and with no reading in 4, and 1 file
has none. cifmi reads the 6,000 files in 4.3 s from Python on one thread,
and 4,200 corrupted or truncated variants of 600 of them give errors,
never a crash.

A second, 10,000-file sample repeats the picture: cifmi read 9,943
files, and where a reading was in doubt the declared formula sided with it
20 times and against it once. That sample found SHELXL-97's
site-symmetry orders under `_atom_site_symmetry_multiplicity` (42% of the
files), one file whose Hall and Hermann-Mauguin symbols disagree, and one
naming the cubic `P 42 3 2` for an orthorhombic cell, all read right or
refused since.

The whole archive, all 521,901 files: no crash; cifmi reads 520,224,
every refusal class counted (no atom sites 1,572, no cell 46, composite
modulated structures 30, a placeholder element 12, a cell off the symmetry
of its operations by more than 1 % in a length or 1° in an angle 9, and a
name the table of settings lacks 8); 0.43% of the files carry colliding
atoms, 0.45% an overfull site, 0.14% listed multiplicities or
site-symmetry orders that differ from their orbits, 0.04% a cell that
departs from the symmetry of its operations by more than its precision.
Under the earlier rules, which refused 2,690 files, the declared formula
decided a reading in doubt among the 10,077 files refused or flagged 143
times: 115 for cifmi's reading and 28 against it, 18 of those being
formulas that count dummy atoms listed at placeholder coordinates.

Reading what the file states, and settling what it leaves open from its
other statements and then by established practice (§12), changed the
rules one at a time, each measured on the whole archive: a fingerprint of
every reading (§7) before and after, with the declared formula × Z judging
each reading that changes (an amount holds it to the larger of 0.05 and
1.5 %). cifmi reads 1,013 more files. 693 have a site whose occupancies
add up to more than 1.1, scaled to a full site: 58 hold the formula, 97
hold it but for hydrogen, 458 do not, the overfull site being an error in
the file, and 80 declare none. 265 are modulated structures, read as their
average: 168 hold the formula and 2 hold it but for hydrogen. 43 have a
cell refused before as off the symmetry of their operations: 28 hold the
formula and 7 hold it but for hydrogen. 6 were taken for magnetic
structures, which they are not; 4 name their group by a superspace symbol
(`Cmca(00\g)s00`) or with a cell choice (`C2:b1`); 1 gives Cartesian
coordinates and the transformation that makes them fractional; and 1 gives
a placeholder for a coordinate of a row it then skips. Of the files read
before and after, 283 read their cell as its mean under their operations
(153 of them reported, departing by more than their precision), and 60
read other contents: 42 nearer the formula, 8 as near, 5 farther, and 5
without a formula and Z to judge by. 4 of those 5 give a formula without
Z and read a cyanide group written `CN` as the carbon it lists, where
copernicium was read before (COD 5910081). Of the 5 farther, two formulas
hold neither reading (COD 4332353's atoms give half the platinum its
formula and Z declare; COD 9013677 lists an ammonium group's five atoms at
one point of a lead site), one is an idealized formula, and two are
formulas the check misreads.

The special-position distance was measured the same way. Taking sites up to
0.5 Å from a special position as near it, the collision distance, rather
than 0.05 Å, reads 283 files farther from the formula and 100 nearer. 277
of the 283 read fewer atoms: images 0.05 to 0.5 Å apart are read as one
atom on the special position, in 87 against the multiplicity the file
lists (COD 1000408's F1, listed with multiplicity 8, its images 0.34 Å
apart). The distance stays 0.05 Å.

What the file says of a site near a special position is checked against
what its refinement held. SHELXL files that embed their instruction file
(`_shelx_res_file`) give each atom's site occupation factor. Of the 93,483
atoms in them with a site-symmetry order above 1, 99.8% list the factor
times the order as their occupancy, the occupancy of one site on the
special position. That holds for 2,496 of the 2,502 whose images lie
0.001 to 0.05 Å apart, and for 88 of the 91 whose images lie 0.05 to
0.5 Å apart. Read on the special position, as the order says, such a site
holds what the refinement held. Read as separate images, it would hold
twice that or more. The flags are as reliable. In a sample of 20,000 files
(seed 20261209), 12,937 of the 13,012 sites with `S` among their flags and
no negative disorder group lie on a special position (99.4%), and 9,370 of
the 9,378 with a negative disorder group and no `S` lie at a general
position (99.9%).

A fingerprint of every reading of the archive (§7), taken before and after
the file's word came first (§12), differs in 358 files. 322 change their
atoms: 317 read fewer, where the file places a site on a special position,
and 5 read more, where it gives a site the multiplicity of a general
position. The declared formula × Z is met in 154 more of them and in 33
fewer. In the 65 that embed their SHELXL instruction file, it gives a site
occupation factor for 92 of the sites that change. 89 of them now hold as
many atoms as the refinement gave them, and 3 riding hydrogen atoms whose
listed occupancy is the factor itself held that many before. The other 36
files change only their diagnostics, 32 of them no longer reporting a site
the file now places.

Trying every subgroup of the order a file declares, and judging crowding
where the reading puts the site, changes no reading of the archive.
Checking listed site-symmetry orders against the orbits reports 578 sites
in 174 files. 544 of them, in 168 files, are atoms of a negative disorder
group, which SHELXL and olex2.refine leave without a special-position
constraint and list with order 1, though they lie on the special position
they straddle. 27 are in one file whose order column holds multiplicities,
and 7, in 5 files, are listed with order 1 on a special position. Orders
that divide no orbit, dropped before, add 90 sites in 20 files, all in a
multiplicity column read as orders: partly occupied atoms listed with about
the reciprocal of their occupancy, such as 5 for 0.2, in files that name
SHELXL-97 (13) or teXsan (5) as their refinement program and 2 that name
none.

No reader is the arbiter; objective checks are (§10).

## 3. Requirements

1. **Consistency.** One file read gives one structure in every runtime, bit
   for bit, and one structure written gives one text, byte for byte.
2. **One reading.** No alternative reading and no fallback: a file is read
   by the rules of §6 or refused with the reason; no other reader is
   consulted. A structure is written by the rules of §7 or refused with the
   reason.
3. **Correctness.** Text fields, settings, special positions, pre-expanded
   listings, deuterium, displacement parameters, symmetry that does not
   fit.
4. **Robustness.** No crash, unbounded memory or runaway time on any input;
   errors carry the reason (and the line, for syntax). No silent fallback: a
   file the reader cannot read is an error, and every choice the
   file leaves open is reported as a diagnostic, never made quietly.
5. **Reach.** Native Rust, with Python bindings through PyO3 and Node.js
   bindings through napi-rs, all reading and writing through the same code.
6. **Performance.** About a thousand COD files per second on one thread;
   writing a structure takes a fraction of the time reading it does.
7. **Determinism.** Results do not depend on thread count or platform.
8. **Round trip.** A structure cifmi reads is written as a CIF it reads back
   as the same structure, which writes as the same text: its setting, sites
   and atoms as they are, with the standard names.

## 4. Language: Rust

Rust reaches Python (PyO3) and Node (napi-rs) from one code base, is memory
safe on files downloaded from the internet, and compiles to WebAssembly
should a browser ever need the reader. TypeScript cannot serve Python; C++
reaches every runtime only through three build systems and gives up memory
safety. Speed does not decide it: compiled languages tie.

## 5. Architecture

```text
bytes ─▶ lexer ─▶ document ─▶ extraction ─▶ symmetry ─▶ expansion ─▶ Structure
                   (blocks,    (cell, rows,   (operations,  (sites,       + diagnostics
                    loops)      names)         source)       atoms)
                                                                │
                      Rust API (read_cif, read_cif_str) ◀───────┤
                      Python package (PyO3) ◀───────────────────┤
                      Node.js addon (napi-rs) ◀─────────────────┘

Structure (read, or built from its parts) ─▶ checks ─▶ writer ─▶ CIF 1.1 text
                      (write_cif, write_cif_str; the Python package and the Node.js addon)
```

1. **Lexer.** CIF 1.1: comments start at a `#` outside values, a quoted
   string closes at its
   quote followed by whitespace, text fields keep their line breaks, UTF-8 is
   kept; files with the `#\#CIF_2.0` magic get CIF 2.0 strings, lists and
   tables. A bare `END` line closes the block, as AMCSD and RRUFF files end.
   Tokens borrow from the input and carry their line.
2. **Document.** Blocks, items and loops. Data names are case-insensitive
   and DDLm names (`_atom_site.fract_x`) equal
   their CIF 1 spelling; `data_` lines inside text fields are text; save
   frames are skipped.
3. **Extraction.** The cell, the space group as the file names it, the atom
   rows (label, type symbol, coordinates, occupancy and its uncertainty, U or
   B, calc flag, multiplicity), the atom types' oxidation numbers and the
   anisotropic displacements, joined by label.
4. **Symmetry.** Operations from the file or from a space-group table, and a
   record of where they came from (§6). The cell must have the symmetry of
   its operations: one that departs from it by at most 1 % in a length and
   1° in an angle, the established default, is read as the mean of its
   images under the operations, reported where it departs by more than its
   precision (an angle of 90.06° under a two-fold axis, §9); one beyond is
   refused (a cubic name on an orthorhombic cell, COD 5910128).
5. **Expansion.** Rows merge into sites, sites expand into the atoms of the
   cell, by the rules of §6.
6. **Diagnostics.** Coded findings attached to the structure rather than
   printed (§9). Consumers decide what to show.
7. **Writing.** A structure is checked as the reader checks a file and
   written as one CIF 1.1 data block by the rules of §7.

## 6. The reading

cifmi reads every file one way; what the file leaves open is settled by
the rules below and reported, never chosen quietly, and what it cannot read
is an error with the reason. §2 holds the evidence behind each rule;
nothing falls back to another reading.

| Rule | What cifmi does |
| --- | --- |
| Blocks | `data_` headings outside text fields; the first block that yields a structure |
| Lexer, data names | CIF 1.1 and 2.0 syntax; case-insensitive and DDLm names; the last duplicate wins and is reported |
| Missing values | the CIF dictionary's defaults: occupancy 1 (also for `.`), and cell angles 90° (reported). A row giving a placeholder (`?` or `.`) for a coordinate gives no position, and is skipped and reported |
| Unreadable numbers | coordinates, cell and occupancy an error; displacement ignored and reported; an unreadable oxidation number leaves its atom type without one, the others keeping theirs, and is reported. Matching accepts equivalent charges (`Li+`, `Li1+`, `Li+1`). A bare type with no entry takes a number from its charged types only when they agree |
| Symmetry | listed operations (`_space_group_symop_operation_xyz`, else the older `_symmetry_equiv_pos_as_xyz`, else the first three components of a modulated structure's superspace operations, `_space_group_symop_ssg_operation_algebraic`, or of a magnetic structure's operations after each of its centrings, `_space_group_symop_magn_operation_xyz` and `_space_group_symop_magn_centering_xyz`, time reversal left out): every one must be readable, and together they must close as a group, else an error; translations within 0.001 of a multiple of 1/24 (`0.3333`) are read as it; a repeated operation is dropped and reported. Else the settings table by Hall symbol, Hermann-Mauguin symbol (with `:1`, `:2`, `:S`, `:Z`, `:H`, `:R`, `e` glides, and the old cubic `F d 3 m` for `F d -3 m`; a short monoclinic symbol, with or without its space (`P21/c`), on unique axis b where the table knows it so, on the axis `:a`, `:b` or `:c` names, alone or with the International Tables' cell choice and sign (`:b1`, `:-c2`), and otherwise on every axis that has it: `P 21/b` is `P 1 1 21/b` or `P 21/b 1 1`; a superspace group's symbol as its basic space group, before the wave vector, under `_space_group_ssg_name` too where no other symbol is given: `Cmca(00g)s00` is `C m c a`), then number; nothing given: P1, reported. A name the table lacks is an error; names that disagree with each other are reported and the settings of each stay candidates for the atoms to settle (next row); names that disagree with the listed operations are reported |
| Cell | the mean of the cell's images under the operations, where it departs from their symmetry by at most 1 % in a length and 1° in an angle, the established default (a cell with the symmetry is its own mean), reported where it departs by more than its precision (three standard uncertainties, else the rounding of the digits given); beyond, an error, unless the cell has the symmetry of a setting the names admit where it lacks that of the listed operations (an R group's operations listed for the other axes), which is read and reported |
| Setting left open | the settings the name admits, and the other origin choice or axes of a setting it names exactly, of those whose symmetry the cell has (rhombohedral or hexagonal axes; the unique axis of a monoclinic cell), settled by the atoms (an expanded listing fits only its own setting; otherwise the setting without colliding atoms whose orbits match the listed multiplicities), then the cell's declared contents (`_chemical_formula_sum` × `_cell_formula_units_Z`: the setting nearest them of those that hold them to the precision of the formula and the occupancies), then the cell's precision (a setting whose symmetry the cell has without being read as its mean), then the setting the file names, then the table's reference setting; the choice is reported |
| Elements | the type symbol, else the label, as established readers read them: the first two letters in title case where they name an element (`Fe1` and `FE1` are Fe), else the first alone (`O2-` and `Ow` are O). Where the second letter is a capital and the first letter names an element too (`CN1`: Cn or C, `NH4`: Nh or N), the first letter where the row's label or the file's formula (`_chemical_formula_sum`, with or without Z) names it, reported, else the two letters. A type symbol written as the formula of a group (`OH`, `OH2`, `H2O`) is its first atom other than hydrogen, and `Wat` (`Wat1`), water's notation in mineral databases, is its oxygen, both reported; deuterium stays D; a placeholder (`M`, `X`) or any other symbol naming no element is an error |
| Coordinates | fractional, else Cartesian (`_atom_site_Cartn_x`) through the file's invertible transformation (`_atom_sites_fract_tran_matrix_ij` and `_vector_i`, or the inverse of `_atom_sites_Cartn_tran_matrix_ij` and `_vector_i`), without which, or where it gives no finite position, they are an error. Values within 1e-4 (relative) of 1/3 or 2/3 snap to them, and stay thirds as the site moves onto its special position. Images within the site tolerance are one atom, onto their mean over the subgroup the operations that bring them there generate (a tolerance can cut between two mirror images of a site; the subgroup restores the other); where the special position ties a third to a coordinate the file lists less precisely, so that the mean would move the third (F1 of COD 1528562 on (x, ½ − x, ¼), listed at (−0.1667, 0.6667)), onto the point of the special position nearest the mean with the thirds kept, (−⅙, ⅔). Images farther apart are placed by the file's own word on the site, as the CIF dictionary defines it: its site-symmetry order (`_atom_site_site_symmetry_order`) or multiplicity (`_atom_site_site_symmetry_multiplicity`, else `_atom_site_symmetry_multiplicity`, the name it replaces), on the nearest point whose site symmetry has that order, among those of every subgroup of the operations that move the site by less than 0.5 Å, the collision distance (a site listed off the special position it declares, its images 0.05 Å or more apart, is reported); then a special-position constraint among its refinement flags (`S` in `_atom_site_refinement_flags_posn`, else in `_atom_site_refinement_flags`), which puts a site at a general position on the special position its images within 0.05 Å give, or else the nearest; and a negative `_atom_site_disorder_group` (disordered about a special position), which keeps it split. A constraint and a negative group together say nothing of a site at a general position. No reading stands that, where it puts the site, keeps images within 0.05 Å of it while the site's occupancy puts more than one atom among them: there the site is one atom on its special position. A site within 0.05 Å of a special position that the file says nothing of is settled by the cell's declared contents (the formula × Z: the reading nearest them of those that hold them to the precision of the formula and the occupancies, where every nearest reading agrees; such sites are settled together, up to 16 at a time, and beyond 16 each alone, standing where together the sites so settled hold the contents at least as near as their precision does), and failing those by the precision of its listed coordinates (on it where they lie within three standard uncertainties of it, else within the rounding of the digits given; an atom split around it beyond), reported |
| Rows on one position | merged up to symmetry, their occupancies adding, except that a row repeats its site's atom, read once and reported, when the listing is already expanded or when the row and the atom are full (a site cannot hold two). Rows repeating an earlier row of their site, species and occupancy alike, where its atom is partly present, add too, unless one of them fills its site past 1 by more than three standard uncertainties and reading every such row once holds the cell's declared contents nearer (a listing partly expanded, labels such as `Pd(1*)`), reported. Sites the file lists apart that end on one position, within the site tolerance up to symmetry, once on their special positions (N1 and N1' of COD 7234017, listed 1e-4 apart, both onto (x, 2x, ¼)) or once written to the decimals cifmi writes (§7) are one site by the same rules, placed again as one, and reported: their positions are compared as written, where reading the written text compares them |
| Expansion | per site, exact orbits |
| Dummy atoms | skipped (`_atom_site_calc_flag dum`), reported |
| Occupancy | a negative value is an error. A zero row is skipped and reported. A site above 1 by more than rounding is scaled to a full one and reported, the sites over by no more than three standard uncertainties, which the CIF dictionary allows, told apart. An individual occupancy above 1 even by rounding is scaled with its site so it can be written |
| Displacement | U, or B/8π² where a row lists no U, or U_eq from the anisotropic displacements when no isotropic value is listed; a negative value is ignored and reported |
| Modulated and magnetic structures | a modulated structure read as its average structure, by the first three components of its superspace operations (Symmetry above): the occupancy of an atom present over part of the modulation (a crenel or sawtooth function) as listed, or times the function's width where that holds the cell's declared contents nearer; a magnetic structure read without its moments or the time reversal of its operations; both reported. A composite structure, whose subsystems have cells of their own, is an error |
| Checks | listed multiplicities against the orbits (`_atom_site_site_symmetry_multiplicity`, else `_atom_site_symmetry_multiplicity`, else the multiplicity that `_atom_site_site_symmetry_order` gives; a column holding site-symmetry orders, as SHELXL writes them under either multiplicity name, is read as orders, judged on the sites whose position settles their orbit; an order that does not divide the number of operations gives no multiplicity, fits no orbit and is reported as the order); atoms closer than 0.5 Å holding more than one atom between them (reported) |

The tolerances are `CifOptions`: the site tolerance (1e-4, fractional, per
axis), the thirds tolerance (1e-4, relative) and the special-position
distance (0.05 Å, measured against 0.5 Å in §2). Every other limit is the
file's own precision (three standard uncertainties, else the rounding of
the digits given; a whole number is exact), the established default for a
cell (1 % in a length, 1° in an angle) or rounding (1e-6).

## 7. The writing

cifmi writes a structure, read or built from its parts, as one CIF 1.1 data
block in the core dictionary's current names, never the older `_symmetry_*`
ones. It writes the structure as it is, in its own setting, axes and origin
with its own coordinates: split sites stay split, and nothing is merged,
moved or re-standardized. A structure it cannot write as a CIF that it reads
is an error with the reason.

| Rule | What cifmi writes |
| --- | --- |
| Block | `#\#CIF_1.1`, then `data_` and the structure's name, which must be a block code: printable ASCII without spaces, at most 75 characters |
| Space group | `_space_group_IT_number`, `_space_group_name_H-M_alt` and `_space_group_name_Hall` of the setting the operations are in, the first in the table of settings with the same operations up to lattice translations, whatever the file called it: the setting's symbol as the International Tables now write it, with its origin choice or axes where the group has a choice (`P 1 21/n 1`, `F d -3 m :2`, `R -3 m :H`, `C c c e :2`), and its Hall symbol (`-P 2yn`). Operations in no setting of the table (a primitive cell of a centred group, a supercell, an origin no setting uses) are written without names |
| Cell | `_cell_length_a` to `_cell_angle_gamma`, as the structure has them |
| Contents | `_chemical_formula_sum` in Hill order (C, H, then the other elements alphabetically; without carbon, all alphabetically) and `_cell_formula_units_Z`, from the multiplicities and the occupancies as written: Z is the greatest common divisor of the amounts where all are whole to the written precision, else 1 |
| Operations | `_space_group_symop_id` and `_space_group_symop_operation_xyz`: every operation, centring included, in the structure's order, as `-x+1/2, y, -z+3/4`; translations that are multiples of 1/24 as fractions, others as decimals |
| Atom sites | a row per species of each site, in order: `_atom_site_label`, `_type_symbol`, `_site_symmetry_multiplicity` (the size of the site's orbit), `_fract_x`, `_y`, `_z` and `_occupancy`, with `_atom_site_U_iso_or_equiv` where a species has U (`?` for those without). A site's first row carries its label; a label already used takes the first of `_2`, `_3`... that no row has |
| Oxidation states | where a species has one, the type symbols carry them (`Fe3+`, `O2-`), and `_atom_type_symbol` and `_atom_type_oxidation_number` list every type, at 0 for those without |
| Numbers | the cell, coordinates, occupancies and U to 8 decimals; a coordinate that rounds to 1 or -0 as 0 |
| Values | bare where CIF 1.1 allows, else in quotes, else a text field |
| Refused | a name that is no block code; a cell the reader refuses; operations that repeat one, do not form a group, or whose symmetry the cell does not have to 1 % in a length and 1° in an angle; no sites; a site without species, labelled other than its first species, or at coordinates that are not finite; two sites on one position up to symmetry, within the site tolerance, or a species twice on a site, which reading would make one; an occupancy outside (0, 1], or a site's adding up to more than 1; U below 0 or not finite; an oxidation state that is not finite; characters outside CIF 1.1's set; a line longer than 2,048 characters |

The multiplicities tell the reader how each site was read (§6): a site split
around a special position reads back split, without the cell's declared
contents. A structure built from its parts (§8) is written as it is given,
and its text is read by the rules of §6, as any file is: a cell off the
symmetry of the operations is read as its mean under them, a translation
within 0.001 of a multiple of 1/24 is read as that multiple, and a site
within the site tolerance of a special position, or a coordinate within the
tolerance of a third, moves onto it.

Evidence: the whole COD archive, 521,901 files, of which cifmi reads 520,224
(§2). Each structure is written, read back, compared with the structure it
was written from, and written again. Every one reads back as the same
structure, with no new diagnostic, and writes again as the same text,
2,118 of them with repeated labels, written unique (COD 2001310's second
`H9aA` as `H9aA_2`). 351 have operations in no setting of the table, 300
of them with origins shifted from every setting (COD 9002552,
`C m c m (a-1/4,b-1/4,c)`) and 49 of them modulated structures, and are
written without names; they read back unchanged. No site moves on reading
back by more than the written rounding, 5e-9. A random sample of 50,000 of
the files (seed 20260111) gives the same picture: 49,849 read and
unchanged, 186 of them with repeated labels. On one thread over the
sample, reading takes 546 µs per file and writing 222 µs per
structure; reading the written text back takes 280 µs.

The first round trip found two rules of the reading that did not give the
reading back, both changed since (§6, §12). In 14 files a coordinate within
1e-4 of a third lay on a special position that ties it to another axis
(COD 1528562's F1 on (x, ½ − x, ¼) of `R -3 c :R`, listed at (−0.1667,
0.6667)): the reader snapped 0.6667 to ⅔, then averaged the site onto its
special position, which moved it off ⅔ again, so that each reading moved
the site half way on to (−⅙, ⅔). Their 15 such sites now read on their
thirds, 3e-6 to 3e-5 from where they read before. In 5 files two sites the
file lists apart ended on one position, up to symmetry, on their special
positions (COD 7234017's `N1` and `N1'`, both on (x, 2x, ¼)), and the
writer refused them, as reading the written text would make them one site.
Four now read with each pair as one site. COD 9001611 was refused: its Mg2
and Si2_2, both full, end on one position, a site 2 full, which is read
scaled to a full site since (§12). A fingerprint of
every reading of the archive (cell, lattice, names, operations, sites,
atoms, diagnostics, errors) taken before and after the change differs in
those 19 files, and in one more, COD 1101168, only in the reason its setting
is chosen: its other origin choice, which put Al3 on top of O, now makes
them one site 1.4 full, and so cannot hold the listed atoms.

## 8. Data model and APIs

```rust
pub fn read_cif(path, &CifOptions) -> Result<Structure, Error>;
pub fn read_cif_str(text, &CifOptions) -> Result<Structure, Error>;
pub fn write_cif(path, &Structure) -> Result<(), Error>;
pub fn write_cif_str(&Structure) -> Result<String, Error>;

pub struct Structure {
    pub name: String,                 // data block
    pub cell: CellParameters,         // as read
    pub lattice: Lattice,             // c along z, a in the xz plane
    pub space_group: SpaceGroupNames, // number, Hermann-Mauguin, Hall, as written
    pub symmetry_source: SymmetrySource, // listed, table, P1, or given
    pub sites: Vec<Site>,             // asymmetric unit: label, position, occupants
    pub operations: Vec<SymOp>,
    pub atoms: Vec<Atom>,             // every atom of the cell: site index, position
    pub diagnostics: Vec<Diagnostic>,
}

impl Structure {
    pub fn new(name, CellParameters, Vec<SymOp>, Vec<Site>) -> Result<Structure, Error>;
}
```

An occupant is an element with its oxidation state, occupancy, U and the
label of the row it comes from; a site's label is its first occupant's.
`Structure::new` builds a structure from a crystal model's parts as they
are: the lattice from the cell and the atoms as the sites' orbits, with no
names, the symmetry source `Given` and no diagnostics. It checks the parts
as the writer does (§7). The Node addon (`readCifFile`, off the main
thread, and `readCifStr`) returns the same structure as plain objects
(lattice parameters, sites with species, row-major operations, space-group
names), plus the diagnostics; `writeCifFile`, off the main thread, and
`writeCifStr` write any object of that shape, of which they read the name,
cell, operations and sites. The Python package `cifmi`
(`read_cif(path, *, block=None)` and `read_cif_str`) returns it as frozen
objects with the same fields; `Structure(name, cell, operations, sites)`
builds one from `Cell`, `Operation`, `Site` and `Species`, and
`write_cif(path, structure)` and `write_cif_str(structure)` write either.

## 9. Diagnostics

Each finding has a stable kind and a message naming the rows or values
involved.

- `no-symmetry`: no operations, names or number; read as P1.
- `setting-chosen`: a name admitting several settings, which was read and
  why.
- `space-group-mismatch`: names that disagree with each other or with the
  listed operations, or listed operations whose symmetry the cell lacks
  where a setting the names admit has it, which is read.
- `cell-symmetry-mismatch`: a cell whose lengths or angles depart from the
  symmetry of its operations by more than their precision, read as its
  mean under them; beyond 1 % in a length or 1° in an angle the file is
  refused.
- `duplicate-operation`, `duplicate-data-name`, `skipped-save-frame`.
- `default-value`: a cell angle the file leaves out, read as 90°.
- `placeholder-row`, `dummy-atom`, `pseudo-atom`, `zero-occupancy`: rows
  skipped, or read as another element.
- `ambiguous-element`: type symbols or labels whose two letters name one
  element and whose first letter another (`CN1`), read as the first letter
  where the row's label or the file's formula names it.
- `repeated-atom`: rows repeating an atom of their site, read once: in a
  listing already expanded, a full atom, or partly present atoms where the
  cell's declared contents hold them read once.
- `merged-sites`: sites the file lists apart that are on one position, up
  to symmetry, on their special positions or to the decimals cifmi writes,
  read as one site.
- `overfull-site`: a site total above 1, scaled to a full site.
- `ambiguous-special-position`: partly occupied sites within 0.05 Å of a
  special position that the file says nothing of (site symmetry,
  multiplicity, refinement flags or disorder group), settled by the cell's
  declared contents or, failing those, by the precision of their listed
  coordinates.
- `declared-special-position`: sites the file places on a special position
  but lists off it, their images 0.05 to 0.5 Å apart, read on it.
- `ignored-displacement`: negative or unreadable displacements, read as none.
- `ignored-oxidation-state`: oxidation numbers that cannot be read; their
  atom types are read without one.
- `multiplicity-mismatch`: listed multiplicities, or those that listed
  site-symmetry orders give, that differ from the orbits, and listed orders
  that give none.
- `colliding-atoms`: atoms closer than 0.5 Å holding more than one atom
  between them.
- `ignored-modulation`: a modulated structure, read as its average
  structure.
- `ignored-magnetism`: a magnetic structure, read without its moments or
  the time reversal of its operations.

Declared formula and Z are not checked here: missing hydrogens and
unmodelled solvent make them disagree in sound files. The validation
program uses them (§10).

## 10. Validation program

- **Evidence:** random COD samples and every file cifmi flags (§2); every
  category of reading in doubt is explained and recorded, and the file's
  declared formula × Z and the crystallographic rules decide (§2).
- **Round trip:** every structure read from the fixtures and from random
  COD samples is written, read back, compared with itself and written again
  as the same text (§7). The fixtures' written texts (`tests/data/written`)
  are compared byte for byte in Rust, Python and Node.js.
- **Fingerprints:** a fingerprint of every reading of the whole archive
  (cell, lattice, names, operations, sites, atoms, diagnostics, errors),
  compared before and after each change to the reader: bit for bit for a
  refactor, and for a change of rule with the declared formula × Z judging
  each reading that changes (§2).
- **Correctness:** cifmi scored by objective checks rather than by another
  reader: listed multiplicities, declared formula and Z, space-group
  closure, no colliding atoms, occupancies at most 1.
- **Robustness:** corrupted and truncated files; no panics, bounded time and
  memory.
- **Fixtures:** every quirk found becomes a fixture with its provenance (COD
  entries are public domain).

## 11. Performance

Most of the time goes to a few multi-megabyte files with embedded reflection
lists. Planned: skip `_refln_` and `_pd_` loops unless asked for, and avoid
per-token allocation. Batch parallelism stays with the caller.

## 12. Decisions

Settled:

- **Plain Node objects.** The addon returns plain objects that survive JSON
  and structured cloning.
- **No WebAssembly build for now.** A native addon serves Node.js; the crate
  compiles to WebAssembly (timed in §2) should a browser need the reader.
- **Symmetry tables, not a symmetry library.** The checks cifmi needs
  (operations that close, atoms that fit, settings settled by the cell) are
  geometric, and the names it writes are the table's. gemmi's table of
  settings is compiled in; finding the symmetry of a structure is left to
  symmetry libraries.
- **One reading.** Nothing in cifmi falls back to another reading, and no
  other reader is consulted.
- **The reading's rule:** what the file states, as the CIF core dictionary
  defines it. What the file leaves open or contradicts is settled by its
  other statements (site symmetry, refinement flags, the declared
  contents), then by established practice, and reported; a file is refused
  only where it gives no structure. Tolerances come only from the file's
  own precision (three standard uncertainties, else the rounding of the
  digits given), established defaults and rounding, never from numbers
  fitted to samples. Rules that assumed more than that were changed, each
  measured on the whole archive with the declared formulas judging the
  readings that changed (§2).
- **Overfull sites** are scaled to full ones and reported, the report
  telling apart the sites over by no more than three standard
  uncertainties, which the CIF dictionary allows. A limit of 1.1, beyond
  which files were refused, was a number of cifmi's own: the 693 archive
  files it refused give a structure otherwise (§2).
- **A cell off the symmetry of its operations** by at most 1 % in a length
  and 1° in an angle, the established default, is read as its mean under
  them and reported where it departs by more than its precision. Read as
  given, as before, the structure lacked the symmetry its operations give
  it.
- **Split sites near special positions.** Reviewed as "always snap within
  0.05 Å, and report"; revised on the evidence of the declared formulas (§2),
  which show one partly occupied site 0.021 Å from a special position to be
  an atom split around it. Revised again to put the CIF dictionary first:
  what the file says of the site (its site-symmetry order or multiplicity,
  a special-position constraint, a negative disorder group) places it, up
  to the collision distance, because the occupancy the file lists is the
  one for that reading (§2). Sites are snapped where the occupancy forbids
  separate atoms, whatever the file says. The declared formula, and then
  the precision of the listed coordinates (three standard uncertainties,
  else the rounding of the digits given), settle only the sites the file
  says nothing of, and are reported; a distance of 0.015 Å, used before,
  was a number of cifmi's own. The special-position distance stays
  0.05 Å: at 0.5 Å the declared formulas side against the reading in 283
  files and with it in 100 (§2).
- **A reading reads back as itself.** Reading the text cifmi writes of a
  reading gives that reading again (§7). The first round trip of the archive
  found two rules that did not, and both changed. A coordinate snapped to a
  third now stays a third as its site moves onto its special position,
  where the mean of the site's images moved it off, within the tolerance,
  and each reading moved the site half way on (14 files). Sites the file
  lists apart that end on one position once on their special positions, or
  once written to the decimals cifmi writes, are now one site, by the rules
  for rows on one position, and reported, where they were two sites that
  reading the written text made one (5 files, which the writer refused).
  Those sites are compared at the positions cifmi writes, as reading the
  written text compares them: two sites the tolerance apart would otherwise
  be one site in one reading and two in the other, by rounding in a mean
  (COD 1526224). Writing moves a site only where placing moved it or where
  the file lists more decimals than cifmi writes, so the comparison runs
  only there (5% of the files), and reading takes no longer. Every other
  reading of the archive is bit for bit the same but for one setting's
  reason (§7): a mean that moves a third by no more than rounding (1e-12, as
  in 4,678 files) is kept as it is.
- **Settings the file leaves open** are settled by the cell, which must
  have the setting's symmetry, then the atoms, then the cell's declared
  contents, then the cell's precision, then the setting the file names,
  then the table's reference setting, and the choice is reported, rather
  than refusing the file. A setting the file names exactly is still checked against the atoms:
  one sample file names origin choice 1 of F d -3 m with origin choice 2's
  coordinates.
- **CIF 2.0, modulated and magnetic CIFs.** CIF 2.0 syntax is read. A
  modulated structure is read as its average structure and a magnetic one
  without its moments, both reported, rather than refused: their atoms have
  the positions of an ordinary structure. A composite structure, whose
  subsystems have cells of their own, is refused.
- **Elements as established readers read them:** the first two letters,
  else the first, and `Wat` as water's oxygen. A type symbol written as the
  formula of a group gives its first atom other than hydrogen, which
  replaces the rest of a fixed list of pseudo-atoms, and a placeholder
  (`M`, `X`) names no element. Where the letters leave two elements open,
  the file's formula settles them with or without Z, as files that list
  `NH4` and `Wat1` without type symbols or Z need (RRUFF's).
- **Standard CIF 1.1, in the structure's own setting.** The writer writes
  the core dictionary's current names and keeps the structure as it is:
  nothing is re-standardized, merged or moved, and nothing falls back. A
  structure the reader would refuse, or read as another (two sites on one
  position, a species twice on a site), is refused with the reason rather
  than written.
- **Names from the table of settings, for the operations written.** The
  names are the table's for the setting the operations are in, whatever the
  file called it, so they always describe the operations written and reading
  finds no mismatch. Operations in no setting of the table are written
  without names: the operations define the space group, any name would
  disagree with them on reading, and finding another setting for them is a
  symmetry library's work (the tables decision above). The symbols are the
  International Tables' current ones: the generator gives the five groups
  with a double glide plane their e glide (`A e m 2`, `C m c e`, `B b e b`)
  in every setting, where gemmi writes the older glide, and reading takes
  either spelling. The settings that close gemmi's table outside the
  International Tables' list (`C -1`, `I -1`, `F 1 2/m 1`) are written by
  its names.
- **8 decimals.** Enough for a site on a special position to read back onto
  it, the reader snapping what rounding leaves (§6). The contents and Z are
  computed from the occupancies as written, so writing again gives the same
  text.
- **A row per species, with its site's multiplicity.** The multiplicity
  settles on reading what the cell's declared contents or the distance
  settled the first time (§6).
- **Unique labels.** A label names its row; a repeated one takes the first
  free `_2`, `_3`... suffix.
- **U, not B.** The structure holds the isotropic displacement as U, which
  the writer writes as it is under `_atom_site_U_iso_or_equiv`, `?` where a
  species has none. The core dictionary prefers U, after the IUCr Commission
  on Nomenclature, and most files give it: 501,015 of COD's 521,901 list
  `_atom_site_U_iso_or_equiv`, 2,696 `_atom_site_B_iso_or_equiv`. Reading
  takes a row's U as it is, before its B, so the usual file is read and
  written without a conversion; a B is read as B/8π², and anisotropic
  displacements give U_eq.
- **Oxidation states as atom types.** The type symbol carries the state, and
  every type is listed with its number, 0 for those without. Reading takes a
  type listed under its own symbol at its own number (`Fe` beside `Fe3+`),
  where it took `Fe3+`'s before.
- **Structures built from their parts** (`Structure::new`, Python's
  `Structure`, Node.js's plain objects) are checked as the writer checks a
  structure, so a built structure can be written; their text is read by the
  reading's rules (§6).
