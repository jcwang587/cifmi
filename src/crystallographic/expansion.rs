//! Expansion: the rows merged into sites, placed (see
//! [`super::placement`]) and expanded into the atoms of the cell, and the
//! atoms checked (design document §5, §6).

use super::extraction::{add_amount, departure, nearness, Contents, Measured, Row};
use super::placement::{place, Draft, Listed, Placement, Spread};
use super::{significantly_overfull, some_of, COLLISION_DISTANCE};
use crate::lattice::Lattice;
use crate::options::CifOptions;
use crate::sites::{distance, moving, orbit, Grid};
use crate::structure::{Atom, Diagnostic, DiagnosticKind, Occupant, Site};
use crate::symop::SymOp;
use crate::writer::{read_back, reads_back, written};
use rustc_hash::FxHashMap;

/// Sites and atoms of rows expanded with a set of operations, and how well
/// they fit.
pub(super) struct Assembly {
    pub(super) sites: Vec<Site>,
    pub(super) atoms: Vec<Atom>,
    pub(super) diagnostics: Vec<Diagnostic>,
    /// Pairs of atoms on top of each other (`COLLISION_DISTANCE`).
    pub(super) collisions: usize,
    /// Sites whose orbits differ from their listed multiplicity or the one
    /// their listed site-symmetry order gives, or whose listed order gives
    /// none.
    pub(super) multiplicity_mismatches: usize,
    /// Whether some listed position lies at a symmetry image of another,
    /// and whether every image of every listed position lies on one, rows
    /// on one position counted once (see [`listing_fit`]).
    pub(super) listing: (bool, bool),
    /// Whether a row repeating a partly present atom of its site fills it
    /// past 1 (see [`Repeats`]).
    overfilling: bool,
    /// The cell's contents read, each amount with its precision, the sum of
    /// its occupancies' (see [`super::placement::Spread`]).
    pub(super) contents: Contents,
}

/// How the reading settles what a file can leave open about its
/// occupancies (see [`assemble`]).
#[derive(Clone, Copy)]
struct Reading {
    repeats: Repeats,
    occupancies: Occupancies,
}

/// How rows are read that repeat a partly present atom their site already
/// holds, species and occupancy alike, where adding one would fill its site
/// past 1 by more than the CIF dictionary allows, which a listing partly
/// expanded makes: added, as rows on one position are, the site then scaled
/// to a full one; or every such row read once.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Repeats {
    Added,
    ReadOnce,
}

/// How the occupancies are read of a modulated structure's atoms that are
/// present over only part of the modulation, by a crenel or sawtooth
/// function: as listed, the fraction of the atom at its site by the core
/// dictionary; or times the function's width, where the file lists the
/// occupancy the atom has where it is present. The modulated-structure
/// dictionary does not say which, and files are written both ways.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Occupancies {
    Listed,
    TimesWidth,
}

/// Species joining a site by the rules for rows on one position: a species
/// the site holds already adds its occupancy, except that a row repeats the
/// site's atom when the listing is already expanded and the row lies at a
/// symmetry image, or when the row and the site's atom are full (a site
/// cannot hold two full atoms), and rows repeating an earlier row of their
/// site, species and occupancy alike, where its atom is partly present, are
/// read as `repeats` says. The rows of each kind are kept to report.
struct Joining {
    fully_expanded: bool,
    repeats: Repeats,
    listed_again: Vec<String>,
    full_again: Vec<String>,
    repeating: Vec<String>,
    overfilling: bool,
}

impl Joining {
    /// The rules for a listing that is the operations' own expansion where
    /// `fully_expanded` (see [`listing_fit`]), rows repeating a partly
    /// present atom of their site read as `repeats` says.
    fn new(fully_expanded: bool, repeats: Repeats) -> Self {
        Joining {
            fully_expanded,
            repeats,
            listed_again: Vec::new(),
            full_again: Vec::new(),
            repeating: Vec::new(),
            overfilling: false,
        }
    }

    /// Add `occupant`, whose occupancy has the spread `spread`, to `draft`,
    /// on its site through a symmetry image when `image`.
    fn add(&mut self, draft: &mut Draft<'_>, occupant: Occupant, spread: Spread, image: bool) {
        let same = draft
            .occupants
            .iter()
            .position(|o| o.element == occupant.element && o.oxidation == occupant.oxidation);
        let Some(k) = same else {
            draft.row_occupancies.push(vec![occupant.occupancy]);
            draft.occupants.push(occupant);
            draft.spreads.push(spread);
            return;
        };
        if image && self.fully_expanded {
            self.listed_again.push(occupant.label);
            return;
        }
        let total = draft.occupants.iter().map(|o| o.occupancy).sum::<f64>() + occupant.occupancy;
        let variance = draft.spreads.iter().map(|s| s.variance).sum::<f64>() + spread.variance;
        let uncertainty = variance.sqrt();
        if draft.row_occupancies[k].contains(&occupant.occupancy) {
            if significantly_overfull(total, uncertainty) {
                if occupant.occupancy >= 1.0 {
                    self.full_again.push(occupant.label);
                    return;
                }
                self.overfilling = true;
            }
            self.repeating.push(occupant.label.clone());
            if self.repeats == Repeats::ReadOnce {
                return;
            }
        }
        draft.row_occupancies[k].push(occupant.occupancy);
        draft.occupants[k].occupancy += occupant.occupancy;
        draft.spreads[k] += spread;
    }
}

/// Rows merged into sites and expanded into atoms with `operations`. What
/// the file leaves open about its occupancies is read the way nearest the
/// cell's declared contents of those that agree with them (see
/// [`departure`]), the first in this order on a tie; where none agrees, or
/// the file declares none, the first: rows repeating an atom of their site
/// added and modulated atoms' occupancies as listed.
pub(super) fn assemble(
    rows: &[Row],
    operations: &[SymOp],
    lattice: &Lattice,
    options: &CifOptions,
    declared: Option<&Contents>,
) -> Assembly {
    let listing = listing_fit(rows, operations, options.site_tolerance);
    let first = Reading {
        repeats: Repeats::Added,
        occupancies: Occupancies::Listed,
    };
    let Some(contents) = declared else {
        return assemble_as(first, listing, rows, operations, lattice, options, declared);
    };
    let modulated = rows.iter().any(|row| row.width.is_some());
    let mut readings: Vec<(u64, Assembly)> = Vec::new();
    for occupancies in [Occupancies::Listed, Occupancies::TimesWidth] {
        if occupancies == Occupancies::TimesWidth && !modulated {
            break;
        }
        for repeats in [Repeats::Added, Repeats::ReadOnce] {
            let reading = Reading {
                repeats,
                occupancies,
            };
            let assembly = assemble_as(
                reading, listing, rows, operations, lattice, options, declared,
            );
            let overfilling = assembly.overfilling;
            readings.push((nearness(departure(&assembly.contents, contents)), assembly));
            if !overfilling {
                // No repeat contradicts the plain reading.
                break;
            }
        }
    }
    let nearest = (0..readings.len())
        .min_by_key(|&i| (readings[i].0, i))
        .expect("the first way is always read");
    readings.swap_remove(nearest).1
}

/// Rows merged into sites, the file's open occupancies read as `reading`
/// says, and expanded into atoms with `operations`, which fit the listing as
/// `listing` says (see [`listing_fit`]).
fn assemble_as(
    reading: Reading,
    listing: (bool, bool),
    rows: &[Row],
    operations: &[SymOp],
    lattice: &Lattice,
    options: &CifOptions,
    declared: Option<&Contents>,
) -> Assembly {
    let images = moving(operations);
    // Rows on one position, directly or through symmetry, make one site, and
    // rows of one species add their occupancies: a pair of half atoms at
    // mirror images is one full atom at each. A row instead repeats its
    // site's atom when the listing is already expanded, and rows repeating
    // an atom of their site are read as `repeats` says.
    let (expanded, closed) = listing;
    let mut joining = Joining::new(expanded && closed, reading.repeats);
    let mut drafts = join_rows(
        rows,
        reading.occupancies,
        &images,
        options.site_tolerance,
        &mut joining,
    );
    let (placement, merges) = place_merging(
        &mut drafts,
        &mut joining,
        &images,
        operations,
        lattice,
        options,
        declared,
    );
    let Placement {
        sites,
        precisions,
        listed,
        overfull,
        open,
        far,
    } = placement;
    let (atoms, contents, multiplicity_mismatches) =
        expand(&sites, &listed, &precisions, operations);
    let (collisions, example) = collisions(lattice, &sites, &atoms);

    let mut diagnostics = Vec::new();
    report_joining(&joining, rows, reading, &merges.merged, &mut diagnostics);
    let far: Vec<String> = merges
        .far
        .into_iter()
        .chain(far.into_iter().flatten())
        .collect();
    let open: Vec<(bool, String)> = merges
        .open
        .into_iter()
        .chain(open.into_iter().flatten())
        .collect();
    report_placing(
        &far,
        &overfull,
        open,
        declared.is_some(),
        options.special_position_tolerance,
        &mut diagnostics,
    );
    if !multiplicity_mismatches.is_empty() {
        diagnostics.push(Diagnostic::new(
            DiagnosticKind::MultiplicityMismatch,
            format!(
                "{}: listed multiplicities differ from the orbits",
                some_of(&multiplicity_mismatches)
            ),
        ));
    }
    if let Some((a, b, d)) = example {
        diagnostics.push(Diagnostic::new(
            DiagnosticKind::CollidingAtoms,
            format!(
                "{collisions} pair(s) of atoms closer than {COLLISION_DISTANCE} Å, more than one full atom between them, such as {} and {}, {d:.3} Å apart",
                sites[atoms[a].site].label, sites[atoms[b].site].label
            ),
        ));
    }
    Assembly {
        sites,
        atoms,
        diagnostics,
        collisions,
        multiplicity_mismatches: multiplicity_mismatches.len(),
        listing,
        overfilling: joining.overfilling,
        contents,
    }
}

/// A row's species on its site, its occupancy read as `occupancies` says,
/// and the spread of that occupancy.
fn occupant(row: &Row, occupancies: Occupancies) -> (Occupant, Spread) {
    let width = match (occupancies, row.width) {
        (Occupancies::TimesWidth, Some(width)) => width,
        _ => Measured::exact(1.0),
    };
    let occupancy = row.occupancy;
    let occupant = Occupant {
        label: row.label.clone(),
        element: row.element,
        oxidation: row.oxidation,
        occupancy: occupancy.value * width.value,
        u_iso: row.u_iso,
    };
    // A product's uncertainty from its factors', to first order.
    let spread = Spread {
        variance: (occupancy.uncertainty * width.value).powi(2)
            + (occupancy.value * width.uncertainty).powi(2),
        precision: occupancy.precision() * width.value + occupancy.value * width.precision(),
    };
    (occupant, spread)
}

/// The rows joined into sites in the making: rows within `tolerance` of one
/// position, directly or through `images`, joined by `joining`'s rules, each
/// row's occupancy read as `occupancies` says.
fn join_rows<'r>(
    rows: &'r [Row],
    occupancies: Occupancies,
    images: &[&SymOp],
    tolerance: f64,
    joining: &mut Joining,
) -> Vec<Draft<'r>> {
    let mut drafts: Vec<Draft> = Vec::new();
    let mut grid = Grid::new(tolerance);
    for row in rows {
        let (occupant, spread) = occupant(row, occupancies);
        match grid.site_of(images, row.position) {
            Some((j, image)) => joining.add(&mut drafts[j], occupant, spread, image),
            None => {
                grid.insert(row.position);
                drafts.push(Draft {
                    row,
                    row_occupancies: vec![vec![occupant.occupancy]],
                    occupants: vec![occupant],
                    spreads: vec![spread],
                });
            }
        }
    }
    drafts
}

/// Sites merged once placed (see [`place_merging`]): each as its row's
/// label on the other's, and how those merged away were placed, as
/// [`Placement::open`] and [`Placement::far`] report it.
#[derive(Default)]
struct Merges {
    merged: Vec<String>,
    open: Vec<(bool, String)>,
    far: Vec<String>,
}

/// The sites of `drafts` placed (see [`place`]). Sites the file lists apart
/// can end on one position, up to symmetry, once on their special positions
/// (N1 and N1' of COD 7234017, both on (x, 2x, ¼)), or once written to the
/// decimals cifmi writes. Those are one site too, joined by `joining`'s
/// rules, and placed again as one, as reading what cifmi writes of them
/// would make them. Where placing moved no site and writing moves none, the
/// sites are where their rows were compared. How a site merged away was
/// placed stays reported.
fn place_merging(
    drafts: &mut Vec<Draft<'_>>,
    joining: &mut Joining,
    images: &[&SymOp],
    operations: &[SymOp],
    lattice: &Lattice,
    options: &CifOptions,
    declared: Option<&Contents>,
) -> (Placement, Merges) {
    let mut merges = Merges::default();
    loop {
        let mut placement = place(drafts, operations, lattice, options, declared);
        let moved = drafts.iter().zip(&placement.sites).any(|(draft, site)| {
            site.position != draft.row.position || !site.position.into_iter().all(reads_back)
        });
        let onto = if moved {
            on_one_position(&placement.sites, images, options)
        } else {
            Vec::new()
        };
        if onto.is_empty() {
            return (placement, merges);
        }
        for (k, j, image) in onto {
            merges.merged.push(format!(
                "{} on {}",
                drafts[k].row.label, drafts[j].row.label
            ));
            merges.open.extend(placement.open[k].take());
            merges.far.extend(placement.far[k].take());
            let occupants = std::mem::take(&mut drafts[k].occupants);
            let spreads = std::mem::take(&mut drafts[k].spreads);
            for (occupant, spread) in occupants.into_iter().zip(spreads) {
                joining.add(&mut drafts[j], occupant, spread, image);
            }
        }
        drafts.retain(|draft| !draft.occupants.is_empty());
    }
}

/// The atoms of the cell, each site's orbit under `operations`; the contents
/// they hold, each amount with its precision (`precisions`, by occupant);
/// and the sites whose orbits differ from what their rows list (`listed`),
/// as the report gives them.
fn expand(
    sites: &[Site],
    listed: &[Option<Listed>],
    precisions: &[Vec<f64>],
    operations: &[SymOp],
) -> (Vec<Atom>, Contents, Vec<String>) {
    let mut atoms = Vec::new();
    let mut contents = Contents::default();
    let mut mismatches = Vec::new();
    for (k, (site, listed)) in sites.iter().zip(listed).enumerate() {
        let images = orbit(operations, site.position);
        let size = images.len();
        atoms.extend(images.into_iter().map(|image| Atom {
            site: k,
            position: image,
        }));
        for (o, precision) in site.occupants.iter().zip(&precisions[k]) {
            add_amount(
                &mut contents,
                o.element.z(),
                (size as f64 * o.occupancy, size as f64 * precision),
            );
        }
        if let Some(entry) = listed.and_then(|listed| listed.mismatch(size, operations.len())) {
            mismatches.push(format!("{} ({entry})", site.label));
        }
    }
    (atoms, contents, mismatches)
}

/// Report how the rows were read into sites: rows read once as repeats of
/// their site's atom, modulated atoms' occupancies, and sites merged.
fn report_joining(
    joining: &Joining,
    rows: &[Row],
    reading: Reading,
    merged: &[String],
    diagnostics: &mut Vec<Diagnostic>,
) {
    if !joining.listed_again.is_empty() {
        diagnostics.push(Diagnostic::new(
            DiagnosticKind::RepeatedAtom,
            format!(
                "the listing is already expanded: {} repeat atoms at symmetry images; each atom is read once",
                some_of(&joining.listed_again)
            ),
        ));
    }
    if !joining.full_again.is_empty() {
        diagnostics.push(Diagnostic::new(
            DiagnosticKind::RepeatedAtom,
            format!(
                "{}: rows repeating a full atom of their site, which cannot hold two; each atom is read once",
                some_of(&joining.full_again)
            ),
        ));
    }
    let partly_present: Vec<String> = rows
        .iter()
        .filter(|row| row.width.is_some())
        .map(|row| row.label.clone())
        .collect();
    if !partly_present.is_empty() {
        let how = match reading.occupancies {
            Occupancies::Listed => "as listed",
            Occupancies::TimesWidth => {
                "as listed times the width, as the cell's declared contents hold them"
            }
        };
        diagnostics.push(Diagnostic::new(
            DiagnosticKind::IgnoredModulation,
            format!(
                "{}: atoms present over part of the modulation, by a crenel or sawtooth function; their occupancies are read {how}",
                some_of(&partly_present)
            ),
        ));
    }
    if reading.repeats == Repeats::ReadOnce {
        diagnostics.push(Diagnostic::new(
            DiagnosticKind::RepeatedAtom,
            format!(
                "{}: rows repeating a partly present atom of their site, occupancy and all, some filling it past 1 by more than three standard uncertainties; each atom is read once, as the cell's declared contents hold them",
                some_of(&joining.repeating)
            ),
        ));
    }
    if !merged.is_empty() {
        diagnostics.push(Diagnostic::new(
            DiagnosticKind::MergedSites,
            format!(
                "{}: sites listed apart that are on one position, up to symmetry, on their special positions or to the decimals cifmi writes; read as one site",
                some_of(merged)
            ),
        ));
    }
}

/// Report how the sites were placed: those listed `far` off the special
/// position the file places them on, at least `special_position_tolerance`
/// apart; those `overfull`; and those near a special position the file does
/// not place, left `open`, settled by the cell's declared contents
/// (`declared`, where the file declares them) or read by the precision of
/// their listed positions.
fn report_placing(
    far: &[String],
    overfull: &[(String, bool)],
    open: Vec<(bool, String)>,
    declared: bool,
    special_position_tolerance: f64,
    diagnostics: &mut Vec<Diagnostic>,
) {
    if !far.is_empty() {
        diagnostics.push(Diagnostic::new(
            DiagnosticKind::DeclaredSpecialPosition,
            format!(
                "{}: listed off the special position the file places them on, their images at least {} Å apart; read on it",
                some_of(far),
                special_position_tolerance
            ),
        ));
    }
    for (within, how) in [(false, ""), (true, ", within three standard uncertainties")] {
        let entries: Vec<String> = overfull
            .iter()
            .filter(|(_, w)| *w == within)
            .map(|(entry, _)| entry.clone())
            .collect();
        if !entries.is_empty() {
            diagnostics.push(Diagnostic::new(
                DiagnosticKind::OverfullSite,
                format!(
                    "{}: occupancies add up to more than 1{how}; scaled to a full site",
                    some_of(&entries)
                ),
            ));
        }
    }
    let (mut settled_by_contents, mut read_by_precision) = (Vec::new(), Vec::new());
    for (by_contents, entry) in open {
        if by_contents {
            settled_by_contents.push(entry);
        } else {
            read_by_precision.push(entry);
        }
    }
    if !settled_by_contents.is_empty() {
        diagnostics.push(Diagnostic::new(
            DiagnosticKind::AmbiguousSpecialPosition,
            format!(
                "partly occupied sites near a special position, which the file does not place on it or off it, settled by the cell's declared contents: {}",
                some_of(&settled_by_contents)
            ),
        ));
    }
    if !read_by_precision.is_empty() {
        let unsettled = if declared {
            " and the declared contents do not settle"
        } else {
            ""
        };
        diagnostics.push(Diagnostic::new(
            DiagnosticKind::AmbiguousSpecialPosition,
            format!(
                "partly occupied sites near a special position, which the file does not place on it or off it{unsettled}, read on it where their listed coordinates lie within their precision of it, else split around it: {}",
                some_of(&read_by_precision)
            ),
        ));
    }
}

/// Each site on the position of an earlier one, up to symmetry, with that
/// site and whether through an image. The positions are compared as cifmi
/// writes them, where reading the written text compares them, so that
/// rounding in a mean cannot put two sites the tolerance apart (S1 and Se1
/// of COD 1526224, 1e-4 apart on a three-fold axis) on one position in one
/// reading and apart in the other.
fn on_one_position(
    sites: &[Site],
    images: &[&SymOp],
    options: &CifOptions,
) -> Vec<(usize, usize, bool)> {
    let mut grid = Grid::new(options.site_tolerance);
    let (mut owners, mut onto) = (Vec::new(), Vec::new());
    for (k, site) in sites.iter().enumerate() {
        let position = read_back(&written(site.position), options.frac_tolerance);
        match grid.site_of(images, position) {
            Some((i, image)) => onto.push((k, owners[i], image)),
            None => {
                grid.insert(position);
                owners.push(k);
            }
        }
    }
    onto
}

/// Two sites whose occupancies add up to no more than 1 and this allowance
/// hold no more than one atom between them: their atoms closer than
/// [`COLLISION_DISTANCE`] are not counted.
const PAIR_OCCUPANCY_ALLOWANCE: f64 = 1e-3;

/// Pairs of atoms closer than `COLLISION_DISTANCE` whose sites hold more than
/// one full atom between them, with an example (indices, distance).
fn collisions(
    lattice: &Lattice,
    sites: &[Site],
    atoms: &[Atom],
) -> (usize, Option<(usize, usize, f64)>) {
    let total: Vec<f64> = sites
        .iter()
        .map(|s| s.occupants.iter().map(|o| o.occupancy).sum())
        .collect();
    // Bins at least as wide as the distance, measured across the cell's
    // planes, so close pairs lie in neighbouring bins.
    let bins = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
        .map(|hkl| ((lattice.d_spacing(hkl) / COLLISION_DISTANCE).floor() as i64).max(1));
    let key = |x: [f64; 3]| {
        [0, 1, 2].map(|a| ((x[a] * bins[a] as f64).floor() as i64).rem_euclid(bins[a]))
    };
    // The steps to a bin's neighbours on each axis, which reach each bin of
    // an axis once where it has fewer than three.
    let steps = bins.map(|n| match n {
        1 => 0..=0,
        2 => -1..=0,
        _ => -1..=1,
    });
    let mut cells: FxHashMap<[i64; 3], Vec<usize>> = FxHashMap::default();
    for (i, atom) in atoms.iter().enumerate() {
        cells.entry(key(atom.position)).or_default().push(i);
    }
    let mut count = 0;
    let mut example = None;
    let mut neighbours: Vec<[i64; 3]> = Vec::with_capacity(27);
    for (cell, members) in &cells {
        neighbours.clear();
        for dx in steps[0].clone() {
            for dy in steps[1].clone() {
                for dz in steps[2].clone() {
                    neighbours.push([
                        (cell[0] + dx).rem_euclid(bins[0]),
                        (cell[1] + dy).rem_euclid(bins[1]),
                        (cell[2] + dz).rem_euclid(bins[2]),
                    ]);
                }
            }
        }
        for n in &neighbours {
            let Some(others) = cells.get(n) else {
                continue;
            };
            for &i in members {
                for &j in others {
                    if j <= i {
                        continue;
                    }
                    let (a, b) = (&atoms[i], &atoms[j]);
                    if total[a.site] + total[b.site] <= 1.0 + PAIR_OCCUPANCY_ALLOWANCE {
                        continue;
                    }
                    let d = distance(lattice, a.position, b.position);
                    if d < COLLISION_DISTANCE {
                        count += 1;
                        if example.is_none_or(|(_, _, e)| d < e) {
                            example = Some((i, j, d));
                        }
                    }
                }
            }
        }
    }
    (count, example)
}

/// Whether some listed position lies at a symmetry image of another (the
/// listing is already expanded), and whether every image of every listed
/// position lies on one. A row within `tolerance` of an earlier row's
/// position adds no position, so its own images are not checked.
fn listing_fit(rows: &[Row], operations: &[SymOp], tolerance: f64) -> (bool, bool) {
    let mut grid = Grid::new(tolerance);
    for row in rows {
        if grid.first_match(row.position).is_none() {
            grid.insert(row.position);
        }
    }
    let (mut expanded, mut closed) = (false, true);
    for (i, &p) in grid.points.iter().enumerate() {
        for op in operations {
            match grid.first_match(op.apply(p)) {
                Some(j) if j != i => expanded = true,
                Some(_) => {}
                None => closed = false,
            }
        }
    }
    (expanded, closed)
}
