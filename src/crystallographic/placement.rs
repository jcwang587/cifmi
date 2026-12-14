//! Placement: each site's occupancies, scaled to a full site where they add
//! up to more than 1, and its position, on its special position or split
//! around it, by the rules of the design document (§6).

use super::extraction::{add_amount, nearness, off_by, Contents, Row};
use super::{significantly_overfull, COLLISION_DISTANCE, OCCUPANCY_ROUNDING};
use crate::lattice::Lattice;
use crate::options::CifOptions;
use crate::sites::{
    distance, orbit, site_symmetry_order, snap_to_special_position, snap_within, special_points,
};
use crate::structure::{Occupant, Site};
use crate::symop::SymOp;
use std::cell::OnceCell;
use std::cmp::Ordering;

/// How far an occupancy can lie from the one read: its variance, the square
/// of its standard uncertainty, and its precision (see
/// [`super::extraction::Measured::precision`]), of a sum of occupancies the
/// sums of theirs.
#[derive(Clone, Copy)]
pub(super) struct Spread {
    pub(super) variance: f64,
    pub(super) precision: f64,
}

impl std::ops::AddAssign for Spread {
    fn add_assign(&mut self, other: Spread) {
        self.variance += other.variance;
        self.precision += other.precision;
    }
}

/// A site in the making: its first row, the species the rows on its
/// position add up to, the spread of each species' occupancy, and the
/// occupancies of the rows each species adds up.
pub(super) struct Draft<'r> {
    pub(super) row: &'r Row,
    pub(super) occupants: Vec<Occupant>,
    pub(super) spreads: Vec<Spread>,
    pub(super) row_occupancies: Vec<Vec<f64>>,
}

/// What a site's row lists of its orbit.
#[derive(Clone, Copy)]
pub(super) enum Listed {
    /// Its multiplicity, the number of images.
    Multiplicity(usize),
    /// The order of its site symmetry, the number of operations over the
    /// multiplicity.
    Order(usize),
}

impl Listed {
    /// What `row` lists of its orbit in the multiplicity column (see
    /// [`multiplicity_column`]), read as orders where `orders`.
    fn in_column(row: &Row, orders: bool) -> Option<Listed> {
        multiplicity_column(row).map(|listed| {
            if orders {
                Listed::Order(listed)
            } else {
                Listed::Multiplicity(listed)
            }
        })
    }

    /// The order of site symmetry it gives among `operations` operations,
    /// where a site can have it.
    fn order(self, operations: usize) -> Option<usize> {
        match self {
            Listed::Multiplicity(m) => operations.is_multiple_of(m).then(|| operations / m),
            Listed::Order(o) => operations.is_multiple_of(o).then_some(o),
        }
    }

    /// How it differs from an orbit of `size` images among `operations`
    /// operations, or `None` where it fits: the multiplicity it lists or
    /// gives, or an order that gives none.
    pub(super) fn mismatch(self, size: usize, operations: usize) -> Option<String> {
        let multiplicity = match self {
            Listed::Multiplicity(m) => m,
            Listed::Order(o) if operations.is_multiple_of(o) => operations / o,
            Listed::Order(o) => return Some(format!("listed order {o}, orbit {size}")),
        };
        (multiplicity != size).then(|| format!("listed {multiplicity}, orbit {size}"))
    }
}

/// The sites as the reading places them, and what it reports.
pub(super) struct Placement {
    pub(super) sites: Vec<Site>,
    /// The precision of each site's occupancies, in the order of its
    /// occupants (see [`Spread`]).
    pub(super) precisions: Vec<Vec<f64>>,
    /// What each site's row lists of its orbit.
    pub(super) listed: Vec<Option<Listed>>,
    /// The report's entry for each site whose occupancies add up to more
    /// than 1, and whether by no more than three standard uncertainties.
    pub(super) overfull: Vec<(String, bool)>,
    /// For each site the file places neither on its special position nor off
    /// it, whether the declared contents settled it (else the distance), and
    /// the report's entry.
    pub(super) open: Vec<Option<(bool, String)>>,
    /// For each site the file places on a special position but lists off
    /// it, its images at least the special-position distance apart, the
    /// report's entry.
    pub(super) far: Vec<Option<String>>,
}

impl Placement {
    /// The sites where `prepared` reads them, each open site on its special
    /// position or split around it as the declared contents settle it
    /// (`by_contents`, one for each open site in order), else as the
    /// precision of its listed position does.
    fn new(prepared: Vec<Prepared>, by_contents: Vec<Option<bool>>) -> Self {
        let mut by_contents = by_contents.into_iter();
        let mut placement = Placement {
            sites: Vec::with_capacity(prepared.len()),
            precisions: Vec::with_capacity(prepared.len()),
            listed: Vec::with_capacity(prepared.len()),
            overfull: Vec::new(),
            open: Vec::with_capacity(prepared.len()),
            far: Vec::with_capacity(prepared.len()),
        };
        for p in prepared {
            let (position, open) = match p.position {
                Position::Settled(position) => (position, None),
                Position::Open {
                    exact,
                    snapped,
                    offset,
                    within_precision,
                } => {
                    let settled = by_contents.next().expect("one for each open site");
                    let on = settled.unwrap_or(within_precision);
                    let entry = format!(
                        "{} (occupancy {}, {offset:.3} Å from it) {}",
                        p.label,
                        p.total,
                        if on { "on it" } else { "split around it" }
                    );
                    let position = if on { snapped } else { exact };
                    (position, Some((settled.is_some(), entry)))
                }
            };
            placement.listed.push(p.listed);
            placement.precisions.push(p.precisions);
            placement.overfull.extend(p.overfull);
            placement.open.push(open);
            placement.far.push(p.far);
            placement.sites.push(Site {
                label: p.label,
                position,
                occupants: p.occupants,
            });
        }
        placement
    }
}

/// Each site placed by the rules of §6: its occupancies, scaled to a full
/// site where they add up to more than 1, and its position, on its
/// special position or split around it.
pub(super) fn place(
    drafts: &[Draft<'_>],
    operations: &[SymOp],
    lattice: &Lattice,
    options: &CifOptions,
    declared: Option<&Contents>,
) -> Placement {
    let stabilizers: Vec<Stabilizers> = drafts
        .iter()
        .map(|draft| Stabilizers::at(draft.row.position, operations, lattice, options))
        .collect();
    let column_holds_orders = column_holds_orders(drafts, &stabilizers, operations.len());
    let prepared: Vec<Prepared> = drafts
        .iter()
        .zip(stabilizers)
        .map(|(draft, stabilizers)| {
            prepare(
                draft,
                stabilizers,
                column_holds_orders,
                operations,
                lattice,
                options,
            )
        })
        .collect();
    let by_contents = settle_by_contents(&prepared, operations, declared);
    Placement::new(prepared, by_contents)
}

/// A site's exact position (images within the site tolerance merged onto
/// their mean) with its stabilizers: the operations fixing it there, to the
/// tolerance its orbit is expanded with, and those bringing an image within
/// the special-position distance, then within the collision distance. At
/// the wider site tolerance, an image that rounding leaves 1e-4 away would
/// count as the site itself while the orbit keeps it as a second atom.
#[derive(Clone, Copy)]
struct Stabilizers {
    exact: [f64; 3],
    /// The operations fixing it: the order of its site symmetry, at least 1.
    same: usize,
    /// The operations bringing an image within the special-position
    /// distance.
    near: usize,
    /// The operations bringing an image within the collision distance.
    close: usize,
}

impl Stabilizers {
    /// Those of a site listed at `position`.
    fn at(
        position: [f64; 3],
        operations: &[SymOp],
        lattice: &Lattice,
        options: &CifOptions,
    ) -> Self {
        let exact = snap_within(lattice, operations, position, options.site_tolerance);
        let within = |limit: f64| {
            operations
                .iter()
                .filter(|op| distance(lattice, exact, op.apply(exact)) < limit)
                .count()
        };
        Stabilizers {
            exact,
            same: site_symmetry_order(operations, exact).max(1),
            near: within(options.special_position_tolerance),
            close: within(COLLISION_DISTANCE),
        }
    }
}

/// The multiplicity column of a row: `_atom_site_site_symmetry_multiplicity`,
/// else `_atom_site_symmetry_multiplicity`, the name it replaces.
fn multiplicity_column(row: &Row) -> Option<usize> {
    row.site_multiplicity.or(row.multiplicity)
}

/// Whether the multiplicity column holds site-symmetry orders. SHELXL writes
/// the order there (1 for every general position): SHELXL-97 and -93 under
/// _atom_site_symmetry_multiplicity, some later versions under its current
/// name. The column is read as orders when that fits the sites whose
/// position settles their orbit (no image within the collision distance but
/// those fixing it) better than multiplicities do; a multiplicity is then
/// the group's order, `order`, over it.
fn column_holds_orders(drafts: &[Draft<'_>], stabilizers: &[Stabilizers], order: usize) -> bool {
    let (as_multiplicities, as_orders) = drafts
        .iter()
        .zip(stabilizers)
        .filter(|(_, s)| s.close == s.same)
        .filter_map(|(draft, s)| {
            multiplicity_column(draft.row).map(|listed| (listed, order / s.same))
        })
        .fold((0, 0), |(m, o), (listed, orbit)| {
            (
                m + usize::from(listed == orbit),
                o + usize::from(listed.checked_mul(orbit) == Some(order)),
            )
        });
    as_orders > as_multiplicities
}

/// Where a site is read: settled by the rules of §6, or left open between
/// the special position and the split around it, for the cell's declared
/// contents and then the precision of its listed position to settle.
#[derive(Clone, Copy)]
enum Position {
    Settled([f64; 3]),
    Open {
        exact: [f64; 3],
        snapped: [f64; 3],
        /// How far the special position lies, in Å, for the report.
        offset: f64,
        /// Whether the listed position is on the special position to its
        /// precision: no coordinate further from it than its own.
        within_precision: bool,
    },
}

/// A site ready to place: its occupants, their occupancies scaled to a full
/// site where they add up to more than 1, the precision of each, and their
/// total, at most 1; what its row lists of its orbit; where it is read; and
/// its entries in the report (see [`Placement`]).
struct Prepared {
    label: String,
    occupants: Vec<Occupant>,
    precisions: Vec<f64>,
    total: f64,
    listed: Option<Listed>,
    position: Position,
    overfull: Option<(String, bool)>,
    far: Option<String>,
}

/// `draft` ready to place, its row's multiplicity column read as orders
/// where `column_holds_orders`.
fn prepare(
    draft: &Draft<'_>,
    stabilizers: Stabilizers,
    column_holds_orders: bool,
    operations: &[SymOp],
    lattice: &Lattice,
    options: &CifOptions,
) -> Prepared {
    let label = draft.row.label.clone();
    let mut occupants = draft.occupants.clone();
    let mut precisions: Vec<f64> = draft.spreads.iter().map(|s| s.precision).collect();
    let total: f64 = occupants.iter().map(|o| o.occupancy).sum();
    let mut overfull = None;
    // The rounding allowance applies to the sum of fractions. An
    // individual occupancy above 1 cannot be written, even by rounding.
    if total > 1.0 + OCCUPANCY_ROUNDING || occupants.iter().any(|o| o.occupancy > 1.0) {
        if total > 1.0 + OCCUPANCY_ROUNDING {
            let uncertainty = draft.spreads.iter().map(|s| s.variance).sum::<f64>().sqrt();
            let allowed = !significantly_overfull(total, uncertainty);
            overfull = Some((format!("{label} ({total:.4})"), allowed));
        }
        for (o, precision) in occupants.iter_mut().zip(&mut precisions) {
            o.occupancy /= total;
            *precision /= total;
        }
    }
    let total = total.min(1.0);
    let listed = Listed::in_column(draft.row, column_holds_orders);
    let (position, far) = position(
        draft.row,
        stabilizers,
        total,
        listed,
        operations,
        lattice,
        options,
    );
    Prepared {
        label,
        occupants,
        precisions,
        total,
        listed: listed.or_else(|| draft.row.site_symmetry_order.map(Listed::Order)),
        position,
        overfull,
        far,
    }
}

/// Where the site of `row`, whose occupancies add up to `total`, is read,
/// and the report's entry where the file places it on a special position
/// but lists it off it, its images at least the special-position distance
/// apart.
///
/// Images within the site tolerance are one atom: the site moves onto their
/// mean, so they coincide exactly. Images farther apart are placed by the
/// file's own word on the site, as the CIF dictionary defines it: its
/// site-symmetry order or multiplicity (`listed`), on the nearest point
/// whose site symmetry has that order and whose images lie within the
/// collision distance (images closer than that cannot be separate full
/// atoms), then a special-position constraint among its refinement flags
/// (on a special position) or a negative disorder group (disordered about
/// one). No reading stands that keeps images within the special-position
/// distance apart while they hold more than one atom: there the site is one
/// atom on its special position. A site the file says nothing of stays open
/// for the declared contents, then the precision of its listed position.
fn position(
    row: &Row,
    stabilizers: Stabilizers,
    total: f64,
    listed: Option<Listed>,
    operations: &[SymOp],
    lattice: &Lattice,
    options: &CifOptions,
) -> (Position, Option<String>) {
    let Stabilizers {
        exact, same, near, ..
    } = stabilizers;
    let snapped = (near > same).then(|| {
        snap_to_special_position(
            lattice,
            operations,
            exact,
            options.special_position_tolerance,
        )
    });
    // Whether `close` images of the site within the special-position
    // distance of where it is read, itself among them, hold more than one
    // atom. Read where it is listed, `near` operations bring such an image,
    // `same` of them for each. Read on another point, its orbit there tells.
    let too_many = |close: usize| total * close as f64 > 1.0 + OCCUPANCY_ROUNDING;
    let crowded_here = too_many(near / same);
    let crowded = |position: [f64; 3]| {
        too_many(
            orbit(operations, position)
                .into_iter()
                .filter(|image| {
                    distance(lattice, position, *image) < options.special_position_tolerance
                })
                .count(),
        )
    };
    // Where the file's word puts the site: the nearest point of a special
    // position whose order it accepts and where the site keeps no images
    // too close together, with whether it takes images at least the
    // special-position distance away to give that point.
    let points = OnceCell::new();
    let on_site_symmetry = |wanted: &dyn Fn(usize) -> bool| {
        points
            .get_or_init(|| special_points(lattice, operations, exact, COLLISION_DISTANCE))
            .iter()
            .find(|point| wanted(point.order) && !crowded(point.position))
            .map(|point| {
                (
                    point.position,
                    point.reach >= options.special_position_tolerance,
                )
            })
    };
    let by_order = |wanted: usize| match wanted.cmp(&same) {
        Ordering::Equal => (!crowded_here).then_some((exact, false)),
        Ordering::Greater => on_site_symmetry(&|order| order == wanted),
        Ordering::Less => None,
    };
    // A special-position constraint on a site at a general position puts
    // it on the special position its images within the special-position
    // distance give, or failing those, the nearest one. With a negative
    // disorder group as well, the two say nothing of it. A negative group
    // keeps the site split, alone or beside a constraint that the site's
    // own images already meet.
    let constrained = row.constrained && same == 1;
    let by_flags = || match (constrained, row.disordered, snapped) {
        (true, false, Some(snapped)) => Some((snapped, false)),
        (true, false, None) => on_site_symmetry(&|order| order > 1),
        (false, true, _) if !crowded_here => Some((exact, false)),
        _ => None,
    };
    let by_word = [
        row.site_symmetry_order,
        listed.and_then(|listed| listed.order(operations.len())),
    ]
    .into_iter()
    .flatten()
    .find_map(by_order)
    .or_else(by_flags);
    match (by_word, snapped) {
        (Some((position, far)), _) => (
            Position::Settled(position),
            far.then(|| {
                format!(
                    "{} ({:.3} Å from it)",
                    row.label,
                    distance(lattice, exact, position)
                )
            }),
        ),
        (None, Some(snapped)) if crowded_here => (Position::Settled(snapped), None),
        (None, Some(snapped)) => (
            Position::Open {
                exact,
                snapped,
                offset: distance(lattice, exact, snapped),
                within_precision: (0..3).all(|a| {
                    let d = snapped[a] - exact[a];
                    (d - d.round()).abs() <= row.position_precision[a]
                }),
            },
            None,
        ),
        (None, None) => (Position::Settled(exact), None),
    }
}

/// Which open sites the cell's declared contents settle (see
/// [`settle_open_sites`]), the contents of the sites settled counted in;
/// none without declared contents.
fn settle_by_contents(
    prepared: &[Prepared],
    operations: &[SymOp],
    declared: Option<&Contents>,
) -> Vec<Option<bool>> {
    let open = prepared
        .iter()
        .filter(|p| matches!(p.position, Position::Open { .. }))
        .count();
    let Some(declared) = declared.filter(|_| open > 0) else {
        return vec![None; open];
    };
    let mut settled = Contents::default();
    let mut open_sites = Vec::with_capacity(open);
    for p in prepared {
        match p.position {
            Position::Settled(position) => {
                for (z, amount) in site_contents(p, operations, position) {
                    add_amount(&mut settled, z, amount);
                }
            }
            Position::Open {
                exact,
                snapped,
                within_precision,
                ..
            } => open_sites.push(OpenSite {
                on_by_precision: within_precision,
                split: site_contents(p, operations, exact),
                on: site_contents(p, operations, snapped),
            }),
        }
    }
    settle_open_sites(&open_sites, &settled, declared)
}

/// What the site `p` adds to the cell read at `position`: each occupant's
/// amount by atomic number, with its precision.
fn site_contents(p: &Prepared, operations: &[SymOp], position: [f64; 3]) -> Vec<(u8, (f64, f64))> {
    let size = orbit(operations, position).len() as f64;
    p.occupants
        .iter()
        .zip(&p.precisions)
        .map(|(o, precision)| (o.element.z(), (size * o.occupancy, size * precision)))
        .collect()
}

/// A partly occupied site near a special position that the file does not
/// place: what it adds to the cell, by atomic number with its precision,
/// read on the position (`on`) or split around it (`split`), and which way
/// the precision of its listed position reads it.
struct OpenSite {
    on_by_precision: bool,
    split: Vec<(u8, (f64, f64))>,
    on: Vec<(u8, (f64, f64))>,
}

/// Open sites settled jointly by the declared contents, at most.
const JOINT_LIMIT: usize = 16;

/// Which open sites the cell's declared contents settle: `Some(on)` where
/// the combinations of readings nearest the declared amounts of the
/// elements involved, of those that agree with them (see
/// [`super::extraction::departure`], the settled sites' contents `settled`
/// included), agree on the site; `None` where no combination agrees or the
/// nearest disagree. Up to [`JOINT_LIMIT`] sites are settled jointly (see
/// [`settled_jointly`]); beyond that each site is settled alone, the others
/// read by the precision of their listed positions, and the sites so
/// settled stand only where together they agree with the declared amounts
/// at least as nearly as the precision's reading (see [`settled_alone`]).
fn settle_open_sites(
    sites: &[OpenSite],
    settled: &Contents,
    declared: &Contents,
) -> Vec<Option<bool>> {
    let mut involved: Vec<u8> = sites
        .iter()
        .flat_map(|s| s.split.iter().chain(&s.on).map(|c| c.0))
        .collect();
    involved.sort_unstable();
    involved.dedup();
    // How near the declared contents of the elements involved the cell
    // comes with each open site read as `on` says (see [`nearness`]).
    let nearness_with = |on: &dyn Fn(usize) -> bool| {
        let departure = involved.iter().try_fold(0.0, |sum, z| {
            let (mut have, mut spread) = settled.get(z).copied().unwrap_or_default();
            for (i, site) in sites.iter().enumerate() {
                let contents = if on(i) { &site.on } else { &site.split };
                for (element, (amount, precision)) in contents {
                    if element == z {
                        have += amount;
                        spread += precision;
                    }
                }
            }
            let off = off_by((have, spread), declared.get(z).copied().unwrap_or_default())?;
            Some(sum + off)
        });
        nearness(departure)
    };
    if sites.len() <= JOINT_LIMIT {
        settled_jointly(sites.len(), nearness_with)
    } else {
        settled_alone(sites, nearness_with)
    }
}

/// Each of `n` open sites as every combination of readings nearest the
/// declared amounts reads it, where they agree on it and agree with the
/// declared amounts; `nearness_with` gives how near a combination comes.
fn settled_jointly(
    n: usize,
    nearness_with: impl Fn(&dyn Fn(usize) -> bool) -> u64,
) -> Vec<Option<bool>> {
    let keys: Vec<u64> = (0..1u32 << n)
        .map(|mask| nearness_with(&|i| mask >> i & 1 == 1))
        .collect();
    let nearest = keys.iter().copied().min().unwrap_or(u64::MAX);
    let fitting: Vec<u32> = (0..1u32 << n)
        .filter(|&mask| nearest != u64::MAX && keys[mask as usize] == nearest)
        .collect();
    (0..n)
        .map(|i| {
            let first = fitting.first()? >> i & 1;
            fitting
                .iter()
                .all(|mask| mask >> i & 1 == first)
                .then_some(first == 1)
        })
        .collect()
}

/// Each site settled alone, the others read by the precision of their
/// listed positions, where the sites so settled together agree with the
/// declared amounts at least as nearly as the precision's reading;
/// `nearness_with` gives how near a combination comes.
fn settled_alone(
    sites: &[OpenSite],
    nearness_with: impl Fn(&dyn Fn(usize) -> bool) -> u64,
) -> Vec<Option<bool>> {
    let n = sites.len();
    let alone: Vec<Option<bool>> = (0..n)
        .map(|i| {
            let key = |on_i: bool| {
                nearness_with(&|j| {
                    if j == i {
                        on_i
                    } else {
                        sites[j].on_by_precision
                    }
                })
            };
            let (on, split) = (key(true), key(false));
            (on != split).then_some(on < split)
        })
        .collect();
    let together = nearness_with(&|j| alone[j].unwrap_or(sites[j].on_by_precision));
    let by_precision = nearness_with(&|j| sites[j].on_by_precision);
    if together != u64::MAX && together <= by_precision {
        alone
    } else {
        vec![None; n]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A site of the element `z` near a special position: a full atom split
    /// around it, or half an atom on it.
    fn open_site(z: u8) -> OpenSite {
        OpenSite {
            on_by_precision: false,
            split: vec![(z, (1.0, 0.01))],
            on: vec![(z, (0.5, 0.005))],
        }
    }

    fn contents(amounts: &[(u8, f64)]) -> Contents {
        amounts
            .iter()
            .map(|&(z, amount)| (z, (amount, 0.0)))
            .collect()
    }

    #[test]
    fn sites_settled_alone_stand_only_where_they_agree_together() {
        // Beyond the joint limit, each sodium site alone comes nearer the
        // declared 16.6 on its position, but the 17 on theirs hold 8.5: none
        // is settled by the declared contents.
        let sodium: Vec<OpenSite> = (0..=JOINT_LIMIT).map(|_| open_site(11)).collect();
        assert_eq!(
            settle_open_sites(&sodium, &Contents::default(), &contents(&[(11, 16.6)])),
            vec![None; JOINT_LIMIT + 1]
        );
        // Where the sites settled alone agree together, they stand: here
        // the potassium site, on its position.
        let mut mixed: Vec<OpenSite> = (0..JOINT_LIMIT).map(|_| open_site(11)).collect();
        mixed.push(open_site(19));
        let mut expected = vec![None; JOINT_LIMIT];
        expected.push(Some(true));
        assert_eq!(
            settle_open_sites(
                &mixed,
                &Contents::default(),
                &contents(&[(11, 16.0), (19, 0.5)])
            ),
            expected
        );
    }
}
