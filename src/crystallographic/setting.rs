//! The setting: the cell with the symmetry of the operations read, and the
//! setting a space-group name leaves open, settled by the cell and the
//! atoms (design document §6).

use super::extraction::{cell_lattice, departure, nearness, parameters, Extracted};
use super::Settled;
use crate::options::CifOptions;
use crate::structure::{CellParameters, Diagnostic, DiagnosticKind};
use crate::symmetry::Candidate;
use crate::symop::SymOp;
use crate::Error;

/// A cell has the symmetry of a group of operations where its mean over
/// them (see [`symmetric_cell`]) differs from it by no more than this in
/// each length, relative, and [`CELL_ANGLE_TOLERANCE`] in each angle, the
/// established crystallographic default.
const CELL_LENGTH_TOLERANCE: f64 = 0.01;
/// See [`CELL_LENGTH_TOLERANCE`]: degrees.
const CELL_ANGLE_TOLERANCE: f64 = 1.0;
/// A parameter of the mean cell within this of the cell's own, relative, is
/// the cell's own, off by the arithmetic's rounding.
const CELL_ROUNDING: f64 = 1e-9;

/// The cell with the symmetry of `operations` (see [`symmetric_cell`]), or
/// the error that it does not have it.
pub(crate) fn cell_with_symmetry(
    operations: &[SymOp],
    cell: &CellParameters,
) -> Result<CellParameters, Error> {
    symmetric_cell(operations, cell).map_err(|reason| {
        Error::cif(format!(
            "the cell does not have the symmetry of its operations: {reason}"
        ))
    })
}

/// The cell with the symmetry of `operations`: the mean of its metric G over
/// their rotations R, (1/n) Σ RᵀGR, which leaves a cell with the symmetry
/// as it is. A parameter the mean changes by no more than the arithmetic's
/// rounding keeps the cell's value. A cell further from the mean than 1 %
/// in a length or 1° in an angle does not have the symmetry: an error, with
/// the reason.
pub(super) fn symmetric_cell(
    operations: &[SymOp],
    cell: &CellParameters,
) -> Result<CellParameters, String> {
    let given = parameters(cell);
    let [a, b, c] = [given[0], given[1], given[2]];
    let [cos_alpha, cos_beta, cos_gamma] =
        [given[3], given[4], given[5]].map(|x| x.to_radians().cos());
    let g = [
        [a * a, a * b * cos_gamma, a * c * cos_beta],
        [a * b * cos_gamma, b * b, b * c * cos_alpha],
        [a * c * cos_beta, b * c * cos_alpha, c * c],
    ];
    let mut mean = [[0.0; 3]; 3];
    for op in operations {
        let r = op.rotation;
        for (i, row) in mean.iter_mut().enumerate() {
            for (j, entry) in row.iter_mut().enumerate() {
                for k in 0..3 {
                    for l in 0..3 {
                        *entry += f64::from(r[k][i]) * g[k][l] * f64::from(r[l][j]);
                    }
                }
            }
        }
    }
    let n = operations.len().max(1) as f64;
    let lengths = [0, 1, 2].map(|i| (mean[i][i] / n).sqrt());
    let angle = |i: usize, j: usize| {
        (mean[i][j] / n / (lengths[i] * lengths[j]))
            .clamp(-1.0, 1.0)
            .acos()
            .to_degrees()
    };
    let means = [
        lengths[0],
        lengths[1],
        lengths[2],
        angle(1, 2),
        angle(0, 2),
        angle(0, 1),
    ];
    let names = ["a", "b", "c", "α", "β", "γ"];
    for k in 0..6 {
        let (far, unit) = if k < 3 {
            (
                1.0 - given[k].min(means[k]) / given[k].max(means[k]) > CELL_LENGTH_TOLERANCE,
                " Å",
            )
        } else {
            ((given[k] - means[k]).abs() > CELL_ANGLE_TOLERANCE, "°")
        };
        if far || !means[k].is_finite() {
            return Err(format!(
                "{} is {}{unit}, where the symmetry makes it {:.4}{unit}",
                names[k], given[k], means[k]
            ));
        }
    }
    let read = |k: usize| {
        if (means[k] - given[k]).abs() <= CELL_ROUNDING * given[k].abs() {
            given[k]
        } else {
            means[k]
        }
    };
    Ok(CellParameters {
        a: read(0),
        b: read(1),
        c: read(2),
        alpha: read(3),
        beta: read(4),
        gamma: read(5),
    })
}

// ---------------------------------------------------------------------------
// Settings the file leaves open.

/// How a setting fits the cell and the atoms (see [`settle`]), compared
/// field by field in this order, the least first.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Fit {
    /// The listing is already expanded, but the setting does not map it onto
    /// itself: some listed position lies at an image of another, but not
    /// every image of every listed position on one (see
    /// [`Assembly::listing`](super::expansion::Assembly::listing)).
    partly_expanded: bool,
    /// The listing is not the setting's own expansion: no listed position
    /// lies at an image of another, or not every image on one.
    not_expanded: bool,
    /// Pairs of atoms on top of each other.
    collisions: usize,
    /// Sites whose orbits differ from what their rows list.
    multiplicity_mismatches: usize,
    /// How near the cell's declared contents the atoms come (see
    /// [`nearness`]), `u64::MAX` where they do not agree with them or the
    /// file declares none.
    nearness: u64,
    /// The cell departs from the setting's symmetry by more than its
    /// precision.
    cell_departs: bool,
    /// The file does not name the setting.
    unnamed: bool,
    /// The setting is not the reference setting.
    not_reference: bool,
    /// The setting's place among those the cell fits, in the table's order.
    index: usize,
}

impl Fit {
    /// How `candidate`, the `index`th setting the cell fits, fits the cell
    /// and the atoms `settled` holds.
    fn of(index: usize, candidate: &Candidate, settled: &Settled, extracted: &Extracted) -> Self {
        let (expanded, closed) = settled.assembly.listing;
        let nearness = extracted.declared.as_ref().map_or(u64::MAX, |declared| {
            nearness(departure(&settled.assembly.contents, declared))
        });
        Fit {
            partly_expanded: expanded && !closed,
            not_expanded: !(expanded && closed),
            collisions: settled.assembly.collisions,
            multiplicity_mismatches: settled.assembly.multiplicity_mismatches,
            nearness,
            cell_departs: !extracted.cell.changes(&settled.cell).is_empty(),
            unnamed: !candidate.explicit,
            not_reference: !candidate.setting.reference,
            index,
        }
    }

    /// Why a setting that fits this way is read before one that fits as
    /// `other` does, for the report.
    fn reason_over(&self, other: &Fit) -> &'static str {
        if self.partly_expanded != other.partly_expanded {
            "the others do not map the already expanded listing onto itself"
        } else if self.not_expanded != other.not_expanded {
            "the listing is already expanded and only this setting maps it onto itself"
        } else if self.collisions != other.collisions {
            "the others put atoms on top of each other"
        } else if self.multiplicity_mismatches != other.multiplicity_mismatches {
            "its orbits match the listed multiplicities"
        } else if self.nearness != other.nearness && other.nearness == u64::MAX {
            "it holds the cell's declared contents"
        } else if self.nearness != other.nearness {
            "it comes nearer the cell's declared contents"
        } else if self.cell_departs != other.cell_departs {
            "the cell has its symmetry to the cell's precision"
        } else if self.unnamed != other.unnamed {
            "the file names it"
        } else if self.not_reference != other.not_reference {
            "it is the reference setting"
        } else {
            "it comes first in the table"
        }
    }
}

/// The settings among `candidates` whose symmetry the cell has, each with
/// the cell with that symmetry (see [`symmetric_cell`]); an error, with the
/// first reason, where it has the symmetry of none.
fn fitting(
    candidates: Vec<Candidate>,
    cell: &CellParameters,
    tag: &str,
    value: &str,
) -> Result<Vec<(Candidate, CellParameters)>, Error> {
    let mut fitting = Vec::with_capacity(candidates.len());
    let mut misfit = None;
    for candidate in candidates {
        match symmetric_cell(&candidate.operations, cell) {
            Ok(cell) => fitting.push((candidate, cell)),
            Err(reason) => {
                misfit.get_or_insert(reason);
            }
        }
    }
    if fitting.is_empty() {
        let reason = misfit.expect("a setting is named");
        return Err(Error::cif(format!(
            "the cell does not have the symmetry of {tag} {value:?}: {reason}"
        )));
    }
    Ok(fitting)
}

/// Pick, among the settings the space-group names admit, the one the cell
/// and the atoms fit, with its operations: the cell must have the symmetry
/// of the setting (see [`symmetric_cell`]); then a listing already expanded
/// fits only its own setting; otherwise the setting with no atoms on top of
/// each other and orbits matching the listed multiplicities; then the one
/// nearest the cell's declared contents (the formula times Z) of those that
/// agree with them (see [`departure`]); then the one whose symmetry the cell
/// has to its precision, the one the file names (by Hall symbol or with its
/// origin choice or axes), and the reference setting (see [`Fit`]). A
/// choice among several is reported.
pub(super) fn settle(
    extracted: &Extracted,
    options: &CifOptions,
    tag: &str,
    value: &str,
    candidates: Vec<Candidate>,
    diagnostics: &mut Vec<Diagnostic>,
) -> Result<(Vec<SymOp>, Settled), Error> {
    let names: Vec<&str> = candidates.iter().map(|c| c.setting.name).collect();
    let fitting = fitting(candidates, &extracted.cell.parameters, tag, value)?;
    let others_misfit = fitting.len() < names.len();
    let mut fits = Vec::with_capacity(fitting.len());
    for (index, (candidate, cell)) in fitting.into_iter().enumerate() {
        let lattice = cell_lattice(&cell)?;
        let settled = Settled::new(cell, lattice, &candidate.operations, extracted, options);
        let fit = Fit::of(index, &candidate, &settled, extracted);
        fits.push((fit, candidate, settled));
    }
    fits.sort_by_key(|(fit, ..)| *fit);
    let mut fits = fits.into_iter();
    let (best, candidate, settled) = fits.next().expect("a setting fits the cell");
    let reason = match fits.next() {
        None if !others_misfit => return Ok((candidate.operations, settled)),
        None => "the cell does not have the symmetry of the others",
        Some((runner_up, ..)) => best.reason_over(&runner_up),
    };
    diagnostics.push(Diagnostic::new(
        DiagnosticKind::SettingChosen,
        format!(
            "{tag} {value:?} admits the settings {}; {} is read: {reason}",
            names.join(", "),
            candidate.setting.name
        ),
    ));
    Ok((candidate.operations, settled))
}
