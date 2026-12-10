//! cifmi's reading of a CIF: standard syntax, checked symmetry, sites
//! snapped onto their special positions. It goes in the stages of the
//! design document (§5): [`extraction`] of the cell, the declared contents
//! and the atom rows; the operations, from [`crate::symmetry`], and the
//! [`setting`], the cell with their symmetry and the setting a space-group
//! name leaves open; and [`expansion`] of the rows into sites, which
//! [`placement`] puts on their special positions, and into the atoms of the
//! cell. The design document (§6) states every rule.

mod expansion;
mod extraction;
mod placement;
mod setting;

pub(crate) use extraction::cell_lattice;
pub(crate) use setting::cell_with_symmetry;

use crate::document::{self, Block};
use crate::lattice::Lattice;
use crate::options::CifOptions;
use crate::structure::{CellParameters, Diagnostic, DiagnosticKind, Structure, SymmetrySource};
use crate::symmetry::{self, Source};
use crate::symop::SymOp;
use crate::Error;
use expansion::{assemble, Assembly};
use extraction::{extract, Extracted, CARTESIAN, FRACT};
use setting::{settle, symmetric_cell};

/// Atoms closer than this, in Å, collide unless their sites' occupancies
/// allow only one of them at a time.
const COLLISION_DISTANCE: f64 = 0.5;

/// A site's occupancies may add up to this much above 1 from rounding; a
/// site fuller than that is overfull.
pub(crate) const OCCUPANCY_ROUNDING: f64 = 1e-6;

/// A difference of more than this many standard uncertainties is
/// significant, the CIF dictionary's measure.
const SIGNIFICANT_UNCERTAINTIES: f64 = 3.0;

/// Whether occupancies adding up to `total`, with the standard uncertainty
/// `uncertainty`, fill a site more than the CIF dictionary allows: past 1 by
/// more than three standard uncertainties, and by more than rounding.
fn significantly_overfull(total: f64, uncertainty: f64) -> bool {
    total - 1.0 > OCCUPANCY_ROUNDING.max(SIGNIFICANT_UNCERTAINTIES * uncertainty)
}

/// A report names this many of its items at most, then how many more.
const REPORTED_ITEMS: usize = 5;

/// Up to [`REPORTED_ITEMS`] of `items`, and how many more.
fn some_of(items: &[String]) -> String {
    let shown = items
        .iter()
        .take(REPORTED_ITEMS)
        .cloned()
        .collect::<Vec<_>>()
        .join(", ");
    match items.len() {
        n if n > REPORTED_ITEMS => format!("{shown} and {} more", n - REPORTED_ITEMS),
        _ => shown,
    }
}

/// Read the first structure in CIF text: the named block, or else the first
/// block listing atom positions that yields a structure.
pub(crate) fn read(text: &str, options: &CifOptions) -> Result<Structure, Error> {
    let blocks = document::parse(text)?;
    let mut first_error = None;
    for block in &blocks {
        let wanted = match &options.block {
            Some(name) => block.name.eq_ignore_ascii_case(name),
            None => block.has(FRACT[0]) || block.has(CARTESIAN[0]),
        };
        if !wanted {
            continue;
        }
        match structure(block, options) {
            Ok(structure) => return Ok(structure),
            Err(e) => {
                first_error.get_or_insert(e);
            }
        }
    }
    Err(first_error.unwrap_or_else(|| match &options.block {
        Some(name) => Error::cif(format!("no data block named {name:?}")),
        None => Error::cif(
            "no data block lists atom positions (_atom_site_fract_x or _atom_site_Cartn_x)",
        ),
    }))
}

fn structure(block: &Block<'_>, options: &CifOptions) -> Result<Structure, Error> {
    if block.names().any(|k| k.starts_with("_cell_subsystem")) {
        return Err(Error::cif(
            "composite structures are not supported: their subsystems have cells of their own",
        ));
    }
    let mut diagnostics = block.diagnostics.clone();
    if block.names().any(|k| {
        k.starts_with("_cell_modulation_dimension")
            || k.starts_with("_cell_wave_vector")
            || k.starts_with("_space_group_symop_ssg")
    }) {
        diagnostics.push(Diagnostic::new(
            DiagnosticKind::IgnoredModulation,
            "a modulated structure: its average structure is read, without the modulation",
        ));
    }
    if block.names().any(|k| {
        k.starts_with("_space_group_symop_magn_operation") || k.starts_with("_atom_site_moment")
    }) {
        diagnostics.push(Diagnostic::new(
            DiagnosticKind::IgnoredMagnetism,
            "a magnetic structure: its atoms are read, without their magnetic moments or the operations' time reversal",
        ));
    }
    let extracted = extract(block, options, &mut diagnostics)?;
    let space_group = symmetry::names(block);
    let written = &extracted.cell;
    let fits = |operations: &[SymOp]| symmetric_cell(operations, &written.parameters).is_ok();
    let (operations, symmetry_source, settled) =
        match symmetry::resolve(block, fits, &mut diagnostics)? {
            Source::Listed { tag, operations } => {
                let cell = cell_with_symmetry(&operations, &written.parameters)?;
                let lattice = cell_lattice(&cell)?;
                let settled = Settled::new(cell, lattice, &operations, &extracted, options);
                let source = SymmetrySource::Listed { tag: tag.into() };
                (operations, source, settled)
            }
            Source::Named {
                tag,
                value,
                candidates,
            } => {
                let (operations, settled) = settle(
                    &extracted,
                    options,
                    tag,
                    &value,
                    candidates,
                    &mut diagnostics,
                )?;
                let source = SymmetrySource::Table {
                    tag: tag.into(),
                    value,
                };
                (operations, source, settled)
            }
            Source::Unspecified => {
                diagnostics.push(Diagnostic::new(
                    DiagnosticKind::NoSymmetry,
                    "no symmetry operations, space-group name or number; read as P1",
                ));
                let operations = vec![SymOp::IDENTITY];
                let settled = Settled::new(
                    written.parameters,
                    extracted.lattice,
                    &operations,
                    &extracted,
                    options,
                );
                (operations, SymmetrySource::P1, settled)
            }
        };
    let Settled {
        cell,
        lattice,
        assembly,
    } = settled;
    let changes = written.changes(&cell);
    if !changes.is_empty() {
        diagnostics.push(Diagnostic::new(
            DiagnosticKind::CellSymmetryMismatch,
            format!(
                "the cell departs from the symmetry of its operations by more than its precision; read with the symmetry: {}",
                changes.join(", ")
            ),
        ));
    }
    diagnostics.extend(assembly.diagnostics);
    Ok(Structure {
        name: block.name.to_string(),
        cell,
        lattice,
        space_group,
        symmetry_source,
        sites: assembly.sites,
        operations,
        atoms: assembly.atoms,
        diagnostics,
    })
}

/// A cell with the symmetry of the operations read, its lattice, and the
/// atoms assembled in it.
struct Settled {
    cell: CellParameters,
    lattice: Lattice,
    assembly: Assembly,
}

impl Settled {
    /// The rows of `extracted` assembled with `operations` in `cell`, whose
    /// lattice is `lattice`.
    fn new(
        cell: CellParameters,
        lattice: Lattice,
        operations: &[SymOp],
        extracted: &Extracted,
        options: &CifOptions,
    ) -> Self {
        let assembly = assemble(
            &extracted.rows,
            operations,
            &lattice,
            options,
            extracted.declared.as_ref(),
        );
        Settled {
            cell,
            lattice,
            assembly,
        }
    }
}
