//! cifmi's reading of a CIF: standard syntax, checked symmetry, sites
//! snapped onto their special positions. The design document (§6) states
//! every rule.

use crate::document::{self, Block, Column};
use crate::element::Element;
use crate::lattice::Lattice;
use crate::lexer::Value;
use crate::options::CifOptions;
use crate::sites::{
    length, moving, orbit, site_symmetry_order, snap_thirds, snap_to_special_position, snap_within,
    special_points, Grid,
};
use crate::structure::{
    Atom, CellParameters, Diagnostic, DiagnosticKind, Occupant, Site, Structure, SymmetrySource,
};
use crate::symmetry::{self, Candidate, Source};
use crate::symop::SymOp;
use crate::writer::{read_back, reads_back, written};
use crate::Error;
use rustc_hash::FxHashMap;
use std::cell::OnceCell;
use std::cmp::Ordering;
use std::f64::consts::PI;

const FRACT: [&str; 3] = [
    "_atom_site_fract_x",
    "_atom_site_fract_y",
    "_atom_site_fract_z",
];
const CARTESIAN: [&str; 3] = [
    "_atom_site_cartn_x",
    "_atom_site_cartn_y",
    "_atom_site_cartn_z",
];

/// Atoms closer than this, in Å, collide unless their sites' occupancies
/// allow only one of them at a time.
const COLLISION_DISTANCE: f64 = 0.5;

/// A site's occupancies may add up to this much above 1 from rounding; a
/// site fuller than that is overfull.
pub(crate) const OCCUPANCY_ROUNDING: f64 = 1e-6;

/// Whether occupancies adding up to `total`, with the standard uncertainty
/// `uncertainty`, fill a site more than the CIF dictionary allows: past 1 by
/// more than three standard uncertainties, and by more than rounding.
fn significantly_overfull(total: f64, uncertainty: f64) -> bool {
    total - 1.0 > OCCUPANCY_ROUNDING.max(3.0 * uncertainty)
}

/// B = 8π²U: a displacement B per U, both in Å².
const B_PER_U: f64 = 8.0 * PI * PI;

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
    let written = cell(block, &mut diagnostics)?;
    let lattice = cell_lattice(&written.parameters)?;
    let space_group = symmetry::names(block);
    let formula = formula_sum(block);
    let declared = formula
        .as_ref()
        .and_then(|formula| declared_contents(formula, block));
    let declared = declared.as_ref();
    let rows = rows(block, &lattice, options, formula.as_ref(), &mut diagnostics)?;
    if rows.is_empty() {
        return Err(Error::cif("no atom sites"));
    }
    let fits = |operations: &[SymOp]| symmetric_cell(operations, &written.parameters).is_ok();
    let (operations, symmetry_source, settled) =
        match symmetry::resolve(block, fits, &mut diagnostics)? {
            Source::Listed { tag, operations } => {
                let cell = cell_with_symmetry(&operations, &written.parameters)?;
                let lattice = cell_lattice(&cell)?;
                let assembly = assemble(&rows, &operations, &lattice, options, declared);
                let source = SymmetrySource::Listed { tag: tag.into() };
                (
                    operations,
                    source,
                    Settled {
                        cell,
                        lattice,
                        assembly,
                    },
                )
            }
            Source::Named {
                tag,
                value,
                candidates,
            } => {
                let (operations, settled) = settle(
                    &rows,
                    &written,
                    options,
                    declared,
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
                let assembly = assemble(&rows, &operations, &lattice, options, declared);
                let cell = written.parameters;
                (
                    operations,
                    SymmetrySource::P1,
                    Settled {
                        cell,
                        lattice,
                        assembly,
                    },
                )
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

/// The lattice of a cell, which must be at least 0.01 Å thick between each
/// pair of faces.
pub(crate) fn cell_lattice(cell: &CellParameters) -> Result<Lattice, Error> {
    let lattice =
        Lattice::from_parameters(cell.a, cell.b, cell.c, cell.alpha, cell.beta, cell.gamma)?;
    for hkl in [[1, 0, 0], [0, 1, 0], [0, 0, 1]] {
        if lattice.d_spacing(hkl) < 0.01 {
            return Err(Error::cif("cell thinner than 0.01 Å"));
        }
    }
    Ok(lattice)
}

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
fn symmetric_cell(operations: &[SymOp], cell: &CellParameters) -> Result<CellParameters, String> {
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
// Values.

/// A number as CIF writes it, with the standard uncertainty the file gives
/// it in parentheses: `0.25(3)` is 0.25 with 0.03.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Measured {
    value: f64,
    /// 0 where the file gives none: the value is read as written.
    uncertainty: f64,
    /// Half a unit of the last digit, the rounding of a value written with
    /// decimals (`0.25` is 0.25 to 0.005); 0 for a whole number (an
    /// occupancy of `1`, an angle of `90`), which is exact, and for a value
    /// the file leaves to the dictionary's default.
    rounding: f64,
}

impl Measured {
    /// A value the file leaves to the dictionary's default, exact.
    fn exact(value: f64) -> Self {
        Measured {
            value,
            uncertainty: 0.0,
            rounding: 0.0,
        }
    }

    /// How far the value can lie from the one written: three standard
    /// uncertainties, the CIF dictionary's measure of a significant
    /// difference, where the file gives one; else its rounding.
    fn precision(self) -> f64 {
        if self.uncertainty > 0.0 {
            3.0 * self.uncertainty
        } else {
            self.rounding
        }
    }
}

/// A number as CIF writes it and its standard uncertainty, which counts in
/// units of the number's last digit (`1.234(12)` is 1.234 with 0.012,
/// `1.5e-3(2)` is 0.0015 with 0.0002); `None` for a placeholder, `Some(Err)`
/// for anything else that is not a finite number.
fn measured(value: &Value<'_>) -> Option<Result<Measured, ()>> {
    if value.is_placeholder() {
        return None;
    }
    let text = value.text.trim();
    let (written, digits) = match text.split_once('(') {
        Some((written, rest)) => (written.trim(), rest.split(')').next()),
        None => (text, None),
    };
    let Some(value) = written.parse::<f64>().ok().filter(|v| v.is_finite()) else {
        return Some(Err(()));
    };
    let (mantissa, exponent) = written
        .split_once(['e', 'E'])
        .map_or((written, 0), |(m, e)| (m, e.parse::<i32>().unwrap_or(0)));
    let decimals = mantissa.split_once('.').map_or(0, |(_, d)| d.len()) as i32;
    let unit = 10f64.powi(exponent.saturating_sub(decimals));
    let uncertainty = digits
        .and_then(|digits| digits.trim().parse::<u32>().ok())
        .map_or(0.0, |digits| f64::from(digits) * unit);
    let whole = !mantissa.contains('.') && exponent == 0;
    Some(Ok(Measured {
        value,
        uncertainty,
        rounding: if whole { 0.0 } else { unit / 2.0 },
    }))
}

/// A number as CIF writes it, without its standard uncertainty (`0.25(3)`
/// is 0.25); `None` for a placeholder, `Some(Err)` for anything else that is
/// not a finite number.
fn number(value: &Value<'_>) -> Option<Result<f64, ()>> {
    measured(value).map(|m| m.map(|m| m.value))
}

/// Up to five of `items`, and how many more.
fn some_of(items: &[String]) -> String {
    let shown = items.iter().take(5).cloned().collect::<Vec<_>>().join(", ");
    match items.len() {
        n if n > 5 => format!("{shown} and {} more", n - 5),
        _ => shown,
    }
}

/// The cell as the file writes it: its parameters, and how far each can
/// lie from the value written (see [`Measured::precision`]).
struct WrittenCell {
    parameters: CellParameters,
    precision: [f64; 6],
}

impl WrittenCell {
    /// The parameters `cell` changes by more than their precision, as the
    /// report gives them.
    fn changes(&self, cell: &CellParameters) -> Vec<String> {
        let written = parameters(&self.parameters);
        let read = parameters(cell);
        let names = ["a", "b", "c", "α", "β", "γ"];
        (0..6)
            .filter(|&k| (read[k] - written[k]).abs() > self.precision[k])
            .map(|k| {
                let (unit, decimals) = if k < 3 { (" Å", 4) } else { ("°", 3) };
                format!(
                    "{} {}{unit} as {:.decimals$}{unit}",
                    names[k], written[k], read[k]
                )
            })
            .collect()
    }
}

/// A cell's a, b, c, α, β and γ.
fn parameters(cell: &CellParameters) -> [f64; 6] {
    [cell.a, cell.b, cell.c, cell.alpha, cell.beta, cell.gamma]
}

fn cell(block: &Block<'_>, diagnostics: &mut Vec<Diagnostic>) -> Result<WrittenCell, Error> {
    let read = |tag: &str| block.value(tag).map(|v| (v, measured(v)));
    let length = |tag: &str| match read(tag) {
        Some((_, Some(Ok(v)))) => Ok(v),
        Some((value, Some(Err(())))) => Err(Error::cif(format!(
            "{tag} {:?} is not a number",
            value.text
        ))),
        _ => Err(Error::cif(format!("missing {tag}"))),
    };
    let mut angle = |tag: &str| match read(tag) {
        Some((_, Some(Ok(v)))) => Ok(v),
        Some((value, Some(Err(())))) => Err(Error::cif(format!(
            "{tag} {:?} is not a number",
            value.text
        ))),
        _ => {
            diagnostics.push(Diagnostic::new(
                DiagnosticKind::DefaultValue,
                format!("{tag} is not given; read as the CIF dictionary's default of 90°"),
            ));
            Ok(Measured::exact(90.0))
        }
    };
    let written = [
        length("_cell_length_a")?,
        length("_cell_length_b")?,
        length("_cell_length_c")?,
        angle("_cell_angle_alpha")?,
        angle("_cell_angle_beta")?,
        angle("_cell_angle_gamma")?,
    ];
    let v = written.map(|m| m.value);
    Ok(WrittenCell {
        parameters: CellParameters {
            a: v[0],
            b: v[1],
            c: v[2],
            alpha: v[3],
            beta: v[4],
            gamma: v[5],
        },
        precision: written.map(Measured::precision),
    })
}

/// Amounts by atomic number (deuterium counted as hydrogen), each with its
/// precision: how far the amount can lie from the one given.
type Contents = FxHashMap<u8, (f64, f64)>;

/// The formula the file declares, `_chemical_formula_sum`: amounts per
/// formula unit, each count's precision its rounding (a count written as a
/// whole number is exact); `None` without one, or when it is not a plain
/// run of symbols and counts (`C12 H20 O6 Zn`).
fn formula_sum(block: &Block<'_>) -> Option<Contents> {
    let formula = block.value("_chemical_formula_sum")?;
    if formula.is_placeholder() {
        return None;
    }
    let text = formula.text.trim();
    let bytes = text.as_bytes();
    let mut contents = Contents::default();
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i].is_ascii_whitespace() {
            i += 1;
            continue;
        }
        if !bytes[i].is_ascii_uppercase() {
            return None;
        }
        let start = i;
        i += 1;
        while i < bytes.len() && bytes[i].is_ascii_lowercase() {
            i += 1;
        }
        let element = Element::from_symbol(&text[start..i]).ok()?;
        let digits = i;
        while i < bytes.len() && (bytes[i].is_ascii_digit() || bytes[i] == b'.') {
            i += 1;
        }
        let written = &text[digits..i];
        let count: f64 = if written.is_empty() {
            1.0
        } else {
            written.parse().ok()?
        };
        let rounding = written.split_once('.').map_or(0.0, |(_, decimals)| {
            0.5 * 10f64.powi(-(decimals.len() as i32))
        });
        let entry = contents.entry(element.z()).or_insert((0.0, 0.0));
        entry.0 += count;
        entry.1 += rounding;
    }
    (!contents.is_empty()).then_some(contents)
}

/// The cell's contents the file declares: its formula (see
/// [`formula_sum`]) times `_cell_formula_units_Z`, each precision times Z;
/// `None` without Z.
fn declared_contents(formula: &Contents, block: &Block<'_>) -> Option<Contents> {
    let z = block.value("_cell_formula_units_z")?;
    if z.is_placeholder() {
        return None;
    }
    let z: f64 = z.text.split('(').next()?.trim().parse().ok()?;
    if !(z.is_finite() && z > 0.0) {
        return None;
    }
    Some(
        formula
            .iter()
            .map(|(&element, &(count, precision))| (element, (count * z, precision * z)))
            .collect(),
    )
}

/// How far an amount read lies from the declared one, each with its
/// precision: `None` where they do not agree, differing by more than the
/// two precisions and the arithmetic's rounding.
fn off_by((have, spread): (f64, f64), (want, precision): (f64, f64)) -> Option<f64> {
    let off = (have - want).abs();
    (off <= spread + precision + OCCUPANCY_ROUNDING * (1.0 + want)).then_some(off)
}

/// How far contents read lie from the declared ones, in atoms of the cell
/// over all elements: `None` where an element's amounts do not agree (see
/// [`off_by`]).
fn departure(have: &Contents, declared: &Contents) -> Option<f64> {
    let missing = declared.keys().filter(|z| !have.contains_key(z));
    have.keys().chain(missing).try_fold(0.0, |sum, z| {
        let off = off_by(
            have.get(z).copied().unwrap_or_default(),
            declared.get(z).copied().unwrap_or_default(),
        )?;
        Some(sum + off)
    })
}

/// A departure as a key that orders readings nearest the declared contents
/// first, to the arithmetic's rounding, and those that do not agree last.
fn nearness(departure: Option<f64>) -> u64 {
    departure.map_or(u64::MAX, |off| (off / OCCUPANCY_ROUNDING).round() as u64)
}

// ---------------------------------------------------------------------------
// Atom rows.

/// One row of the atom-site loop, as read.
struct Row {
    label: String,
    element: Element,
    oxidation: f64,
    occupancy: Measured,
    /// The width of a modulated atom's crenel or sawtooth function (see
    /// [`Occupancies`]).
    width: Option<Measured>,
    u_iso: f64,
    position: [f64; 3],
    /// How far each fractional coordinate can lie from the one written (see
    /// [`Measured::precision`]).
    position_precision: [f64; 3],
    /// `_atom_site_site_symmetry_multiplicity`.
    site_multiplicity: Option<usize>,
    /// `_atom_site_symmetry_multiplicity`, the name it replaces.
    multiplicity: Option<usize>,
    /// `_atom_site_site_symmetry_order`.
    site_symmetry_order: Option<usize>,
    /// A special-position constraint among the refinement flags (`S`): on
    /// a special position.
    constrained: bool,
    /// A negative `_atom_site_disorder_group`, sites disordered about a
    /// special position: split around one.
    disordered: bool,
}

/// The elements a type symbol or label can name, the one read first: its
/// first two letters in title case where they name an element (`Fe1` and
/// `FE1` are Fe), else its first letter (`O2-` is O), as established
/// readers read them. Where the code writes its second letter as a capital
/// (`CN1`) and its first letter names an element too, that is the other.
fn element_readings(code: &str) -> Vec<Element> {
    let mut chars = code.chars();
    let Some(first) = chars.next().filter(char::is_ascii_alphabetic) else {
        return Vec::new();
    };
    let second = chars.next().filter(char::is_ascii_alphabetic);
    let one = Element::from_symbol(&first.to_ascii_uppercase().to_string()).ok();
    let two = second.and_then(|second| {
        let symbol = format!(
            "{}{}",
            first.to_ascii_uppercase(),
            second.to_ascii_lowercase()
        );
        Element::from_symbol(&symbol).ok()
    });
    match (two, one) {
        (Some(two), Some(one)) if second.is_some_and(|c| c.is_ascii_uppercase()) => {
            vec![two, one]
        }
        (Some(two), _) => vec![two],
        (None, Some(one)) => vec![one],
        (None, None) => Vec::new(),
    }
}

/// Of the two elements a code leaves open (`CN1`: Cn or C), the one its
/// row's label names, else the one of them the file's formula lists (see
/// [`formula_sum`]), where either names just one; else the first, the two
/// letters.
fn settle_element(open: [Element; 2], label: Option<&str>, formula: Option<&Contents>) -> Element {
    if let Some(label) = label {
        if let [named] = element_readings(label)[..] {
            if open.contains(&named) {
                return named;
            }
        }
    }
    if let Some(formula) = formula {
        let listed: Vec<Element> = open
            .into_iter()
            .filter(|e| formula.contains_key(&e.z()))
            .collect();
        if let [named] = listed[..] {
            return named;
        }
    }
    open[0]
}

/// Water's oxygen where a code is written `Wat` (`Wat1`, `wat2`), as
/// established readers read that notation; `None` for any other code.
fn water_oxygen(code: &str) -> Option<Element> {
    if code.starts_with("Wat") || code.starts_with("wat") {
        Element::from_symbol("O").ok()
    } else {
        None
    }
}

/// The elements of a type symbol written as the formula of a group: more
/// than one element symbol, each in its standard case with an optional
/// count, then an optional charge (`OH`, `OH-`, `H2O`), where its first two
/// letters name no element (so not `NI` or `CuP1`); `None` for any other.
fn group_elements(code: &str) -> Option<Vec<Element>> {
    if element_readings(code)
        .first()
        .is_some_and(|e| e.symbol().len() == 2)
    {
        return None;
    }
    let bytes = code.as_bytes();
    let mut elements = Vec::new();
    let mut i = 0;
    while i < bytes.len() && bytes[i].is_ascii_uppercase() {
        let two = bytes
            .get(i + 1)
            .filter(|c| c.is_ascii_lowercase())
            .and_then(|_| Element::from_symbol(&code[i..i + 2]).ok());
        let (element, length) = match two {
            Some(element) => (element, 2),
            None => (Element::from_symbol(&code[i..i + 1]).ok()?, 1),
        };
        elements.push(element);
        i += length;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            i += 1;
        }
    }
    let charge = code[i..].trim_matches(|c: char| c.is_ascii_digit());
    let charged = code[i..].is_empty() || charge == "+" || charge == "-";
    (elements.len() > 1 && charged).then_some(elements)
}

/// A transformation of coordinates, x' = M x + v: the matrix M and the
/// vector v.
type Affine = ([[f64; 3]; 3], [f64; 3]);

/// The file's transformation of Cartesian coordinates into fractional ones,
/// frac = F cart + v: `_atom_sites_fract_tran_matrix_ij` and `_vector_i`, or
/// the inverse of `_atom_sites_Cartn_tran_matrix_ij` and `_vector_i`, which
/// transform the other way. A vector left out is zero.
fn to_fractional(block: &Block<'_>) -> Result<Affine, Error> {
    let read = |prefix: &str| -> Result<Option<Affine>, Error> {
        let value = |tag: String| match block.value(&tag).and_then(number) {
            None => Ok(None),
            Some(Ok(v)) => Ok(Some(v)),
            Some(Err(())) => Err(Error::cif(format!("{tag} is not a number"))),
        };
        let mut matrix = [[None; 3]; 3];
        for (r, row) in matrix.iter_mut().enumerate() {
            for (c, entry) in row.iter_mut().enumerate() {
                *entry = value(format!("{prefix}_matrix_{}{}", r + 1, c + 1))?;
            }
        }
        if matrix.iter().flatten().all(Option::is_none) {
            return Ok(None);
        }
        let Some(matrix) = matrix
            .iter()
            .map(|row| row.iter().copied().collect::<Option<Vec<f64>>>())
            .collect::<Option<Vec<_>>>()
        else {
            return Err(Error::cif(format!("{prefix}_matrix is not given whole")));
        };
        let matrix = [0, 1, 2].map(|r| [0, 1, 2].map(|c| matrix[r][c]));
        let mut vector = [0.0; 3];
        for (r, entry) in vector.iter_mut().enumerate() {
            *entry = value(format!("{prefix}_vector_{}", r + 1))?.unwrap_or(0.0);
        }
        Ok(Some((matrix, vector)))
    };
    if let Some(transformation) = read("_atom_sites_fract_tran")? {
        return Ok(transformation);
    }
    if let Some((matrix, vector)) = read("_atom_sites_cartn_tran")? {
        let inverse = inverse(&matrix)
            .ok_or_else(|| Error::cif("_atom_sites_Cartn_tran_matrix has no inverse"))?;
        let shift = [0, 1, 2].map(|r| -(0..3).map(|c| inverse[r][c] * vector[c]).sum::<f64>());
        return Ok((inverse, shift));
    }
    Err(Error::cif(
        "Cartesian coordinates need _atom_sites_fract_tran_matrix or _atom_sites_Cartn_tran_matrix to give fractional ones",
    ))
}

/// The inverse of a 3 × 3 matrix, by its cofactors; `None` where it has
/// none.
fn inverse(m: &[[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
    // Cyclic indices give each cofactor its sign.
    let cofactor = |r: usize, c: usize| {
        let (r1, r2, c1, c2) = ((r + 1) % 3, (r + 2) % 3, (c + 1) % 3, (c + 2) % 3);
        m[r1][c1] * m[r2][c2] - m[r1][c2] * m[r2][c1]
    };
    let determinant: f64 = (0..3).map(|c| m[0][c] * cofactor(0, c)).sum();
    (determinant.is_finite() && determinant != 0.0)
        .then(|| [0, 1, 2].map(|r| [0, 1, 2].map(|c| cofactor(c, r) / determinant)))
}

/// Columns read together: of one loop, or single items alike.
fn together(a: &Column<'_, '_>, b: &Column<'_, '_>) -> bool {
    if a.is_loop() {
        a.same_loop(b)
    } else {
        !b.is_loop()
    }
}

/// The atom types' oxidation numbers, `_atom_type_oxidation_number` by
/// `_atom_type_symbol`, also under the symbol with its charge removed where
/// no type is listed under that symbol (`Fe` keeps its own number beside
/// `Fe3+`). Each type keeps its own; a placeholder (`?`, `.`) leaves its type
/// without one, and the types whose numbers cannot be read are returned to
/// report.
fn oxidation_states(block: &Block<'_>) -> (FxHashMap<String, f64>, Vec<String>) {
    let mut out = FxHashMap::default();
    let mut unreadable = Vec::new();
    let (Some(symbols), Some(numbers)) = (
        block.column("_atom_type_symbol"),
        block.column("_atom_type_oxidation_number"),
    ) else {
        return (out, unreadable);
    };
    let mut read = Vec::new();
    for (i, symbol) in symbols.iter().enumerate() {
        let Some(value) = numbers.get(i) else {
            continue;
        };
        match number(value) {
            Some(Ok(oxidation)) => read.push((symbol.text.to_string(), oxidation)),
            Some(Err(())) => unreadable.push(format!("{} ({})", symbol.text, value.text)),
            None => {}
        }
    }
    for (symbol, oxidation) in &read {
        let mut stripped = symbol.clone();
        if stripped.ends_with(['+', ',', '-']) {
            stripped.pop();
        }
        if stripped.ends_with(|c: char| c.is_ascii_digit()) {
            stripped.pop();
        }
        out.insert(stripped, *oxidation);
    }
    for (symbol, oxidation) in &read {
        out.insert(symbol.clone(), *oxidation);
    }
    (out, unreadable)
}

/// The width of each modulated atom's crenel or sawtooth function, by label:
/// the fraction of the modulation's period in which the atom is present.
fn modulation_widths(block: &Block<'_>) -> FxHashMap<String, Measured> {
    let mut out = FxHashMap::default();
    for (labels, widths) in [
        (
            "_atom_site_occ_special_func_atom_site_label",
            "_atom_site_occ_special_func_crenel_w",
        ),
        (
            "_atom_site_displace_special_func_atom_site_label",
            "_atom_site_displace_special_func_sawtooth_w",
        ),
    ] {
        let (Some(labels), Some(widths)) = (block.column(labels), block.column(widths)) else {
            continue;
        };
        if !together(&labels, &widths) {
            continue;
        }
        for (i, label) in labels.iter().enumerate() {
            if let Some(Ok(width)) = widths.get(i).and_then(measured) {
                if width.value > 0.0 && width.value <= 1.0 {
                    out.entry(label.text.to_string()).or_insert(width);
                }
            }
        }
    }
    out
}

/// Anisotropic displacements by label, as U (Å²): U11, U22, U33, U12, U13,
/// U23; B values are converted by U = B / 8π².
fn anisotropic(block: &Block<'_>) -> FxHashMap<String, [f64; 6]> {
    let mut out = FxHashMap::default();
    let Some(labels) = block.column("_atom_site_aniso_label") else {
        return out;
    };
    let names = |kind: &str| {
        ["11", "22", "33", "12", "13", "23"].map(|ij| format!("_atom_site_aniso_{kind}_{ij}"))
    };
    let (columns, scale) = match names("u").map(|n| block.column(&n)) {
        columns if columns.iter().all(Option::is_some) => (columns, 1.0),
        _ => (names("b").map(|n| block.column(&n)), 1.0 / B_PER_U),
    };
    if !columns
        .iter()
        .all(|c| c.is_some_and(|c| labels.same_loop(&c)))
    {
        return out;
    }
    for (row, label) in labels.iter().enumerate() {
        let values = columns.map(|c| {
            c.and_then(|c| c.get(row))
                .and_then(number)
                .and_then(Result::ok)
        });
        if values.iter().all(Option::is_some) {
            out.insert(
                label.text.to_string(),
                values.map(|v| v.unwrap_or(0.0) * scale),
            );
        }
    }
    out
}

/// U_eq, a third of the trace of U in Cartesian axes:
/// (1/3) Σ U^ij a*_i a*_j a_i·a_j.
fn u_equivalent(u: [f64; 6], lattice: &Lattice) -> f64 {
    let [u11, u22, u33, u12, u13, u23] = u;
    let tensor = [[u11, u12, u13], [u12, u22, u23], [u13, u23, u33]];
    let m = lattice.matrix();
    let r = lattice.reciprocal();
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let a_star = r.map(|v| dot(v, v).sqrt());
    let mut sum = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            sum += tensor[i][j] * a_star[i] * a_star[j] * dot(m[i], m[j]);
        }
    }
    sum / 3.0
}

/// Row `i` of `column`, unless missing or a placeholder.
fn at<'b, 'a>(column: &Option<Column<'b, 'a>>, i: usize) -> Option<&'b Value<'a>> {
    column.as_ref()?.get(i).filter(|v| !v.is_placeholder())
}

fn rows(
    block: &Block<'_>,
    lattice: &Lattice,
    options: &CifOptions,
    formula: Option<&Contents>,
    diagnostics: &mut Vec<Diagnostic>,
) -> Result<Vec<Row>, Error> {
    // Fractional coordinates, else Cartesian ones with the transformation
    // to fractional ones the file gives.
    let (columns, cartesian) =
        match (
            FRACT.map(|tag| block.column(tag)),
            CARTESIAN.map(|tag| block.column(tag)),
        ) {
            ([Some(x), Some(y), Some(z)], _) => ([x, y, z], None),
            (_, [Some(x), Some(y), Some(z)]) => ([x, y, z], Some(to_fractional(block)?)),
            _ => return Err(Error::cif(
                "atom sites need _atom_site_fract_x, _y and _z, or _atom_site_Cartn_x, _y and _z",
            )),
        };
    let [xs, ys, zs] = columns;
    if !(together(&xs, &ys) && together(&xs, &zs)) {
        return Err(Error::cif(
            "the x, y and z coordinates are not given together",
        ));
    }
    let column = |tag: &str| block.column(tag).filter(|c| together(&xs, c));
    let labels = column("_atom_site_label");
    let types = column("_atom_site_type_symbol");
    let occupancies = column("_atom_site_occupancy");
    let b_iso = column("_atom_site_b_iso_or_equiv");
    let u_iso = column("_atom_site_u_iso_or_equiv");
    let calc = column("_atom_site_calc_flag");
    let site_multiplicities = column("_atom_site_site_symmetry_multiplicity");
    let multiplicities = column("_atom_site_symmetry_multiplicity");
    let orders = column("_atom_site_site_symmetry_order");
    let position_flags = column("_atom_site_refinement_flags_posn");
    let flags = column("_atom_site_refinement_flags");
    let disorder_groups = column("_atom_site_disorder_group");
    if labels.is_none() && types.is_none() {
        return Err(Error::cif(
            "atom sites have neither _atom_site_label nor _atom_site_type_symbol",
        ));
    }
    let (oxidation, unreadable_oxidation) = oxidation_states(block);
    let aniso = anisotropic(block);
    let widths = modulation_widths(block);

    let mut rows = Vec::with_capacity(xs.len());
    let (mut placeholders, mut dummies, mut empty, mut ignored) =
        (0usize, Vec::new(), Vec::new(), Vec::new());
    let (mut groups, mut settled) = (Vec::new(), Vec::new());
    for i in 0..xs.len() {
        let label_value = at(&labels, i);
        let type_value = at(&types, i);
        let label = label_value
            .or(type_value)
            .map_or_else(|| format!("row {}", i + 1), |v| v.text.to_string());
        if at(&calc, i).is_some_and(|v| v.text.eq_ignore_ascii_case("dum")) {
            dummies.push(label);
            continue;
        }
        let raw = [xs.get(i), ys.get(i), zs.get(i)].map(|v| v.expect("one loop"));
        if raw.iter().any(|v| v.is_placeholder()) {
            placeholders += 1;
            continue;
        }
        let mut coordinates = [0.0; 3];
        let mut precision = [0.0; 3];
        for (axis, value) in raw.iter().enumerate() {
            let Some(Ok(coordinate)) = measured(value) else {
                return Err(Error::cif(format!(
                    "{label}: coordinate {:?} is not a number",
                    value.text
                )));
            };
            coordinates[axis] = coordinate.value;
            precision[axis] = coordinate.precision();
        }
        if let Some((matrix, vector)) = &cartesian {
            coordinates = [0, 1, 2]
                .map(|r| (0..3).map(|c| matrix[r][c] * coordinates[c]).sum::<f64>() + vector[r]);
            precision = [0, 1, 2].map(|r| {
                (0..3)
                    .map(|c| matrix[r][c].abs() * precision[c])
                    .sum::<f64>()
            });
            if !coordinates.iter().chain(&precision).all(|v| v.is_finite()) {
                return Err(Error::cif(format!(
                    "{label}: its Cartesian coordinates give no finite fractional position"
                )));
            }
        }
        let position = coordinates.map(|v| snap_thirds(v, options.frac_tolerance));
        let occupancy = match at(&occupancies, i).map(measured) {
            None | Some(None) => Measured::exact(1.0),
            Some(Some(Ok(v))) => v,
            Some(Some(Err(()))) => {
                return Err(Error::cif(format!(
                    "{label}: occupancy {:?} is not a number",
                    at(&occupancies, i).map_or("", |v| v.text.as_ref())
                )))
            }
        };
        if !(occupancy.value > 0.0) {
            empty.push(label);
            continue;
        }
        let code = type_value.or(label_value).map_or("", |v| v.text.as_ref());
        let group = water_oxygen(code)
            .map(|oxygen| vec![oxygen])
            .or_else(|| type_value.and_then(|v| group_elements(&v.text)));
        let element = if let Some(group) = group {
            let element = *group.iter().find(|e| e.z() != 1).unwrap_or(&group[0]);
            groups.push(format!("{label} ({code} as {})", element.symbol()));
            element
        } else {
            match element_readings(code)[..] {
                [element] => element,
                [two, one] => {
                    let label_text = type_value.and(label_value).map(|v| v.text.as_ref());
                    let element = settle_element([two, one], label_text, formula);
                    if element == one {
                        settled.push(format!("{label} ({code} as {})", one.symbol()));
                    }
                    element
                }
                _ => return Err(Error::cif(format!("{label}: {code:?} names no element"))),
            }
        };
        let oxidation = {
            let base = oxidation.get(element.symbol()).copied().unwrap_or(0.0);
            oxidation.get(code).copied().unwrap_or(base)
        };
        // U, else B/8π², else U_eq from the anisotropic displacement.
        let given = [
            at(&u_iso, i).and_then(number),
            at(&b_iso, i)
                .and_then(number)
                .map(|r| r.map(|b| b / B_PER_U)),
            aniso.get(&label).map(|u| Ok(u_equivalent(*u, lattice))),
        ];
        let u = match given.iter().flatten().find(|r| r.is_ok()) {
            Some(Ok(u)) if *u >= 0.0 => *u,
            Some(Ok(u)) => {
                ignored.push(format!("{label} (U = {u:.5} Å²)"));
                0.0
            }
            _ => {
                if given.iter().flatten().any(Result::is_err) {
                    ignored.push(format!("{label} (unreadable)"));
                }
                0.0
            }
        };
        let count = |column: &Option<Column<'_, '_>>| {
            at(column, i)
                .and_then(number)
                .and_then(Result::ok)
                .filter(|v| v.fract() == 0.0 && *v >= 1.0)
                .map(|v| v as usize)
        };
        let constrained = at(&position_flags, i)
            .or_else(|| at(&flags, i))
            .is_some_and(|v| v.text.contains('S'));
        let disordered = at(&disorder_groups, i).is_some_and(|v| {
            v.text
                .strip_prefix('-')
                .is_some_and(|group| !group.is_empty())
        });
        let width = widths.get(&label).copied();
        rows.push(Row {
            label,
            element,
            oxidation,
            occupancy,
            width,
            u_iso: u,
            position,
            position_precision: precision,
            site_multiplicity: count(&site_multiplicities),
            multiplicity: count(&multiplicities),
            site_symmetry_order: count(&orders),
            constrained,
            disordered,
        });
    }

    if placeholders > 0 {
        diagnostics.push(Diagnostic::new(
            DiagnosticKind::PlaceholderRow,
            format!("{placeholders} atom row(s) give a placeholder (? or .) for a coordinate and are skipped"),
        ));
    }
    let mut report = |kind, items: &[String], what: &str| {
        if !items.is_empty() {
            diagnostics.push(Diagnostic::new(kind, format!("{}: {what}", some_of(items))));
        }
    };
    report(
        DiagnosticKind::DummyAtom,
        &dummies,
        "dummy atoms (_atom_site_calc_flag dum), skipped",
    );
    report(
        DiagnosticKind::ZeroOccupancy,
        &empty,
        "zero occupancy, skipped",
    );
    report(
        DiagnosticKind::PseudoAtom,
        &groups,
        "groups read as one atom: type symbols written as the group's formula as its first atom other than hydrogen, and Wat (water) as its oxygen",
    );
    report(
        DiagnosticKind::AmbiguousElement,
        &settled,
        "codes whose first two letters, the second a capital, name one element and whose first letter another; read as the first letter, which the row's label or the file's formula names",
    );
    report(
        DiagnosticKind::IgnoredDisplacement,
        &ignored,
        "displacement parameters read as none",
    );
    report(
        DiagnosticKind::IgnoredOxidationState,
        &unreadable_oxidation,
        "oxidation numbers that cannot be read, read as none",
    );
    Ok(rows)
}

// ---------------------------------------------------------------------------
// Sites and atoms.

/// Sites and atoms of rows expanded with a set of operations, and how well
/// they fit.
struct Assembly {
    sites: Vec<Site>,
    atoms: Vec<Atom>,
    diagnostics: Vec<Diagnostic>,
    /// Pairs of atoms on top of each other (`COLLISION_DISTANCE`).
    collisions: usize,
    /// Sites whose orbits differ from their listed multiplicity or the one
    /// their listed site-symmetry order gives, or whose listed order gives
    /// none.
    multiplicity_mismatches: usize,
    /// Whether a row repeating a partly present atom of its site fills it
    /// past 1 (see [`Repeats`]).
    overfilling: bool,
    /// The cell's contents read, each amount with its precision, the sum of
    /// its occupancies' (see [`Spread`]).
    contents: Contents,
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

/// Cartesian length of a fractional displacement, across cell boundaries.
fn distance(lattice: &Lattice, a: [f64; 3], b: [f64; 3]) -> f64 {
    length(
        lattice,
        [0, 1, 2].map(|i| {
            let v = b[i] - a[i];
            v - v.round()
        }),
    )
}

/// How far an occupancy can lie from the one read: its variance, the square
/// of its standard uncertainty, and its precision (see
/// [`Measured::precision`]), of a sum of occupancies the sums of theirs.
#[derive(Clone, Copy)]
struct Spread {
    variance: f64,
    precision: f64,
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
struct Draft<'r> {
    row: &'r Row,
    occupants: Vec<Occupant>,
    spreads: Vec<Spread>,
    row_occupancies: Vec<Vec<f64>>,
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
fn assemble(
    rows: &[Row],
    operations: &[SymOp],
    lattice: &Lattice,
    options: &CifOptions,
    declared: Option<&Contents>,
) -> Assembly {
    let first = Reading {
        repeats: Repeats::Added,
        occupancies: Occupancies::Listed,
    };
    let Some(contents) = declared else {
        return assemble_as(first, rows, operations, lattice, options, declared);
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
            let assembly = assemble_as(reading, rows, operations, lattice, options, declared);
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
/// says, and expanded into atoms with `operations`.
fn assemble_as(
    reading: Reading,
    rows: &[Row],
    operations: &[SymOp],
    lattice: &Lattice,
    options: &CifOptions,
    declared: Option<&Contents>,
) -> Assembly {
    let mut diagnostics = Vec::new();
    let images = moving(operations);

    // Rows on one position, directly or through symmetry, make one site, and
    // rows of one species add their occupancies: a pair of half atoms at
    // mirror images is one full atom at each. A row instead repeats its
    // site's atom when the listing is already expanded, and rows repeating
    // an atom of their site are read as `repeats` says.
    let (expanded, closed) = listing_fit(rows, operations, options.site_tolerance);
    let mut joining = Joining {
        fully_expanded: expanded && closed,
        repeats: reading.repeats,
        listed_again: Vec::new(),
        full_again: Vec::new(),
        repeating: Vec::new(),
        overfilling: false,
    };
    let mut drafts: Vec<Draft> = Vec::new();
    let mut grid = Grid::new(options.site_tolerance);
    for row in rows {
        let width = match (reading.occupancies, row.width) {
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
        match grid.site_of(&images, row.position) {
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

    // Sites the file lists apart can end on one position, up to symmetry,
    // once on their special positions (N1 and N1' of COD 7234017, both on
    // (x, 2x, ¼)), or once written to the decimals cifmi writes. Those are
    // one site too, by the same rules, placed again as one, as reading what
    // cifmi writes of them would make them. Where placing moved no site and
    // writing moves none, the sites are where their rows were compared
    // above. How a site merged away was placed stays reported.
    let (mut merged, mut placed_before, mut far_before) = (Vec::new(), Vec::new(), Vec::new());
    let placement = loop {
        let mut placement = place(&drafts, operations, lattice, options, declared);
        let moved = drafts.iter().zip(&placement.sites).any(|(draft, site)| {
            site.position != draft.row.position || !site.position.into_iter().all(reads_back)
        });
        let onto = if moved {
            on_one_position(&placement.sites, &images, options)
        } else {
            Vec::new()
        };
        if onto.is_empty() {
            break placement;
        }
        for (k, j, image) in onto {
            merged.push(format!(
                "{} on {}",
                drafts[k].row.label, drafts[j].row.label
            ));
            placed_before.extend(placement.open[k].take());
            far_before.extend(placement.far[k].take());
            let occupants = std::mem::take(&mut drafts[k].occupants);
            let spreads = std::mem::take(&mut drafts[k].spreads);
            for (occupant, spread) in occupants.into_iter().zip(spreads) {
                joining.add(&mut drafts[j], occupant, spread, image);
            }
        }
        drafts.retain(|draft| !draft.occupants.is_empty());
    };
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
                some_of(&merged)
            ),
        ));
    }

    let Placement {
        sites,
        listed,
        precisions,
        overfull,
        open,
        far,
    } = placement;
    let far: Vec<String> = far_before
        .into_iter()
        .chain(far.into_iter().flatten())
        .collect();
    if !far.is_empty() {
        diagnostics.push(Diagnostic::new(
            DiagnosticKind::DeclaredSpecialPosition,
            format!(
                "{}: listed off the special position the file places them on, their images at least {} Å apart; read on it",
                some_of(&far),
                options.special_position_tolerance
            ),
        ));
    }
    let (mut settled_by_contents, mut read_by_precision) = (Vec::new(), Vec::new());
    for (by_contents, entry) in placed_before.into_iter().chain(open.into_iter().flatten()) {
        if by_contents {
            settled_by_contents.push(entry);
        } else {
            read_by_precision.push(entry);
        }
    }
    let mut atoms = Vec::new();
    let mut contents = Contents::default();
    let mut multiplicity_mismatches = Vec::new();
    for (k, (site, listed)) in sites.iter().zip(listed).enumerate() {
        let images = orbit(operations, site.position);
        let size = images.len();
        atoms.extend(images.into_iter().map(|image| Atom {
            site: k,
            position: image,
        }));
        for (o, precision) in site.occupants.iter().zip(&precisions[k]) {
            let entry = contents.entry(o.element.z()).or_insert((0.0, 0.0));
            entry.0 += size as f64 * o.occupancy;
            entry.1 += size as f64 * precision;
        }
        if let Some(entry) = listed.and_then(|listed| listed.mismatch(size, operations.len())) {
            multiplicity_mismatches.push(format!("{} ({entry})", site.label));
        }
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
        let unsettled = if declared.is_some() {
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
    if !multiplicity_mismatches.is_empty() {
        diagnostics.push(Diagnostic::new(
            DiagnosticKind::MultiplicityMismatch,
            format!(
                "{}: listed multiplicities differ from the orbits",
                some_of(&multiplicity_mismatches)
            ),
        ));
    }
    let (collisions, example) = collisions(lattice, &sites, &atoms);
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
        overfilling: joining.overfilling,
        contents,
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

/// What a site's row lists of its orbit.
#[derive(Clone, Copy)]
enum Listed {
    /// Its multiplicity, the number of images.
    Multiplicity(usize),
    /// The order of its site symmetry, the number of operations over the
    /// multiplicity.
    Order(usize),
}

impl Listed {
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
    fn mismatch(self, size: usize, operations: usize) -> Option<String> {
        let multiplicity = match self {
            Listed::Multiplicity(m) => m,
            Listed::Order(o) if operations.is_multiple_of(o) => operations / o,
            Listed::Order(o) => return Some(format!("listed order {o}, orbit {size}")),
        };
        (multiplicity != size).then(|| format!("listed {multiplicity}, orbit {size}"))
    }
}

/// The sites as the reading places them, and what it reports.
struct Placement {
    sites: Vec<Site>,
    /// The precision of each site's occupancies, in the order of its
    /// occupants (see [`Spread`]).
    precisions: Vec<Vec<f64>>,
    /// What each site's row lists of its orbit.
    listed: Vec<Option<Listed>>,
    /// The report's entry for each site whose occupancies add up to more
    /// than 1, and whether by no more than three standard uncertainties.
    overfull: Vec<(String, bool)>,
    /// For each site the file places neither on its special position nor off
    /// it, whether the declared contents settled it (else the distance), and
    /// the report's entry.
    open: Vec<Option<(bool, String)>>,
    /// For each site the file places on a special position but lists off
    /// it, its images at least the special-position distance apart, the
    /// report's entry.
    far: Vec<Option<String>>,
}

/// Each site placed by the rules of §6: its occupancies, scaled to a full
/// site where they add up to more than 1, and its position, on its
/// special position or split around it.
fn place(
    drafts: &[Draft<'_>],
    operations: &[SymOp],
    lattice: &Lattice,
    options: &CifOptions,
    declared: Option<&Contents>,
) -> Placement {
    // Each site's exact position (images within the site tolerance merged
    // onto their mean) with its stabilizers: the operations fixing it there,
    // to the tolerance its orbit is expanded with, and those bringing an
    // image within the special-position distance, then within the collision
    // distance. At the wider site tolerance, an image that rounding leaves
    // 1e-4 away would count as the site itself while the orbit keeps it as a
    // second atom.
    let order = operations.len();
    let stabilizers: Vec<([f64; 3], usize, usize, usize)> = drafts
        .iter()
        .map(|draft| {
            let exact = snap_within(
                lattice,
                operations,
                draft.row.position,
                options.site_tolerance,
            );
            let same = site_symmetry_order(operations, exact).max(1);
            let within = |limit: f64| {
                operations
                    .iter()
                    .filter(|op| distance(lattice, exact, op.apply(exact)) < limit)
                    .count()
            };
            (
                exact,
                same,
                within(options.special_position_tolerance),
                within(COLLISION_DISTANCE),
            )
        })
        .collect();
    // SHELXL writes the site-symmetry order under the multiplicity column
    // (1 for every general position): SHELXL-97 and -93 under
    // _atom_site_symmetry_multiplicity, some later versions under its
    // current name. The column is read as orders when that fits the sites
    // whose position settles their orbit (no image within the collision
    // distance but those fixing it) better than multiplicities do; a
    // multiplicity is then the group's order over it.
    let column = |row: &Row| row.site_multiplicity.or(row.multiplicity);
    let (as_multiplicities, as_orders) = drafts
        .iter()
        .zip(&stabilizers)
        .filter(|(_, (_, same, _, close))| close == same)
        .filter_map(|(draft, (_, same, _, _))| {
            column(draft.row).map(|listed| (listed, order / same))
        })
        .fold((0, 0), |(m, o), (listed, orbit)| {
            (
                m + usize::from(listed == orbit),
                o + usize::from(listed * orbit == order),
            )
        });
    let column_holds_orders = as_orders > as_multiplicities;
    let listed_in_column = |row: &Row| {
        column(row).map(|listed| {
            if column_holds_orders {
                Listed::Order(listed)
            } else {
                Listed::Multiplicity(listed)
            }
        })
    };

    // Each site's position: settled by the rules below, or left open between
    // the special position and the split around it, for the cell's declared
    // contents and then the precision of its listed position to settle.
    enum Reading {
        Settled([f64; 3]),
        Open {
            exact: [f64; 3],
            snapped: [f64; 3],
            /// How far the special position lies, in Å, for the report.
            offset: f64,
            /// Whether the listed position is on the special position to
            /// its precision: no coordinate further from it than its own.
            within_precision: bool,
        },
    }
    struct Prepared {
        label: String,
        occupants: Vec<Occupant>,
        precisions: Vec<f64>,
        total: f64,
        listed: Option<Listed>,
        reading: Reading,
        far: Option<String>,
    }
    let mut prepared = Vec::with_capacity(drafts.len());
    let mut overfull = Vec::new();
    for (k, draft) in drafts.iter().enumerate() {
        let label = draft.row.label.clone();
        let mut occupants = draft.occupants.clone();
        let mut precisions: Vec<f64> = draft.spreads.iter().map(|s| s.precision).collect();
        let total: f64 = occupants.iter().map(|o| o.occupancy).sum();
        if total > 1.0 + OCCUPANCY_ROUNDING {
            let uncertainty = draft.spreads.iter().map(|s| s.variance).sum::<f64>().sqrt();
            let allowed = !significantly_overfull(total, uncertainty);
            overfull.push((format!("{label} ({total:.4})"), allowed));
            for (o, precision) in occupants.iter_mut().zip(&mut precisions) {
                o.occupancy /= total;
                *precision /= total;
            }
        }
        let total = total.min(1.0);
        let listed = listed_in_column(draft.row);

        // Images within the site tolerance are one atom: the site moves onto
        // their mean, so they coincide exactly. Images farther apart are
        // placed by the file's own word on the site, as the CIF dictionary
        // defines it: its site-symmetry order or multiplicity, on the nearest
        // point whose site symmetry has that order and whose images lie within
        // the collision distance (images closer than that cannot be separate
        // full atoms), then a special-position constraint among its
        // refinement flags (on a special position) or a negative disorder
        // group (disordered about one). No reading stands that keeps images
        // within the special-position distance apart while they hold more
        // than one atom: there the site is one atom on its special position.
        // A site the file says nothing of stays open for the declared
        // contents, then the precision of its listed position.
        let (exact, same, near, _) = stabilizers[k];
        let snapped = (near > same).then(|| {
            snap_to_special_position(
                lattice,
                operations,
                exact,
                options.special_position_tolerance,
            )
        });
        // Whether `close` images of the site within the special-position
        // distance of where it is read, itself among them, hold more than
        // one atom. Read where it is listed, `near` operations bring such an
        // image, `same` of them for each. Read on another point, its orbit
        // there tells.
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
        let constrained = draft.row.constrained && same == 1;
        let by_flags = || match (constrained, draft.row.disordered, snapped) {
            (true, false, Some(snapped)) => Some((snapped, false)),
            (true, false, None) => on_site_symmetry(&|order| order > 1),
            (false, true, _) if !crowded_here => Some((exact, false)),
            _ => None,
        };
        let declared = [
            draft.row.site_symmetry_order,
            listed.and_then(|listed| listed.order(order)),
        ]
        .into_iter()
        .flatten()
        .find_map(by_order)
        .or_else(by_flags);
        let (reading, far) = match (declared, snapped) {
            (Some((position, far)), _) => (
                Reading::Settled(position),
                far.then(|| {
                    format!(
                        "{label} ({:.3} Å from it)",
                        distance(lattice, exact, position)
                    )
                }),
            ),
            (None, Some(snapped)) if crowded_here => (Reading::Settled(snapped), None),
            (None, Some(snapped)) => (
                Reading::Open {
                    exact,
                    snapped,
                    offset: distance(lattice, exact, snapped),
                    within_precision: (0..3).all(|a| {
                        let d = snapped[a] - exact[a];
                        (d - d.round()).abs() <= draft.row.position_precision[a]
                    }),
                },
                None,
            ),
            (None, None) => (Reading::Settled(exact), None),
        };
        prepared.push(Prepared {
            label,
            occupants,
            precisions,
            total,
            listed: listed.or_else(|| draft.row.site_symmetry_order.map(Listed::Order)),
            reading,
            far,
        });
    }

    // Open sites: the cell's declared contents settle those on which the
    // readings nearest them agree; the precision of the listed position
    // settles the rest.
    let open: Vec<usize> = prepared
        .iter()
        .enumerate()
        .filter(|(_, p)| matches!(p.reading, Reading::Open { .. }))
        .map(|(i, _)| i)
        .collect();
    let by_contents: Vec<Option<bool>> = match declared {
        Some(declared) if !open.is_empty() => {
            let mut settled = Contents::default();
            for p in &prepared {
                if let Reading::Settled(position) = p.reading {
                    let size = orbit(operations, position).len() as f64;
                    for (o, precision) in p.occupants.iter().zip(&p.precisions) {
                        let entry = settled.entry(o.element.z()).or_insert((0.0, 0.0));
                        entry.0 += size * o.occupancy;
                        entry.1 += size * precision;
                    }
                }
            }
            let open_sites: Vec<OpenSite> = open
                .iter()
                .map(|&i| {
                    let Reading::Open {
                        exact,
                        snapped,
                        within_precision,
                        ..
                    } = prepared[i].reading
                    else {
                        unreachable!("open sites are open")
                    };
                    let contents = |position: [f64; 3]| -> Vec<(u8, (f64, f64))> {
                        let size = orbit(operations, position).len() as f64;
                        prepared[i]
                            .occupants
                            .iter()
                            .zip(&prepared[i].precisions)
                            .map(|(o, precision)| {
                                (o.element.z(), (size * o.occupancy, size * precision))
                            })
                            .collect()
                    };
                    OpenSite {
                        on_by_precision: within_precision,
                        split: contents(exact),
                        on: contents(snapped),
                    }
                })
                .collect();
            settle_open_sites(&open_sites, &settled, declared)
        }
        _ => vec![None; open.len()],
    };

    let mut sites = Vec::with_capacity(prepared.len());
    let mut precisions = Vec::with_capacity(prepared.len());
    let mut listed = Vec::with_capacity(prepared.len());
    let mut open_readings = Vec::with_capacity(prepared.len());
    let mut far = Vec::with_capacity(prepared.len());
    let mut next_open = 0;
    for p in prepared {
        let (position, open_reading) = match p.reading {
            Reading::Settled(position) => (position, None),
            Reading::Open {
                exact,
                snapped,
                offset,
                within_precision,
            } => {
                let settled = by_contents[next_open];
                next_open += 1;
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
        listed.push(p.listed);
        precisions.push(p.precisions);
        open_readings.push(open_reading);
        far.push(p.far);
        sites.push(Site {
            label: p.label,
            position,
            occupants: p.occupants,
        });
    }
    Placement {
        sites,
        precisions,
        listed,
        overfull,
        open: open_readings,
        far,
    }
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
/// elements involved, of those that agree with them (see [`departure`], the
/// settled sites' contents `settled` included), agree on the site; `None`
/// where no combination agrees or the nearest disagree. Up to `JOINT_LIMIT`
/// sites are settled jointly; beyond that each site is settled alone, the
/// others read by the precision of their listed positions, and the sites so
/// settled stand only where together they agree with the declared amounts
/// at least as nearly as the precision's reading.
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
    let n = sites.len();
    if n <= JOINT_LIMIT {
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
    } else {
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
}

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
                    if total[a.site] + total[b.site] <= 1.0 + 1e-3 {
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

// ---------------------------------------------------------------------------
// Settings the file leaves open.

/// Whether some row lies at a symmetry image of another row's position (the
/// listing is already expanded), and whether every image of every row lies
/// on a row.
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

/// Pick, among the settings the space-group names admit, the one the cell
/// and the atoms fit, with its operations: the cell must have the symmetry
/// of the setting (see [`symmetric_cell`]); then a listing already expanded
/// fits only its own setting; otherwise the setting with no atoms on top of
/// each other and orbits matching the listed multiplicities; then the one
/// nearest the cell's declared contents (`declared`, the formula times Z)
/// of those that agree with them (see [`departure`]); then the one whose
/// symmetry the cell has to its precision, the one the
/// file names (by Hall symbol or with its origin choice or axes), and the
/// reference setting. A choice among several is reported.
#[allow(clippy::too_many_arguments)]
fn settle(
    rows: &[Row],
    written: &WrittenCell,
    options: &CifOptions,
    declared: Option<&Contents>,
    tag: &str,
    value: &str,
    candidates: Vec<Candidate>,
    diagnostics: &mut Vec<Diagnostic>,
) -> Result<(Vec<SymOp>, Settled), Error> {
    let names: Vec<&str> = candidates.iter().map(|c| c.setting.name).collect();
    let mut fitting = Vec::with_capacity(candidates.len());
    let mut misfit = None;
    for candidate in candidates {
        match symmetric_cell(&candidate.operations, &written.parameters) {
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
    let others_misfit = fitting.len() < names.len();
    type Score = (bool, bool, usize, usize, u64, bool, bool, bool, usize);
    let mut scored: Vec<(Score, Candidate, Settled)> = Vec::with_capacity(fitting.len());
    for (index, (candidate, cell)) in fitting.into_iter().enumerate() {
        let lattice = cell_lattice(&cell)?;
        let assembly = assemble(rows, &candidate.operations, &lattice, options, declared);
        let (expanded, closed) = listing_fit(rows, &candidate.operations, options.site_tolerance);
        let nearness = declared.map_or(u64::MAX, |declared| {
            nearness(departure(&assembly.contents, declared))
        });
        let score = (
            expanded && !closed,
            !(expanded && closed),
            assembly.collisions,
            assembly.multiplicity_mismatches,
            nearness,
            !written.changes(&cell).is_empty(),
            !candidate.explicit,
            !candidate.setting.reference,
            index,
        );
        let settled = Settled {
            cell,
            lattice,
            assembly,
        };
        scored.push((score, candidate, settled));
    }
    scored.sort_by_key(|(score, ..)| *score);
    let mut scored = scored.into_iter();
    let (best, candidate, settled) = scored.next().expect("a setting fits the cell");
    let reason: String = match scored.next() {
        None if !others_misfit => return Ok((candidate.operations, settled)),
        None => "the cell does not have the symmetry of the others".into(),
        Some((runner_up, ..)) => {
            if best.0 != runner_up.0 {
                "the others do not map the already expanded listing onto itself".into()
            } else if best.1 != runner_up.1 {
                "the listing is already expanded and only this setting maps it onto itself".into()
            } else if best.2 != runner_up.2 {
                "the others put atoms on top of each other".into()
            } else if best.3 != runner_up.3 {
                "its orbits match the listed multiplicities".into()
            } else if best.4 != runner_up.4 && runner_up.4 == u64::MAX {
                "it holds the cell's declared contents".into()
            } else if best.4 != runner_up.4 {
                "it comes nearer the cell's declared contents".into()
            } else if best.5 != runner_up.5 {
                "the cell has its symmetry to the cell's precision".into()
            } else if best.6 != runner_up.6 {
                "the file names it".into()
            } else if best.7 != runner_up.7 {
                "it is the reference setting".into()
            } else {
                "it comes first in the table".into()
            }
        }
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
