//! Extraction: the cell, the cell's declared contents and the atom rows as
//! the file writes them, the atom types' oxidation numbers and the
//! anisotropic displacements joined to the rows (design document §5).

use super::{some_of, OCCUPANCY_ROUNDING, SIGNIFICANT_UNCERTAINTIES};
use crate::document::{Block, Column};
use crate::element::{parse_species, Element};
use crate::lattice::Lattice;
use crate::lexer::Value;
use crate::options::CifOptions;
use crate::sites::snap_thirds;
use crate::structure::{CellParameters, Diagnostic, DiagnosticKind};
use crate::Error;
use rustc_hash::FxHashMap;
use std::f64::consts::PI;

pub(super) const FRACT: [&str; 3] = [
    "_atom_site_fract_x",
    "_atom_site_fract_y",
    "_atom_site_fract_z",
];
pub(super) const CARTESIAN: [&str; 3] = [
    "_atom_site_cartn_x",
    "_atom_site_cartn_y",
    "_atom_site_cartn_z",
];

/// B = 8π²U: a displacement B per U, both in Å².
const B_PER_U: f64 = 8.0 * PI * PI;

/// A cell must be at least this thick, in Å, between each pair of faces.
const MIN_CELL_THICKNESS: f64 = 0.01;

/// What a block writes of its structure: the cell and its lattice, the
/// cell's declared contents and the atom rows.
pub(super) struct Extracted {
    pub(super) cell: WrittenCell,
    /// The lattice of the cell as written (see [`cell_lattice`]).
    pub(super) lattice: Lattice,
    /// The cell's contents the file declares (see [`declared_contents`]).
    pub(super) declared: Option<Contents>,
    pub(super) rows: Vec<Row>,
}

/// The block's cell and its lattice, declared contents and atom rows: an
/// error where it gives no cell or no atom sites, or a cell or a row that
/// cannot be read.
pub(super) fn extract(
    block: &Block<'_>,
    options: &CifOptions,
    diagnostics: &mut Vec<Diagnostic>,
) -> Result<Extracted, Error> {
    let cell = cell(block, diagnostics)?;
    let lattice = cell_lattice(&cell.parameters)?;
    let formula = formula_sum(block);
    let declared = formula
        .as_ref()
        .and_then(|formula| declared_contents(formula, block));
    let rows = rows(block, &lattice, options, formula.as_ref(), diagnostics)?;
    if rows.is_empty() {
        return Err(Error::cif("no atom sites"));
    }
    Ok(Extracted {
        cell,
        lattice,
        declared,
        rows,
    })
}

/// The lattice of a cell, which must be at least [`MIN_CELL_THICKNESS`]
/// thick between each pair of faces.
pub(crate) fn cell_lattice(cell: &CellParameters) -> Result<Lattice, Error> {
    let lattice =
        Lattice::from_parameters(cell.a, cell.b, cell.c, cell.alpha, cell.beta, cell.gamma)?;
    for hkl in [[1, 0, 0], [0, 1, 0], [0, 0, 1]] {
        if lattice.d_spacing(hkl) < MIN_CELL_THICKNESS {
            return Err(Error::cif(format!(
                "cell thinner than {MIN_CELL_THICKNESS} Å"
            )));
        }
    }
    Ok(lattice)
}

// ---------------------------------------------------------------------------
// Values.

/// A number as CIF writes it, with the standard uncertainty the file gives
/// it in parentheses: `0.25(3)` is 0.25 with 0.03.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Measured {
    pub(super) value: f64,
    /// 0 where the file gives none: the value is read as written.
    pub(super) uncertainty: f64,
    /// Half a unit of the last digit, the rounding of a value written with
    /// decimals (`0.25` is 0.25 to 0.005); 0 for a whole number (an
    /// occupancy of `1`, an angle of `90`), which is exact, and for a value
    /// the file leaves to the dictionary's default.
    rounding: f64,
}

impl Measured {
    /// A value the file leaves to the dictionary's default, exact.
    pub(super) fn exact(value: f64) -> Self {
        Measured {
            value,
            uncertainty: 0.0,
            rounding: 0.0,
        }
    }

    /// How far the value can lie from the one written: three standard
    /// uncertainties, the CIF dictionary's measure of a significant
    /// difference, where the file gives one; else its rounding.
    pub(super) fn precision(self) -> f64 {
        if self.uncertainty > 0.0 {
            SIGNIFICANT_UNCERTAINTIES * self.uncertainty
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
        Some((written, rest)) => {
            // The uncertainty is a suffix. Dropping text beyond a closing
            // parenthesis can discard an exponent and change the value.
            let Some(digits) = rest.strip_suffix(')') else {
                return Some(Err(()));
            };
            if digits.is_empty() || !digits.bytes().all(|c| c.is_ascii_digit()) {
                return Some(Err(()));
            }
            let Ok(digits) = digits.parse::<f64>() else {
                return Some(Err(()));
            };
            (written.trim(), digits)
        }
        None => (text, 0.0),
    };
    let Some(value) = written.parse::<f64>().ok().filter(|v| v.is_finite()) else {
        return Some(Err(()));
    };
    let (mantissa, exponent) = written
        .split_once(['e', 'E'])
        .map_or((written, 0), |(m, e)| (m, e.parse::<i32>().unwrap_or(0)));
    let decimals = mantissa.split_once('.').map_or(0, |(_, d)| d.len()) as i32;
    let unit = 10f64.powi(exponent.saturating_sub(decimals));
    let uncertainty = digits * unit;
    if !uncertainty.is_finite() {
        return Some(Err(()));
    }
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

// ---------------------------------------------------------------------------
// The cell.

/// The cell as the file writes it: its parameters, and how far each can
/// lie from the value written (see [`Measured::precision`]).
pub(super) struct WrittenCell {
    pub(super) parameters: CellParameters,
    precision: [f64; 6],
}

impl WrittenCell {
    /// The parameters `cell` changes by more than their precision, as the
    /// report gives them.
    pub(super) fn changes(&self, cell: &CellParameters) -> Vec<String> {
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
pub(super) fn parameters(cell: &CellParameters) -> [f64; 6] {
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

// ---------------------------------------------------------------------------
// The cell's contents.

/// Amounts by atomic number (deuterium counted as hydrogen), each with its
/// precision: how far the amount can lie from the one given.
pub(super) type Contents = FxHashMap<u8, (f64, f64)>;

/// Add `amount` of the element `z`, with its precision, to `contents`.
pub(super) fn add_amount(contents: &mut Contents, z: u8, (amount, precision): (f64, f64)) {
    let entry = contents.entry(z).or_insert((0.0, 0.0));
    entry.0 += amount;
    entry.1 += precision;
}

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
        add_amount(&mut contents, element.z(), (count, rounding));
    }
    (!contents.is_empty()).then_some(contents)
}

/// The cell's contents the file declares: its formula (see
/// [`formula_sum`]) times `_cell_formula_units_Z`, each precision times Z;
/// `None` without Z.
fn declared_contents(formula: &Contents, block: &Block<'_>) -> Option<Contents> {
    let z = number(block.value("_cell_formula_units_z")?)?.ok()?;
    if z <= 0.0 {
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
pub(super) fn off_by((have, spread): (f64, f64), (want, precision): (f64, f64)) -> Option<f64> {
    let off = (have - want).abs();
    (off <= spread + precision + OCCUPANCY_ROUNDING * (1.0 + want)).then_some(off)
}

/// How far contents read lie from the declared ones, in atoms of the cell
/// over all elements: `None` where an element's amounts do not agree (see
/// [`off_by`]).
pub(super) fn departure(have: &Contents, declared: &Contents) -> Option<f64> {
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
pub(super) fn nearness(departure: Option<f64>) -> u64 {
    departure.map_or(u64::MAX, |off| (off / OCCUPANCY_ROUNDING).round() as u64)
}

// ---------------------------------------------------------------------------
// Atom rows.

/// One row of the atom-site loop, as read.
pub(super) struct Row {
    pub(super) label: String,
    pub(super) element: Element,
    pub(super) oxidation: f64,
    pub(super) occupancy: Measured,
    /// The width of a modulated atom's crenel or sawtooth function, the
    /// fraction of the modulation's period in which it is present (see
    /// [`modulation_widths`]).
    pub(super) width: Option<Measured>,
    pub(super) u_iso: f64,
    pub(super) position: [f64; 3],
    /// How far each fractional coordinate can lie from the one written (see
    /// [`Measured::precision`]).
    pub(super) position_precision: [f64; 3],
    /// `_atom_site_site_symmetry_multiplicity`.
    pub(super) site_multiplicity: Option<usize>,
    /// `_atom_site_symmetry_multiplicity`, the name it replaces.
    pub(super) multiplicity: Option<usize>,
    /// `_atom_site_site_symmetry_order`.
    pub(super) site_symmetry_order: Option<usize>,
    /// A special-position constraint among the refinement flags (`S`): on
    /// a special position.
    pub(super) constrained: bool,
    /// A negative `_atom_site_disorder_group`, sites disordered about a
    /// special position: split around one.
    pub(super) disordered: bool,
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
    if let Some((matrix, vector)) = read("_atom_sites_fract_tran")? {
        // A singular transformation would collapse distinct positions.
        if inverse(&matrix).is_none() {
            return Err(Error::cif("_atom_sites_fract_tran_matrix has no inverse"));
        }
        return Ok((matrix, vector));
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

/// CIF atom types can use upper-case symbols. Normalize just the element
/// prefix and leave the charge, including its sign, to the species parser.
fn type_species(code: &str) -> Option<(Element, Option<i8>)> {
    let code = code.trim();
    let n = code.bytes().take_while(u8::is_ascii_alphabetic).count();
    if !(1..=2).contains(&n) {
        return None;
    }
    let mut normalized = code.to_owned();
    normalized[..1].make_ascii_uppercase();
    normalized[1..n].make_ascii_lowercase();
    let (element, charge) = parse_species(&normalized).ok()?;
    // A signed zero (Fe0+) is distinct from a bare element (Fe).
    Some((element, (n != code.len()).then_some(charge)))
}

#[derive(Default)]
struct OxidationStates {
    exact: FxHashMap<String, f64>,
    by_species: FxHashMap<(Element, Option<i8>), f64>,
    by_element: FxHashMap<Element, f64>,
}

impl OxidationStates {
    fn insert(&mut self, code: &str, number: f64) {
        self.exact.insert(code.to_owned(), number);
        if let Some(species) = type_species(code) {
            // Only an unambiguous number can supply a missing entry.
            let agree = |old: &mut f64| {
                if *old != number {
                    *old = 0.0;
                }
            };
            self.by_species
                .entry(species)
                .and_modify(agree)
                .or_insert(number);
            self.by_element
                .entry(species.0)
                .and_modify(agree)
                .or_insert(number);
        }
    }

    fn lookup(&self, code: &str, element: Element, label: bool) -> Option<f64> {
        if let Some(&number) = self.exact.get(code) {
            return Some(number);
        }
        let bare = self.by_species.get(&(element, None)).copied();
        // The hyphen in a label such as Fe1-A is punctuation. A malformed
        // charge such as Fe++3 must never borrow a bare element's number.
        let hyphenated = label
            && !code.contains('+')
            && code
                .split_once('-')
                .is_some_and(|(_, part)| part.starts_with(|c: char| c.is_ascii_alphabetic()));
        if !code.contains(['+', '-']) || hyphenated {
            return bare.or_else(|| self.by_element.get(&element).copied());
        }
        let (symbol, charge) = type_species(code)?;
        if symbol != element {
            return None;
        }
        self.by_species
            .get(&(element, charge))
            .copied()
            .or_else(|| bare.filter(|&number| Some(number) == charge.map(f64::from)))
    }
}

/// Oxidation numbers by exact type, including an explicit zero for a missing
/// number. Equivalent charge spellings and bare elements are fallbacks only
/// where all matching types agree. Unreadable values are returned to report.
fn oxidation_states(block: &Block<'_>) -> (OxidationStates, Vec<String>) {
    let mut out = OxidationStates::default();
    let mut unreadable = Vec::new();
    let (Some(symbols), Some(numbers)) = (
        block.column("_atom_type_symbol"),
        block.column("_atom_type_oxidation_number"),
    ) else {
        return (out, unreadable);
    };
    if !together(&symbols, &numbers) {
        unreadable.push(
            "_atom_type_symbol and _atom_type_oxidation_number are not given together".into(),
        );
        return (out, unreadable);
    }
    for (symbol, value) in symbols.iter().zip(numbers.iter()) {
        // An explicit placeholder or unreadable entry takes precedence
        // over a number from another type of the same element.
        let oxidation = match number(value) {
            Some(Ok(oxidation)) => oxidation,
            Some(Err(())) => {
                unreadable.push(format!("{} ({})", symbol.text, value.text));
                0.0
            }
            None => 0.0,
        };
        out.insert(&symbol.text, oxidation);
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

/// The atom-site loop's columns: the coordinates, with the file's
/// transformation of Cartesian ones into fractional ones, and the columns
/// read with them (see [`together`]).
struct AtomSiteColumns<'b, 'a> {
    coordinates: [Column<'b, 'a>; 3],
    cartesian: Option<Affine>,
    labels: Option<Column<'b, 'a>>,
    types: Option<Column<'b, 'a>>,
    occupancies: Option<Column<'b, 'a>>,
    b_iso: Option<Column<'b, 'a>>,
    u_iso: Option<Column<'b, 'a>>,
    calc: Option<Column<'b, 'a>>,
    site_multiplicities: Option<Column<'b, 'a>>,
    multiplicities: Option<Column<'b, 'a>>,
    orders: Option<Column<'b, 'a>>,
    position_flags: Option<Column<'b, 'a>>,
    flags: Option<Column<'b, 'a>>,
    disorder_groups: Option<Column<'b, 'a>>,
}

impl<'b, 'a> AtomSiteColumns<'b, 'a> {
    /// The block's atom-site columns: fractional coordinates, else Cartesian
    /// ones with the transformation to fractional ones the file gives, all
    /// three given together, and labels or type symbols.
    fn new(block: &'b Block<'a>) -> Result<Self, Error> {
        let (coordinates, cartesian) = match (
            FRACT.map(|tag| block.column(tag)),
            CARTESIAN.map(|tag| block.column(tag)),
        ) {
            ([Some(x), Some(y), Some(z)], _) => ([x, y, z], None),
            (_, [Some(x), Some(y), Some(z)]) => ([x, y, z], Some(to_fractional(block)?)),
            _ => return Err(Error::cif(
                "atom sites need _atom_site_fract_x, _y and _z, or _atom_site_Cartn_x, _y and _z",
            )),
        };
        let [xs, ys, zs] = coordinates;
        if !(together(&xs, &ys) && together(&xs, &zs)) {
            return Err(Error::cif(
                "the x, y and z coordinates are not given together",
            ));
        }
        let column = |tag: &str| block.column(tag).filter(|c| together(&xs, c));
        let columns = AtomSiteColumns {
            coordinates,
            cartesian,
            labels: column("_atom_site_label"),
            types: column("_atom_site_type_symbol"),
            occupancies: column("_atom_site_occupancy"),
            b_iso: column("_atom_site_b_iso_or_equiv"),
            u_iso: column("_atom_site_u_iso_or_equiv"),
            calc: column("_atom_site_calc_flag"),
            site_multiplicities: column("_atom_site_site_symmetry_multiplicity"),
            multiplicities: column("_atom_site_symmetry_multiplicity"),
            orders: column("_atom_site_site_symmetry_order"),
            position_flags: column("_atom_site_refinement_flags_posn"),
            flags: column("_atom_site_refinement_flags"),
            disorder_groups: column("_atom_site_disorder_group"),
        };
        if columns.labels.is_none() && columns.types.is_none() {
            return Err(Error::cif(
                "atom sites have neither _atom_site_label nor _atom_site_type_symbol",
            ));
        }
        Ok(columns)
    }

    /// The number of rows.
    fn len(&self) -> usize {
        self.coordinates[0].len()
    }
}

/// The rows that reading skips or reads in a way of its own, for the
/// report.
#[derive(Default)]
struct RowNotes {
    /// Rows giving a placeholder for a coordinate, skipped.
    placeholders: usize,
    /// Dummy atoms, skipped.
    dummies: Vec<String>,
    /// Rows of zero occupancy, skipped.
    empty: Vec<String>,
    /// Groups read as one atom.
    groups: Vec<String>,
    /// Codes read as their first letter, which the label or the formula
    /// names.
    settled: Vec<String>,
    /// Displacement parameters read as none.
    ignored: Vec<String>,
}

impl RowNotes {
    /// Report the notes, and the atom types whose oxidation numbers cannot
    /// be read (`unreadable_oxidation`).
    fn report(&self, unreadable_oxidation: &[String], diagnostics: &mut Vec<Diagnostic>) {
        if self.placeholders > 0 {
            diagnostics.push(Diagnostic::new(
                DiagnosticKind::PlaceholderRow,
                format!(
                    "{} atom row(s) give a placeholder (? or .) for a coordinate and are skipped",
                    self.placeholders
                ),
            ));
        }
        let mut report = |kind, items: &[String], what: &str| {
            if !items.is_empty() {
                diagnostics.push(Diagnostic::new(kind, format!("{}: {what}", some_of(items))));
            }
        };
        report(
            DiagnosticKind::DummyAtom,
            &self.dummies,
            "dummy atoms (_atom_site_calc_flag dum), skipped",
        );
        report(
            DiagnosticKind::ZeroOccupancy,
            &self.empty,
            "zero occupancy, skipped",
        );
        report(
            DiagnosticKind::PseudoAtom,
            &self.groups,
            "groups read as one atom: type symbols written as the group's formula as its first atom other than hydrogen, and Wat (water) as its oxygen",
        );
        report(
            DiagnosticKind::AmbiguousElement,
            &self.settled,
            "codes whose first two letters, the second a capital, name one element and whose first letter another; read as the first letter, which the row's label or the file's formula names",
        );
        report(
            DiagnosticKind::IgnoredDisplacement,
            &self.ignored,
            "displacement parameters read as none",
        );
        report(
            DiagnosticKind::IgnoredOxidationState,
            unreadable_oxidation,
            "oxidation numbers that cannot be read, read as none",
        );
    }
}

/// The atom rows as the block lists them: those giving a position, an
/// occupancy above 0 and an element. Dummy atoms, rows giving a placeholder
/// for a coordinate and rows of zero occupancy are skipped and reported; a
/// coordinate, an occupancy or an element that cannot be read is an error.
fn rows(
    block: &Block<'_>,
    lattice: &Lattice,
    options: &CifOptions,
    formula: Option<&Contents>,
    diagnostics: &mut Vec<Diagnostic>,
) -> Result<Vec<Row>, Error> {
    let columns = AtomSiteColumns::new(block)?;
    let (oxidation_numbers, unreadable_oxidation) = oxidation_states(block);
    let aniso = anisotropic(block);
    let widths = modulation_widths(block);
    let mut rows = Vec::with_capacity(columns.len());
    let mut notes = RowNotes::default();
    for i in 0..columns.len() {
        let label_value = at(&columns.labels, i);
        let type_value = at(&columns.types, i);
        let label = label_value
            .or(type_value)
            .map_or_else(|| format!("row {}", i + 1), |v| v.text.to_string());
        if at(&columns.calc, i).is_some_and(|v| v.text.eq_ignore_ascii_case("dum")) {
            notes.dummies.push(label);
            continue;
        }
        let raw = columns.coordinates.map(|c| c.get(i).expect("one loop"));
        if raw.iter().any(|v| v.is_placeholder()) {
            notes.placeholders += 1;
            continue;
        }
        let (position, position_precision) = position(
            raw,
            columns.cartesian.as_ref(),
            &label,
            options.frac_tolerance,
        )?;
        let occupancy = occupancy(at(&columns.occupancies, i), &label)?;
        if occupancy.value < 0.0 {
            return Err(Error::cif(format!(
                "{label}: negative occupancy {}",
                occupancy.value
            )));
        }
        if occupancy.value == 0.0 {
            notes.empty.push(label);
            continue;
        }
        let code = type_value.or(label_value).map_or("", |v| v.text.as_ref());
        let element = element(
            code,
            type_value.map(|v| v.text.as_ref()),
            type_value.and(label_value).map(|v| v.text.as_ref()),
            &label,
            formula,
            &mut notes,
        )?;
        let oxidation = oxidation_numbers
            .lookup(code, element, type_value.is_none())
            .unwrap_or(0.0);
        let u_iso = displacement(
            at(&columns.u_iso, i),
            at(&columns.b_iso, i),
            aniso.get(&label),
            lattice,
            &label,
            &mut notes.ignored,
        );
        let width = widths.get(&label).copied();
        rows.push(Row {
            label,
            element,
            oxidation,
            occupancy,
            width,
            u_iso,
            position,
            position_precision,
            site_multiplicity: count(at(&columns.site_multiplicities, i)),
            multiplicity: count(at(&columns.multiplicities, i)),
            site_symmetry_order: count(at(&columns.orders, i)),
            constrained: at(&columns.position_flags, i)
                .or_else(|| at(&columns.flags, i))
                .is_some_and(|v| v.text.contains('S')),
            disordered: at(&columns.disorder_groups, i).is_some_and(|v| {
                v.text
                    .strip_prefix('-')
                    .is_some_and(|group| !group.is_empty())
            }),
        });
    }
    notes.report(&unreadable_oxidation, diagnostics);
    Ok(rows)
}

/// A row's fractional position, coordinates within the thirds tolerance of
/// 1/3 or 2/3 snapped to them, and how far each coordinate can lie from the
/// one written (see [`Measured::precision`]): Cartesian coordinates
/// through the file's transformation, `cartesian`.
fn position(
    raw: [&Value<'_>; 3],
    cartesian: Option<&Affine>,
    label: &str,
    frac_tolerance: f64,
) -> Result<([f64; 3], [f64; 3]), Error> {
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
    if let Some((matrix, vector)) = cartesian {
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
    Ok((
        coordinates.map(|v| snap_thirds(v, frac_tolerance)),
        precision,
    ))
}

/// A row's occupancy: 1, the CIF dictionary's default, where it gives none.
fn occupancy(value: Option<&Value<'_>>, label: &str) -> Result<Measured, Error> {
    match value.map(measured) {
        None | Some(None) => Ok(Measured::exact(1.0)),
        Some(Some(Ok(v))) => Ok(v),
        Some(Some(Err(()))) => Err(Error::cif(format!(
            "{label}: occupancy {:?} is not a number",
            value.map_or("", |v| v.text.as_ref())
        ))),
    }
}

/// The element a row's code (its type symbol, else its label) names: a
/// group written as its formula as its first atom other than hydrogen, and
/// Wat (water) as its oxygen; else as [`element_readings`] reads the code,
/// of two the one [`settle_element`] settles by the row's own label (where
/// the code is its type symbol) or the file's formula. Groups and codes read
/// as their first letter are noted.
fn element(
    code: &str,
    type_symbol: Option<&str>,
    own_label: Option<&str>,
    label: &str,
    formula: Option<&Contents>,
    notes: &mut RowNotes,
) -> Result<Element, Error> {
    let group = water_oxygen(code)
        .map(|oxygen| vec![oxygen])
        .or_else(|| type_symbol.and_then(group_elements));
    if let Some(group) = group {
        let element = *group.iter().find(|e| e.z() != 1).unwrap_or(&group[0]);
        notes
            .groups
            .push(format!("{label} ({code} as {})", element.symbol()));
        return Ok(element);
    }
    match element_readings(code)[..] {
        [element] => Ok(element),
        [two, one] => {
            let element = settle_element([two, one], own_label, formula);
            if element == one {
                notes
                    .settled
                    .push(format!("{label} ({code} as {})", one.symbol()));
            }
            Ok(element)
        }
        _ => Err(Error::cif(format!("{label}: {code:?} names no element"))),
    }
}

/// A row's displacement U, in Å²: its U, else its B/8π², else U_eq from its
/// anisotropic displacement (`aniso`), the first of these that can be read;
/// 0 where it gives none, and where that one is negative or none can be
/// read, noted in `ignored`.
fn displacement(
    u_iso: Option<&Value<'_>>,
    b_iso: Option<&Value<'_>>,
    aniso: Option<&[f64; 6]>,
    lattice: &Lattice,
    label: &str,
    ignored: &mut Vec<String>,
) -> f64 {
    let given = [
        u_iso.and_then(number),
        b_iso.and_then(number).map(|r| r.map(|b| b / B_PER_U)),
        aniso.map(|u| Ok(u_equivalent(*u, lattice))),
    ];
    match given.iter().flatten().find(|r| r.is_ok()) {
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
    }
}

/// A count as a row lists a multiplicity or a site-symmetry order: a whole
/// number, at least 1.
fn count(value: Option<&Value<'_>>) -> Option<usize> {
    value
        .and_then(number)
        .and_then(Result::ok)
        .filter(|v| v.fract() == 0.0 && *v >= 1.0)
        .map(|v| v as usize)
}
