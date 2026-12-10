//! Symmetry: the operations a file lists, checked to form a group, or the
//! settings its space-group name admits in gemmi's table of settings; and
//! the setting a structure's operations are in.

use crate::document::Block;
use crate::spacegroups::{Setting, OPS, SETTINGS, SETTINGS_BY_HALL, SETTINGS_BY_SYMBOL};
use crate::structure::{Diagnostic, DiagnosticKind, SpaceGroupNames};
use crate::symop::{
    compose, same_modulo_lattice, table_operations, SymOp, TRANSLATION_DENOMINATOR,
};
use crate::Error;
use rustc_hash::{FxHashMap, FxHashSet};
use std::fmt::Write;

/// Data names of listed operations, in the order they are looked for: the
/// core dictionary's current name before the older one it replaces, which a
/// file giving both can hold a stray or partial list under.
const OPERATION_TAGS: [&str; 2] = [
    "_space_group_symop_operation_xyz",
    "_symmetry_equiv_pos_as_xyz",
];
/// Hermann-Mauguin symbol data names, in the order they are looked for.
const HERMANN_MAUGUIN_TAGS: [&str; 3] = [
    "_symmetry_space_group_name_h-m",
    "_space_group_name_h-m_alt",
    "_space_group_name_h-m_full",
];
/// The superspace operations of a modulated structure (msCIF),
/// `x1+1/2,x2,x3,x4`: their first three components are the operations of
/// its basic space group, which places the average structure.
const SUPERSPACE_OPERATION_TAG: &str = "_space_group_symop_ssg_operation_algebraic";
/// A modulated structure's superspace-group symbol, `Cmca(00g)s00`.
const SUPERSPACE_NAME_TAG: &str = "_space_group_ssg_name";
/// The operations of a magnetic structure (magCIF), `x,y,z,+1` with time
/// reversal last, and the centrings each is combined with.
const MAGNETIC_OPERATION_TAG: &str = "_space_group_symop_magn_operation_xyz";
const MAGNETIC_CENTRING_TAG: &str = "_space_group_symop_magn_centering_xyz";
const HALL_TAGS: [&str; 2] = ["_space_group_name_hall", "_symmetry_space_group_name_hall"];
const NUMBER_TAGS: [&str; 2] = ["_space_group_it_number", "_symmetry_int_tables_number"];

/// Listed translations within this of a multiple of 1/24, as rounded values
/// such as 0.3333 are, are read as that multiple: every space-group setting
/// translates by multiples of 1/24.
const TRANSLATION_TOLERANCE: f64 = 1e-3;

/// A translation within this many 24ths of a multiple of 1/24 is that
/// multiple, off by rounding: [`xyz`] writes it as a fraction.
const FRACTION_ROUNDING: f64 = 1e-9;

/// Where a structure's operations come from, before its atoms settle a
/// choice the file leaves open.
pub(crate) enum Source {
    /// Listed in the file under `tag`, and checked to form a group.
    Listed {
        tag: &'static str,
        operations: Vec<SymOp>,
    },
    /// The settings the space group named under `tag` admits, with distinct
    /// operations, in the table's order.
    Named {
        tag: &'static str,
        value: String,
        candidates: Vec<Candidate>,
    },
    /// The file gives no symmetry.
    Unspecified,
}

/// A setting a space-group name admits.
pub(crate) struct Candidate {
    pub(crate) setting: &'static Setting,
    pub(crate) operations: Vec<SymOp>,
    /// The file names this very setting: by Hall symbol, or by a
    /// Hermann-Mauguin symbol with its origin choice or axes.
    pub(crate) explicit: bool,
}

impl Candidate {
    fn new(index: u16, explicit: bool) -> Self {
        let setting = &SETTINGS[index as usize];
        Candidate {
            setting,
            operations: table_operations(setting.operations),
            explicit,
        }
    }
}

/// A setting's origin choice or axes: `"1"`, `"2"`, `"H"`, `"R"`, or `""`.
fn extension(name: &str) -> &str {
    name.rsplit_once(':').map_or("", |(_, e)| e)
}

/// Where the one non-trivial element of a full monoclinic symbol stands:
/// `P 1 21/c 1` is on b (1).
fn unique_axis(name: &str) -> Option<usize> {
    let parts: Vec<&str> = name.split_whitespace().collect();
    let &[_, p, q, r] = parts.as_slice() else {
        return None;
    };
    match (p != "1", q != "1", r != "1") {
        (true, false, false) => Some(0),
        (false, true, false) => Some(1),
        (false, false, true) => Some(2),
        _ => None,
    }
}

/// A setting's Hermann-Mauguin symbol without its origin choice or axes.
fn base_name(name: &str) -> &str {
    name.split(':').next().unwrap_or(name)
}

/// The first of `tags` (normalized) the block gives a value for, with the
/// value as written.
fn first_named(block: &Block<'_>, tags: &[&'static str]) -> Option<(&'static str, String)> {
    tags.iter().find_map(|&tag| {
        let value = block.value(tag)?;
        let text = value.text.trim();
        (!value.is_placeholder() && !text.is_empty()).then(|| (tag, text.to_string()))
    })
}

/// The space group as the block names it.
pub(crate) fn names(block: &Block<'_>) -> SpaceGroupNames {
    SpaceGroupNames {
        number: first_named(block, &NUMBER_TAGS).and_then(|(_, text)| table_number(&text)),
        hermann_mauguin: first_named(block, &HERMANN_MAUGUIN_TAGS).map(|(_, text)| text),
        hall: first_named(block, &HALL_TAGS).map(|(_, text)| text),
    }
}

fn table_number(text: &str) -> Option<u8> {
    let v: f64 = text.split('(').next()?.trim().parse().ok()?;
    (v.fract() == 0.0 && (1.0..=230.0).contains(&v)).then_some(v as u8)
}

/// Where the block's operations come from: the operations it lists, else
/// the spatial parts of its superspace or magnetic operations, else its
/// space-group names. Listed operations that cannot be read are an error.
/// Where the cell does not have the symmetry of the listed operations
/// (`fits`) but has that of a setting the names admit, as an R group's other
/// axes can, the names are read.
pub(crate) fn resolve(
    block: &Block<'_>,
    fits: impl Fn(&[SymOp]) -> bool,
    diagnostics: &mut Vec<Diagnostic>,
) -> Result<Source, Error> {
    for tag in OPERATION_TAGS
        .into_iter()
        .chain([SUPERSPACE_OPERATION_TAG, MAGNETIC_OPERATION_TAG])
    {
        let Some(column) = block.column(tag) else {
            continue;
        };
        let read = |parse: fn(&str) -> Result<SymOp, Error>| -> Result<Vec<SymOp>, Error> {
            column
                .iter()
                .filter(|v| !v.is_placeholder())
                .map(|v| parse(&v.text))
                .collect()
        };
        let parsed = match tag {
            SUPERSPACE_OPERATION_TAG => read(spatial_operation).map(distinct),
            MAGNETIC_OPERATION_TAG => {
                read(spatial_operation).and_then(|operations| centred(block, operations))
            }
            _ => read(SymOp::parse),
        };
        match parsed {
            Ok(operations) if operations.is_empty() => {}
            Ok(operations) => {
                let operations = checked_group(operations, tag, diagnostics)?;
                let named = named(block).ok().flatten();
                if !fits(&operations) {
                    let fitting =
                        named.filter(|n| n.candidates.iter().any(|c| fits(&c.operations)));
                    if let Some(named) = fitting {
                        diagnostics.push(Diagnostic::new(
                            DiagnosticKind::SpaceGroupMismatch,
                            format!(
                                "the cell does not have the symmetry of the operations under {tag} but has that of {} {:?}, which is read",
                                named.tag, named.value
                            ),
                        ));
                        diagnostics.extend(named.notes);
                        return Ok(Source::Named {
                            tag: named.tag,
                            value: named.value,
                            candidates: named.candidates,
                        });
                    }
                } else if let Some(named) = named {
                    if !named
                        .candidates
                        .iter()
                        .any(|c| same_group(&c.operations, &operations))
                    {
                        diagnostics.push(Diagnostic::new(
                            DiagnosticKind::SpaceGroupMismatch,
                            format!(
                                "the operations under {tag} are not those of {} {:?}; the listed operations are read",
                                named.tag, named.value
                            ),
                        ));
                    }
                }
                return Ok(Source::Listed { tag, operations });
            }
            Err(err) => return Err(Error::cif(format!("{tag}: {}", reason(&err)))),
        }
    }
    match named(block)? {
        Some(named) => {
            diagnostics.extend(named.notes);
            Ok(Source::Named {
                tag: named.tag,
                value: named.value,
                candidates: named.candidates,
            })
        }
        None => Ok(Source::Unspecified),
    }
}

/// The operation on atom positions of a superspace or magnetic operation:
/// its first three components, in which a superspace operation's x1, x2 and
/// x3 are x, y and z (`x1+1/2,-x2,x3,-x4` is `x+1/2,-y,z`) and a magnetic
/// operation's time reversal is left out (`-x,y,-z,-1` is `-x,y,-z`).
fn spatial_operation(text: &str) -> Result<SymOp, Error> {
    let components: Vec<&str> = text.trim().trim_matches(['\'', '"']).split(',').collect();
    if components.len() < 4 {
        return Err(Error::invalid(format!(
            "operation {text:?}: expected more than three components"
        )));
    }
    let spatial = components[..3]
        .join(",")
        .to_ascii_lowercase()
        .replace("x1", "x")
        .replace("x2", "y")
        .replace("x3", "z");
    if ["x4", "x5", "x6"].iter().any(|x| spatial.contains(x)) {
        return Err(Error::invalid(format!(
            "operation {text:?}: its first three components depend on the modulation's dimensions"
        )));
    }
    SymOp::parse(&spatial)
}

/// `operations` with repeats dropped, up to lattice translations: superspace
/// operations that differ in the modulation's dimensions alone are one
/// operation on positions.
fn distinct(operations: Vec<SymOp>) -> Vec<SymOp> {
    let mut out: Vec<SymOp> = Vec::with_capacity(operations.len());
    for op in operations {
        add_distinct(&mut out, op);
    }
    out
}

/// Add `op` to `operations` unless they hold it, up to lattice translations.
fn add_distinct(operations: &mut Vec<SymOp>, op: SymOp) {
    if !operations
        .iter()
        .any(|o| same_modulo_lattice(o, &op, TRANSLATION_TOLERANCE))
    {
        operations.push(op);
    }
}

/// A magnetic structure's operations on positions: each of its centrings
/// after each of `operations`, distinct. Translations near a multiple of
/// 1/24 are made exact first (see [`idealized`]), so that their rounding
/// does not add up in the products.
fn centred(block: &Block<'_>, operations: Vec<SymOp>) -> Result<Vec<SymOp>, Error> {
    let centrings: Vec<SymOp> = match block.column(MAGNETIC_CENTRING_TAG) {
        Some(column) => column
            .iter()
            .filter(|v| !v.is_placeholder())
            .map(|v| spatial_operation(&v.text).map(idealized))
            .collect::<Result<_, _>>()?,
        None => Vec::new(),
    };
    let operations = distinct(operations.into_iter().map(idealized).collect());
    if centrings.is_empty() {
        return Ok(operations);
    }
    let mut products = Vec::new();
    for centring in &distinct(centrings) {
        for op in &operations {
            let product = compose(centring, op).ok_or_else(|| {
                Error::invalid(format!(
                    "{} after {} overflows a rotation entry",
                    xyz(centring, ","),
                    xyz(op, ",")
                ))
            })?;
            add_distinct(&mut products, product);
        }
    }
    Ok(products)
}

/// An error's reason without its kind.
fn reason(err: &Error) -> String {
    match err {
        Error::Cif(message) | Error::Invalid(message) => message.clone(),
        other => other.to_string(),
    }
}

struct Named {
    tag: &'static str,
    value: String,
    candidates: Vec<Candidate>,
    notes: Vec<Diagnostic>,
}

/// The settings the block's space-group names admit: a Hall symbol's, else a
/// Hermann-Mauguin symbol's (narrowed by its origin choice or axes), else a
/// number's reference symbol's. Names that disagree are reported, and the
/// settings of each stay candidates for the atoms to settle. `None` when the
/// block names no space group.
fn named(block: &Block<'_>) -> Result<Option<Named>, Error> {
    let hall = first_named(block, &HALL_TAGS);
    let symbol = first_named(block, &HERMANN_MAUGUIN_TAGS)
        .or_else(|| first_named(block, &[SUPERSPACE_NAME_TAG]));
    let number = first_named(block, &NUMBER_TAGS);
    let mut notes = Vec::new();
    let unknown = |tag: &str, text: &str| format!("{tag} {text:?} is not in the table of settings");

    let hall_settings = hall
        .as_ref()
        .and_then(|(_, text)| lookup(&SETTINGS_BY_HALL, &hall_key(text)));
    let symbol_settings = symbol.as_ref().map(|(_, text)| symbol_settings(text));
    let symbol_explicit = symbol
        .as_ref()
        .is_some_and(|(_, text)| split_extension(text).1.is_some());
    let number_value = number.as_ref().and_then(|(_, text)| table_number(text));

    let (tag, value, mut candidates) = if let (Some((tag, text)), Some(found)) =
        (&hall, hall_settings)
    {
        let mut candidates: Vec<Candidate> =
            found.iter().map(|&i| Candidate::new(i, true)).collect();
        match (&symbol, &symbol_settings) {
            (Some((symbol_tag, symbol_text)), Some(Some(others))) => {
                let agree = others.iter().any(|&i| {
                    let operations = table_operations(SETTINGS[i as usize].operations);
                    candidates
                        .iter()
                        .any(|c| same_group(&c.operations, &operations))
                });
                if !agree {
                    notes.push(Diagnostic::new(
                        DiagnosticKind::SpaceGroupMismatch,
                        format!("{tag} {text:?} and {symbol_tag} {symbol_text:?} name different settings; the atoms decide"),
                    ));
                    candidates.extend(others.iter().map(|&i| Candidate::new(i, symbol_explicit)));
                }
            }
            (Some((symbol_tag, symbol_text)), Some(None)) => notes.push(Diagnostic::new(
                DiagnosticKind::SpaceGroupMismatch,
                format!(
                    "{}; the Hall symbol is read",
                    unknown(symbol_tag, symbol_text)
                ),
            )),
            _ => {}
        }
        (*tag, text.clone(), candidates)
    } else {
        if let Some((tag, text)) = &hall {
            notes.push(Diagnostic::new(
                DiagnosticKind::SpaceGroupMismatch,
                format!("{}; the other names are read", unknown(tag, text)),
            ));
        }
        match (&symbol, &symbol_settings, number_value) {
            (Some((tag, text)), Some(Some(found)), _) => (
                *tag,
                text.clone(),
                found
                    .iter()
                    .map(|&i| Candidate::new(i, symbol_explicit))
                    .collect(),
            ),
            (Some((tag, text)), _, Some(n)) => {
                notes.push(Diagnostic::new(
                    DiagnosticKind::SpaceGroupMismatch,
                    format!("{}; the number {n} is read", unknown(tag, text)),
                ));
                let (number_tag, number_text) = number.clone().expect("a number was read");
                (number_tag, number_text, number_settings(n))
            }
            (Some((tag, text)), _, None) => return Err(Error::cif(unknown(tag, text))),
            (None, _, Some(n)) => {
                let (number_tag, number_text) = number.clone().expect("a number was read");
                (number_tag, number_text, number_settings(n))
            }
            (None, _, None) => match (&hall, &number) {
                (Some((tag, text)), _) => return Err(Error::cif(unknown(tag, text))),
                (None, Some((tag, text))) => {
                    return Err(Error::cif(format!(
                        "{tag} {text:?} is not a space-group number"
                    )))
                }
                (None, None) => return Ok(None),
            },
        }
    };
    if let Some(n) = number_value {
        if !candidates.iter().any(|c| c.setting.number == n) {
            notes.push(Diagnostic::new(
                DiagnosticKind::SpaceGroupMismatch,
                format!(
                    "{tag} {value:?} names space group {}, but the number given is {n}; the atoms decide",
                    candidates[0].setting.number
                ),
            ));
            candidates.extend(number_settings(n));
        }
    }

    // The other origin choice or axes of a named setting stay candidates, for
    // when the atoms contradict the name.
    let siblings: Vec<Candidate> = candidates
        .iter()
        .filter(|c| c.explicit)
        .flat_map(|c| {
            let base = base_name(c.setting.name);
            let number = c.setting.number;
            SETTINGS
                .iter()
                .enumerate()
                .filter(move |(_, s)| s.number == number && base_name(s.name) == base)
        })
        .map(|(i, _)| Candidate::new(i as u16, false))
        .collect();
    candidates.extend(siblings);

    // Settings with the same operations are one choice.
    let mut distinct: Vec<Candidate> = Vec::new();
    for candidate in candidates.drain(..) {
        if !distinct
            .iter()
            .any(|d| same_group(&d.operations, &candidate.operations))
        {
            distinct.push(candidate);
        }
    }
    Ok(Some(Named {
        tag,
        value,
        candidates: distinct,
        notes,
    }))
}

fn lookup(table: &'static [(&'static str, &'static [u16])], key: &str) -> Option<&'static [u16]> {
    table
        .binary_search_by(|(k, _)| (*k).cmp(key))
        .ok()
        .map(|i| table[i].1)
}

/// A Hermann-Mauguin symbol as the table indexes it: no whitespace or
/// underscores, lowercase.
fn symbol_key(symbol: &str) -> String {
    symbol
        .chars()
        .filter(|c| !c.is_whitespace() && *c != '_')
        .flat_map(char::to_lowercase)
        .collect()
}

/// A Hall symbol as the table indexes it: whitespace collapsed to single
/// spaces (they separate generators: `P 32` is not `P 3 2`), lowercase.
fn hall_key(symbol: &str) -> String {
    symbol
        .split_whitespace()
        .collect::<Vec<_>>()
        .join(" ")
        .to_lowercase()
}

/// The settings a Hermann-Mauguin symbol admits, narrowed by its origin
/// choice or axes when it gives them (`R -3:H`, `R -3 H`, `F d -3 m:2`;
/// `:S` and `:Z` are origin choices 1 and 2). A short monoclinic symbol is
/// on unique axis b where the table knows it so (`P 21/c` is `P 1 21/c 1`);
/// `:a`, `:b` and `:c` put it on that axis (`P 2/m:c` is `P 1 1 2/m`), and
/// one the table does not know on b admits every axis that has it (`P 21/b`
/// is `P 1 1 21/b` or `P 21/b 1 1`).
fn symbol_settings(symbol: &str) -> Option<Vec<u16>> {
    let (base, choice) = split_extension(symbol);
    if let Some(axis) = choice.as_deref().and_then(axis_choice) {
        return monoclinic_settings(base, Some(axis));
    }
    let key = symbol_key(base);
    let found = lookup(&SETTINGS_BY_SYMBOL, &key).or_else(|| {
        // Older tables print the cubic groups m-3 and m-3m without the bar:
        // F d 3 m is F d -3 m.
        let bytes = key.as_bytes();
        let old_cubic = bytes.len() >= 3
            && b"pifabcr".contains(&bytes[0])
            && b"mnda".contains(&bytes[1])
            && bytes[2] == b'3';
        old_cubic
            .then(|| lookup(&SETTINGS_BY_SYMBOL, &format!("{}-{}", &key[..2], &key[2..])))
            .flatten()
    });
    let Some(found) = found else {
        return choice
            .is_none()
            .then(|| monoclinic_settings(base, None))
            .flatten();
    };
    let found: Vec<u16> = match choice {
        Some(choice) => found
            .iter()
            .copied()
            .filter(|&i| extension(SETTINGS[i as usize].name).eq_ignore_ascii_case(&choice))
            .collect(),
        None => found.to_vec(),
    };
    (!found.is_empty()).then_some(found)
}

/// The unique axis a monoclinic extension names, as `split_extension` gives
/// it: `:a`, `:b` or `:c`, alone or with the International Tables' cell
/// choice and sign (`:b1`, `:-c2`), which the symbol's own lattice and glide
/// letters already give.
fn axis_choice(choice: &str) -> Option<usize> {
    let choice = choice.strip_prefix('-').unwrap_or(choice);
    let (axis, cell) = choice.split_at_checked(1)?;
    if !matches!(cell, "" | "1" | "2" | "3") {
        return None;
    }
    match axis {
        "A" => Some(0),
        "B" => Some(1),
        "C" => Some(2),
        _ => None,
    }
}

/// The settings of a monoclinic symbol on its unique axis: a short symbol
/// (`P 21/c`, or `P21/c` without its space) placed on `axis`, or on every
/// axis that has it, b first; a full one (`P 1 21/c 1`) as written, when
/// that is `axis`.
fn monoclinic_settings(symbol: &str, axis: Option<usize>) -> Option<Vec<u16>> {
    let parts: Vec<&str> = match symbol.split_whitespace().collect::<Vec<_>>().as_slice() {
        &[compact] => {
            let (lattice, element) = compact.split_at_checked(1)?;
            vec![lattice, element]
        }
        parts => parts.to_vec(),
    };
    let found: Vec<u16> = match parts.as_slice() {
        &[lattice, element] => {
            let axes: &[usize] = match &axis {
                Some(a) => std::slice::from_ref(a),
                None => &[1, 2, 0],
            };
            axes.iter()
                .flat_map(|&a| {
                    let mut full = [lattice, "1", "1", "1"];
                    full[a + 1] = element;
                    lookup(&SETTINGS_BY_SYMBOL, &symbol_key(&full.join(" ")))
                        .into_iter()
                        .flatten()
                        .copied()
                })
                .collect()
        }
        [_, _, _, _] => lookup(&SETTINGS_BY_SYMBOL, &symbol_key(symbol))?
            .iter()
            .copied()
            .filter(|&i| axis.is_none_or(|a| unique_axis(SETTINGS[i as usize].name) == Some(a)))
            .collect(),
        _ => return None,
    };
    (!found.is_empty()).then_some(found)
}

/// A Hermann-Mauguin symbol and its origin choice, axes or unique axis. A
/// superspace group's symbol gives its basic space group before the wave
/// vector in parentheses (`Cmca(00g)s00` is `Cmca`); no space-group symbol
/// has parentheses of its own.
fn split_extension(symbol: &str) -> (&str, Option<String>) {
    let symbol = symbol
        .split_once('(')
        .map_or(symbol, |(basic, _)| basic)
        .trim();
    let normalize = |e: &str| match e.trim().to_ascii_uppercase().as_str() {
        "S" => "1".to_string(),
        "Z" => "2".to_string(),
        other => other.to_string(),
    };
    if let Some((base, choice)) = symbol.rsplit_once(':') {
        return (base.trim(), Some(normalize(choice)));
    }
    if let Some((base, last)) = symbol.rsplit_once(char::is_whitespace) {
        if matches!(last, "H" | "R" | "h" | "r") && base.contains(char::is_whitespace) {
            return (base.trim(), Some(normalize(last)));
        }
    }
    (symbol, None)
}

/// The settings of number `n` that share its reference setting's symbol:
/// that setting and its other origin choice or axes.
fn number_settings(n: u8) -> Vec<Candidate> {
    let reference = SETTINGS
        .iter()
        .find(|s| s.number == n && s.reference)
        .expect("every number has a reference setting");
    SETTINGS
        .iter()
        .enumerate()
        .filter(|(_, s)| s.number == n && base_name(s.name) == base_name(reference.name))
        .map(|(i, _)| Candidate::new(i as u16, false))
        .collect()
}

/// `op` with translations near a multiple of 1/24 made exact.
fn idealized(op: SymOp) -> SymOp {
    SymOp {
        rotation: op.rotation,
        translation: op
            .translation
            .map(|t| nearest_multiple(t).map_or(t, |k| k / f64::from(TRANSLATION_DENOMINATOR))),
    }
}

/// The multiple of 1/24 that `t` lies within the tolerance of, as a whole
/// number of 24ths; `None` where it lies within the tolerance of none.
fn nearest_multiple(t: f64) -> Option<f64> {
    let steps = f64::from(TRANSLATION_DENOMINATOR);
    let multiple = (t * steps).round();
    ((t * steps - multiple).abs() <= steps * TRANSLATION_TOLERANCE).then_some(multiple)
}

/// The same operations up to order and lattice translations.
pub(crate) fn same_group(a: &[SymOp], b: &[SymOp]) -> bool {
    a.len() == b.len()
        && a.iter().all(|x| {
            b.iter()
                .any(|y| same_modulo_lattice(x, y, TRANSLATION_TOLERANCE))
        })
}

/// Listed operations with near-1/24 translations made exact and repeats
/// dropped, checked to form a group up to lattice translations.
fn checked_group(
    operations: Vec<SymOp>,
    tag: &str,
    diagnostics: &mut Vec<Diagnostic>,
) -> Result<Vec<SymOp>, Error> {
    let mut unique: Vec<SymOp> = Vec::with_capacity(operations.len());
    let mut repeats = 0;
    for op in operations.into_iter().map(idealized) {
        if unique
            .iter()
            .any(|u| same_modulo_lattice(u, &op, TRANSLATION_TOLERANCE))
        {
            repeats += 1;
        } else {
            unique.push(op);
        }
    }
    if repeats > 0 {
        diagnostics.push(Diagnostic::new(
            DiagnosticKind::DuplicateOperation,
            format!("{tag} lists {repeats} operation(s) more than once; each is read once"),
        ));
    }
    check_group(&unique).map_err(|why| Error::cif(format!("{tag}: {why}")))?;
    Ok(unique)
}

/// Whether `operations` hold each operation once and form a group, up to
/// lattice translations: a repeated operation, or a product of two that is
/// not among them, is the reason they do not.
pub(crate) fn check_group(operations: &[SymOp]) -> Result<(), String> {
    for (i, op) in operations.iter().enumerate() {
        if operations[..i]
            .iter()
            .any(|other| same_modulo_lattice(other, op, TRANSLATION_TOLERANCE))
        {
            return Err(format!("the operations give {} twice", xyz(op, ",")));
        }
    }
    let mut by_rotation: FxHashMap<[[i32; 3]; 3], Vec<&SymOp>> = FxHashMap::default();
    for op in operations {
        by_rotation.entry(op.rotation).or_default().push(op);
    }
    for a in operations {
        for b in operations {
            let Some(c) = compose(a, b) else {
                return Err(format!(
                    "the operations do not form a group: {} after {} overflows a rotation entry",
                    xyz(a, ","),
                    xyz(b, ",")
                ));
            };
            let listed = by_rotation.get(&c.rotation).is_some_and(|ops| {
                ops.iter()
                    .any(|op| same_modulo_lattice(op, &c, TRANSLATION_TOLERANCE))
            });
            if !listed {
                return Err(format!(
                    "the operations do not form a group: {} after {} gives {}, which is not listed",
                    xyz(a, ","),
                    xyz(b, ","),
                    xyz(&c, ",")
                ));
            }
        }
    }
    Ok(())
}

/// An operation as the table stores it: its rotation entries and its
/// translation in 24ths, from 0 to 23. `None` for a translation farther
/// than the tolerance from a multiple of 1/24, which no setting has.
fn table_key(op: &SymOp) -> Option<([i32; 9], [i32; 3])> {
    let mut translation = [0; 3];
    for (k, t) in translation.iter_mut().zip(op.translation) {
        let multiple = nearest_multiple(t)?;
        *k = (multiple as i64).rem_euclid(i64::from(TRANSLATION_DENOMINATOR)) as i32;
    }
    let r = op.rotation;
    let rotation = [
        r[0][0], r[0][1], r[0][2], r[1][0], r[1][1], r[1][2], r[2][0], r[2][1], r[2][2],
    ];
    Some((rotation, translation))
}

/// The setting `operations` are in: the first setting of the table with
/// these operations, each once, up to lattice translations. `None` where no
/// setting has them, as for a primitive cell of a centred group, a supercell
/// or an origin no setting uses.
pub(crate) fn setting_of(operations: &[SymOp]) -> Option<&'static Setting> {
    let keys = operations
        .iter()
        .map(table_key)
        .collect::<Option<FxHashSet<_>>>()?;
    if keys.len() != operations.len() {
        return None;
    }
    SETTINGS.iter().find(|setting| {
        setting.operations.len() == keys.len()
            && setting.operations.iter().all(|&i| {
                let (rotation, translation) = OPS[i as usize];
                keys.contains(&(rotation.map(i32::from), translation.map(i32::from)))
            })
    })
}

/// An operation as CIF writes it, its three parts joined by `separator`:
/// `-x+1/2,y,-z` with `","`. Translations that are multiples of 1/24 are
/// fractions, others decimals.
pub(crate) fn xyz(op: &SymOp, separator: &str) -> String {
    let mut out = String::new();
    for i in 0..3 {
        if i > 0 {
            out.push_str(separator);
        }
        let start = out.len();
        // A term's sign: `-`, or `+` after an earlier term.
        let sign = |out: &mut String, negative: bool| {
            if negative {
                out.push('-');
            } else if out.len() > start {
                out.push('+');
            }
        };
        for (j, axis) in ['x', 'y', 'z'].into_iter().enumerate() {
            let c = op.rotation[i][j];
            if c == 0 {
                continue;
            }
            sign(&mut out, c < 0);
            if c.unsigned_abs() != 1 {
                let _ = write!(out, "{}", c.unsigned_abs());
            }
            out.push(axis);
        }
        let t = op.translation[i];
        let k = t * f64::from(TRANSLATION_DENOMINATOR);
        if !k.is_finite() || (k - k.round()).abs() >= FRACTION_ROUNDING {
            sign(&mut out, t < 0.0);
            let _ = write!(out, "{}", t.abs());
        } else if k.round() != 0.0 {
            let n = k.round() as i64;
            let denominator = i64::from(TRANSLATION_DENOMINATOR);
            let g = gcd(n.abs(), denominator);
            sign(&mut out, n < 0);
            let _ = write!(out, "{}", n.abs() / g);
            if g != denominator {
                let _ = write!(out, "/{}", denominator / g);
            }
        }
        if out.len() == start {
            out.push('0');
        }
    }
    out
}

/// The greatest common divisor; 1 for two zeros.
pub(crate) fn gcd(a: i64, b: i64) -> i64 {
    if b == 0 {
        a.max(1)
    } else {
        gcd(b, a % b)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::document;

    fn block(text: &str) -> Block<'_> {
        document::parse(text).unwrap().remove(0)
    }

    fn settings(source: &Source) -> Vec<&'static str> {
        match source {
            Source::Named { candidates, .. } => candidates.iter().map(|c| c.setting.name).collect(),
            _ => panic!("not a named group"),
        }
    }

    #[test]
    fn listed_operations_must_form_a_group() {
        let mut diagnostics = Vec::new();
        let text = "data_x\nloop_\n_space_group_symop_operation_xyz\n'x,y,z'\n'-x,-y,-z'\n'x,y,z'\n'x+0.3333,y+0.6667,z+0.6667'\n'x+0.6667,y+0.3333,z+0.3333'\n'-x+0.3333,-y+0.6667,-z+0.6667'\n'-x+0.6667,-y+0.3333,-z+0.3333'\n";
        let Source::Listed { operations, .. } =
            resolve(&block(text), |_| true, &mut diagnostics).unwrap()
        else {
            panic!("listed")
        };
        assert_eq!(operations.len(), 6);
        assert_eq!(operations[2].translation, [1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0]);
        assert_eq!(diagnostics[0].kind, DiagnosticKind::DuplicateOperation);

        let broken = "data_x\nloop_\n_symmetry_equiv_pos_as_xyz\nx,y,z\n-x,y+1/2,-z\nx+1/2,y,z\n";
        let err = resolve(&block(broken), |_| true, &mut Vec::new())
            .err()
            .unwrap()
            .to_string();
        assert!(err.contains("do not form a group"), "{err}");
    }

    #[test]
    fn unreadable_operations_are_an_error() {
        // A name does not stand in for operations that cannot be read.
        let text = "data_x\n_symmetry_space_group_name_H-M 'P -1'\nloop_\n_symmetry_equiv_pos_as_xyz\n'x,y'\n";
        let err = resolve(&block(text), |_| true, &mut Vec::new())
            .err()
            .unwrap()
            .to_string();
        assert!(
            err.starts_with("CIF error: _symmetry_equiv_pos_as_xyz: "),
            "{err}"
        );
    }

    #[test]
    fn names_resolve_to_settings() {
        let resolve_text = |names: &str| {
            let mut diagnostics = Vec::new();
            let source = resolve(
                &block(&format!("data_x\n{names}")),
                |_| true,
                &mut diagnostics,
            )
            .unwrap();
            (settings(&source), diagnostics)
        };
        assert_eq!(
            resolve_text("_symmetry_space_group_name_H-M 'R -3'").0,
            ["R -3:H", "R -3:R"]
        );
        // An explicit origin choice or axes come first; the other stays a
        // candidate for when the atoms contradict it.
        assert_eq!(
            resolve_text("_symmetry_space_group_name_H-M 'R -3 :R'").0,
            ["R -3:R", "R -3:H"]
        );
        assert_eq!(
            resolve_text("_symmetry_space_group_name_H-M 'R -3 H'").0,
            ["R -3:H", "R -3:R"]
        );
        assert_eq!(
            resolve_text("_space_group_name_H-M_alt 'F d -3 m:S'").0,
            ["F d -3 m:1", "F d -3 m:2"]
        );
        assert_eq!(
            resolve_text("_space_group_name_H-M_alt 'F d 3 m'").0,
            ["F d -3 m:1", "F d -3 m:2"]
        );
        assert_eq!(
            resolve_text("_space_group_name_H-M_alt 'C m c e'").0,
            ["C m c a"]
        );
        // A superspace group's symbol gives its basic space group.
        assert_eq!(
            resolve_text("_space_group_ssg_name 'Cmca(00g)s00'\n_symmetry_space_group_name_H-M 'Cmca(00g)s00'").0,
            ["C m c a"]
        );
        assert_eq!(
            resolve_text("_space_group_ssg_name 'Cmca(00g)s00'").0,
            ["C m c a"]
        );
        assert_eq!(
            resolve_text("_space_group_name_Hall '-R 3'").0,
            ["R -3:H", "R -3:R"]
        );
        assert_eq!(resolve_text("_space_group_name_Hall 'P 32'").0, ["P 32"]);
        assert_eq!(
            resolve_text("_space_group_name_Hall 'P 3 2'").0,
            ["P 3 1 2"]
        );
        assert_eq!(
            resolve_text("_space_group_IT_number 227").0,
            ["F d -3 m:1", "F d -3 m:2"]
        );
        // Names that disagree are reported, and both stay candidates.
        let (found, notes) =
            resolve_text("_space_group_name_Hall '-P 2ybc'\n_symmetry_space_group_name_H-M 'P -1'");
        assert_eq!(found, ["P 1 21/c 1", "P -1"]);
        assert_eq!(notes[0].kind, DiagnosticKind::SpaceGroupMismatch);
        assert!(
            notes[0].message.ends_with("the atoms decide"),
            "{}",
            notes[0].message
        );
    }

    #[test]
    fn monoclinic_symbols_stand_on_their_unique_axis() {
        let resolve_text = |names: &str| {
            resolve(
                &block(&format!("data_x\n{names}")),
                |_| true,
                &mut Vec::new(),
            )
            .map(|source| settings(&source))
            .map_err(|e| e.to_string())
        };
        // A short symbol the table knows is on axis b; :a, :b and :c place
        // it, and a full symbol, on that axis.
        assert_eq!(
            resolve_text("_symmetry_space_group_name_H-M 'P 21/c'").unwrap(),
            ["P 1 21/c 1"]
        );
        assert_eq!(
            resolve_text("_symmetry_space_group_name_H-M 'P 2/m :b'").unwrap(),
            ["P 1 2/m 1"]
        );
        assert_eq!(
            resolve_text("_space_group_name_H-M_alt 'P 2/m:c'").unwrap(),
            ["P 1 1 2/m"]
        );
        assert_eq!(
            resolve_text("_symmetry_space_group_name_H-M 'P 21/c:a'").unwrap(),
            ["P 21/c 1 1"]
        );
        assert_eq!(
            resolve_text("_symmetry_space_group_name_H-M 'P 1 21/c 1:b'").unwrap(),
            ["P 1 21/c 1"]
        );
        // The International Tables' cell choice and sign after the axis add
        // nothing the symbol's own letters do not give; a symbol written
        // without its space reads as with it.
        assert_eq!(
            resolve_text("_symmetry_space_group_name_H-M 'C 1 2/c 1 :b1'").unwrap(),
            ["C 1 2/c 1"]
        );
        assert_eq!(
            resolve_text("_symmetry_space_group_name_H-M 'P 21/c :-b1'").unwrap(),
            ["P 1 21/c 1"]
        );
        assert_eq!(
            resolve_text("_symmetry_space_group_name_H-M 'P21/c'").unwrap(),
            ["P 1 21/c 1"]
        );
        // A short symbol unknown on axis b admits every axis that has it.
        assert_eq!(
            resolve_text("_symmetry_space_group_name_H-M 'P 21/b'").unwrap(),
            ["P 1 1 21/b", "P 21/b 1 1"]
        );
        // A placement that does not exist is not in the table.
        for names in [
            "_symmetry_space_group_name_H-M 'P 21/b :b'",
            "_symmetry_space_group_name_H-M 'P 1 21/c 1:c'",
        ] {
            let err = resolve_text(names).unwrap_err();
            assert!(err.contains("not in the table of settings"), "{err}");
        }
    }

    #[test]
    fn unknown_names_are_errors() {
        let err = resolve(
            &block("data_x\n_symmetry_space_group_name_H-M 'Q 9'"),
            |_| true,
            &mut Vec::new(),
        )
        .err()
        .unwrap()
        .to_string();
        assert!(err.contains("not in the table of settings"), "{err}");
    }

    #[test]
    fn operations_print_as_cif_writes_them() {
        let print = |text: &str| xyz(&SymOp::parse(text).unwrap(), ", ");
        assert_eq!(print("-x+1/2,y,-z"), "-x+1/2, y, -z");
        assert_eq!(print("x-y, x, z+5/6"), "x-y, x, z+5/6");
        assert_eq!(print("2x-y, x-1/2, z+0.1"), "2x-y, x-1/2, z+0.1");
        assert_eq!(
            xyz(&SymOp::parse("-x+1/2, y, -z").unwrap(), ","),
            "-x+1/2,y,-z"
        );
    }

    #[test]
    fn operations_name_their_setting() {
        let setting = |names: &str| {
            let Source::Named { candidates, .. } = resolve(
                &block(&format!("data_x\n{names}")),
                |_| true,
                &mut Vec::new(),
            )
            .unwrap() else {
                panic!("a named group")
            };
            setting_of(&candidates[0].operations).map(|s| (s.name, s.hall))
        };
        assert_eq!(
            setting("_space_group_name_Hall '-P 2yn'"),
            Some(("P 1 21/n 1", "-P 2yn"))
        );
        assert_eq!(
            setting("_space_group_name_H-M_alt 'F d -3 m:2'"),
            Some(("F d -3 m:2", "-F 4vw 2vw 3"))
        );
        assert_eq!(
            setting("_space_group_name_H-M_alt 'R -3 m:R'"),
            Some(("R -3 m:R", "-P 3* 2"))
        );
        // Operations equal up to lattice translations and order, and
        // translations rounded within the tolerance, are the setting's.
        let shifted: Vec<SymOp> = [
            "-x+1/2,-y,z+1/2",
            "x,y,z",
            "x+0.4999,-y+1/2,-z",
            "-x,y+1/2,-z-1/2",
        ]
        .iter()
        .map(|text| SymOp::parse(text).unwrap())
        .collect();
        assert_eq!(setting_of(&shifted).map(|s| s.name), Some("P 21 21 21"));
        // A setting holds each operation once; no setting has an origin off
        // the 1/24 grid or a pure translation that is no centring.
        let twice = [SymOp::IDENTITY, SymOp::IDENTITY];
        assert!(setting_of(&twice).is_none());
        let supercell = ["x,y,z", "x+1/2,y,z"].map(|text| SymOp::parse(text).unwrap());
        assert!(setting_of(&supercell).is_none());
        let off_grid = ["x,y,z", "-x+0.1,-y,-z"].map(|text| SymOp::parse(text).unwrap());
        assert!(setting_of(&off_grid).is_none());
    }

    #[test]
    fn a_group_holds_each_operation_once_and_every_product() {
        let ops = |texts: &[&str]| -> Vec<SymOp> {
            texts.iter().map(|t| SymOp::parse(t).unwrap()).collect()
        };
        assert_eq!(check_group(&ops(&["x,y,z", "-x,-y,-z"])), Ok(()));
        assert_eq!(
            check_group(&ops(&["x,y,z", "-x,-y,-z", "-x+1,-y,-z"])),
            Err("the operations give -x+1,-y,-z twice".to_string())
        );
        assert_eq!(
            check_group(&ops(&["x,y,z", "x+1/3,y,z"])),
            Err("the operations do not form a group: x+1/3,y,z after x+1/3,y,z gives x+2/3,y,z, which is not listed".to_string())
        );
        // Entries too large to compose are no group, not an overflow.
        let mut huge = SymOp::IDENTITY;
        huge.rotation[0][0] = 50000;
        assert_eq!(
            check_group(&[SymOp::IDENTITY, huge]),
            Err("the operations do not form a group: 50000x,y,z after 50000x,y,z overflows a rotation entry".to_string())
        );
    }

    #[test]
    fn the_least_rotation_entry_is_written() {
        let op = SymOp::parse("x-2147483648y,y,z").unwrap();
        assert_eq!(xyz(&op, ","), "x-2147483648y,y,z");
    }
}
