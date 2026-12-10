//! Node.js bindings: crystal structures from CIF text or files, as plain
//! objects that survive JSON and structured cloning, and plain objects of
//! that shape written as CIF.

use cifmi::{CellParameters, CifOptions, Element, Occupant, SymOp, SymmetrySource as Source};
use napi::bindgen_prelude::AsyncTask;
use napi::{Env, JsError, Task};
use napi_derive::napi;

/// How to read a CIF; every field is optional.
#[napi(object)]
#[derive(Default, Clone)]
pub struct ReadOptions {
    /// The data block to read, by name; by default the first block listing
    /// atom positions that yields a structure.
    pub block: Option<String>,
}

/// Cell edge lengths in Å and angles in degrees, as the file gives them.
#[napi(object)]
pub struct Cell {
    /// Length of the edge a, in Å.
    pub a: f64,
    /// Length of the edge b, in Å.
    pub b: f64,
    /// Length of the edge c, in Å.
    pub c: f64,
    /// Angle between b and c, in degrees.
    pub alpha: f64,
    /// Angle between a and c, in degrees.
    pub beta: f64,
    /// Angle between a and b, in degrees.
    pub gamma: f64,
}

/// The space group as the file names it; what it leaves out is absent.
#[napi(object)]
pub struct SpaceGroup {
    /// Number in the International Tables, 1 to 230.
    pub number: Option<u32>,
    /// Hermann-Mauguin symbol, as written.
    pub symbol: Option<String>,
    /// Hall symbol, as written.
    pub hall_symbol: Option<String>,
}

/// Where the operations came from: "listed" in the file under `tag`,
/// looked up in a "table" from the name or number `value` given under `tag`,
/// or "p1" when nothing usable was given.
#[napi(object)]
pub struct SymmetrySource {
    /// "listed", "table" or "p1".
    pub kind: String,
    /// The data name the operations are listed under, or the space-group
    /// name or number is given under; absent for "p1".
    pub tag: Option<String>,
    /// The space-group name or number as the file gives it, for "table";
    /// absent otherwise.
    pub value: Option<String>,
}

/// A species on a site.
#[napi(object)]
pub struct Species {
    /// Label of the file's row this species comes from; of the first, when
    /// rows of one species merge.
    pub label: String,
    /// Element symbol, such as "Fe"; "D" for deuterium.
    pub element: String,
    /// Share of the site, 0 to 1.
    pub occupancy: f64,
    /// Oxidation state from the file; 0 when absent.
    pub oxidation: f64,
    /// Isotropic displacement U in Å²; 0 when absent.
    pub u_iso: f64,
}

/// A site of the asymmetric unit.
#[napi(object)]
pub struct Site {
    /// Label of the first row on the site.
    pub label: String,
    /// Fractional coordinates the site's atoms are generated from.
    pub fractional: Vec<f64>,
    /// Species on the site, in the order the rows list them.
    pub species: Vec<Species>,
}

/// x' = R x + t on fractional coordinates; `rotation` is row-major.
#[napi(object)]
pub struct Operation {
    /// The rotation R, nine integers by rows.
    pub rotation: Vec<f64>,
    /// The translation t, in fractional coordinates.
    pub translation: Vec<f64>,
}

/// An atom of the unit cell: an image of a site.
#[napi(object)]
pub struct Atom {
    /// Index of its site in `sites`.
    pub site: u32,
    /// Fractional coordinates, wrapped into the cell.
    pub fractional: Vec<f64>,
}

/// Something the file left open or got wrong, reported rather than fixed.
#[napi(object)]
pub struct Diagnostic {
    /// A stable name, such as "setting-chosen".
    pub kind: String,
    /// What was found, naming the data, rows or values involved.
    pub message: String,
}

/// A crystal structure read from one CIF data block.
#[napi(object)]
pub struct Structure {
    /// Name of the data block, without `data_`.
    pub name: String,
    /// The cell, with the symmetry of `operations`: the mean of the file's
    /// cell's images under them.
    pub cell: Cell,
    /// Cell vectors a, b, c as rows in Cartesian Å, set from `cell` with c
    /// along z and a in the xz plane.
    pub vectors: Vec<Vec<f64>>,
    /// The space group as the file names it.
    pub space_group: SpaceGroup,
    /// Where `operations` came from.
    pub symmetry_source: SymmetrySource,
    /// The asymmetric unit: the file's atom rows, those on one position (up
    /// to symmetry) merged into one site.
    pub sites: Vec<Site>,
    /// Operations that generate `atoms` from `sites`.
    pub operations: Vec<Operation>,
    /// Every atom of the unit cell.
    pub atoms: Vec<Atom>,
    /// What the reader found that the file left open or got wrong, in the
    /// order found.
    pub diagnostics: Vec<Diagnostic>,
}

impl From<cifmi::Structure> for Structure {
    fn from(s: cifmi::Structure) -> Self {
        let kind = s.symmetry_source.code().to_string();
        let (tag, value) = match s.symmetry_source {
            Source::Listed { tag } => (Some(tag), None),
            Source::Table { tag, value } => (Some(tag), Some(value)),
            _ => (None, None),
        };
        Structure {
            name: s.name,
            cell: Cell {
                a: s.cell.a,
                b: s.cell.b,
                c: s.cell.c,
                alpha: s.cell.alpha,
                beta: s.cell.beta,
                gamma: s.cell.gamma,
            },
            vectors: s.lattice.matrix().iter().map(|row| row.to_vec()).collect(),
            space_group: SpaceGroup {
                number: s.space_group.number.map(u32::from),
                symbol: s.space_group.hermann_mauguin,
                hall_symbol: s.space_group.hall,
            },
            symmetry_source: SymmetrySource { kind, tag, value },
            sites: s
                .sites
                .into_iter()
                .map(|site| Site {
                    label: site.label,
                    fractional: site.position.to_vec(),
                    species: site
                        .occupants
                        .iter()
                        .map(|o| Species {
                            label: o.label.clone(),
                            element: o.element.symbol().to_string(),
                            occupancy: o.occupancy,
                            oxidation: o.oxidation,
                            u_iso: o.u_iso,
                        })
                        .collect(),
                })
                .collect(),
            operations: s
                .operations
                .iter()
                .map(|op| Operation {
                    rotation: op
                        .rotation
                        .iter()
                        .flatten()
                        .map(|&r| f64::from(r))
                        .collect(),
                    translation: op.translation.to_vec(),
                })
                .collect(),
            atoms: s
                .atoms
                .iter()
                .map(|atom| Atom {
                    site: atom.site as u32,
                    fractional: atom.position.to_vec(),
                })
                .collect(),
            diagnostics: s
                .diagnostics
                .into_iter()
                .map(|d| Diagnostic {
                    kind: d.kind.code().to_string(),
                    message: d.message,
                })
                .collect(),
        }
    }
}

fn to_napi_error(err: cifmi::Error) -> napi::Error {
    napi::Error::from_reason(err.to_string())
}

/// The error of a file that cannot be read or written: for one that does not
/// exist, a JavaScript error whose `code` is `ENOENT`, as Node's own file
/// functions give. Only the main thread can make a JavaScript error, so the
/// file tasks carry their failures there in their output.
fn file_error(env: Env, err: cifmi::Error) -> napi::Error {
    match err {
        cifmi::Error::Io(io) if io.kind() == std::io::ErrorKind::NotFound => {
            let error = JsError::from(napi::Error::new("ENOENT", io.to_string()));
            napi::Error::from(error.into_unknown(env))
        }
        other => to_napi_error(other),
    }
}

fn cif_options(options: Option<ReadOptions>) -> CifOptions {
    let options = options.unwrap_or_default();
    CifOptions {
        block: options.block,
        ..CifOptions::default()
    }
}

/// Read the first structure in CIF text (synchronous; a typical file takes
/// well under a millisecond).
#[napi]
pub fn read_cif_str(text: String, options: Option<ReadOptions>) -> napi::Result<Structure> {
    let options = cif_options(options);
    cifmi::read_cif_str(&text, &options)
        .map(Structure::from)
        .map_err(to_napi_error)
}

/// The work of `readCifFile`, done off the main thread.
pub struct ReadFile {
    path: String,
    options: CifOptions,
}

impl Task for ReadFile {
    type Output = Result<cifmi::Structure, cifmi::Error>;
    type JsValue = Structure;

    fn compute(&mut self) -> napi::Result<Self::Output> {
        Ok(cifmi::read_cif(&self.path, &self.options))
    }

    fn resolve(&mut self, env: Env, output: Self::Output) -> napi::Result<Self::JsValue> {
        output
            .map(Structure::from)
            .map_err(|err| file_error(env, err))
    }
}

/// Read the first structure in a CIF file, off the main thread. A file that
/// does not exist rejects the promise with an error whose `code` is
/// `ENOENT`.
#[napi(ts_return_type = "Promise<Structure>")]
pub fn read_cif_file(
    path: String,
    options: Option<ReadOptions>,
) -> napi::Result<AsyncTask<ReadFile>> {
    Ok(AsyncTask::new(ReadFile {
        path,
        options: cif_options(options),
    }))
}

/// The parts of a structure the writer reads: any object of the shape
/// `readCifStr` returns, whose other fields are not read.
#[napi(object)]
pub struct StructureParts {
    /// Name of the data block, without `data_`.
    pub name: String,
    /// The cell, with the symmetry of `operations` to 1 % in a length and 1°
    /// in an angle.
    pub cell: Cell,
    /// The space-group operations: a group, each operation once.
    pub operations: Vec<Operation>,
    /// Each site's label is its first species' label.
    pub sites: Vec<Site>,
}

/// Three numbers of a plain object, or the reason they are not.
fn triple(values: &[f64], what: &str) -> napi::Result<[f64; 3]> {
    values.try_into().map_err(|_| {
        napi::Error::from_reason(format!("{what} has {} numbers, not 3", values.len()))
    })
}

/// The structure of plain parts, checked as `cifmi::Structure::new` checks
/// them.
fn structure(parts: &StructureParts) -> napi::Result<cifmi::Structure> {
    let operations = parts
        .operations
        .iter()
        .map(|op| {
            let integers = op
                .rotation
                .iter()
                .map(|&r| (r.fract() == 0.0 && r.abs() <= f64::from(i32::MAX)).then_some(r as i32))
                .collect::<Option<Vec<i32>>>();
            let r: [i32; 9] = integers.and_then(|r| r.try_into().ok()).ok_or_else(|| {
                napi::Error::from_reason(format!(
                    "an operation's rotation {:?} is not 9 integers",
                    op.rotation
                ))
            })?;
            Ok(SymOp {
                rotation: [[r[0], r[1], r[2]], [r[3], r[4], r[5]], [r[6], r[7], r[8]]],
                translation: triple(&op.translation, "an operation's translation")?,
            })
        })
        .collect::<napi::Result<Vec<_>>>()?;
    let sites = parts
        .sites
        .iter()
        .map(|site| {
            let position = triple(
                &site.fractional,
                &format!("site {}'s fractional coordinates", site.label),
            )?;
            let occupants = site
                .species
                .iter()
                .map(|s| {
                    Ok(Occupant {
                        element: Element::from_symbol(&s.element).map_err(to_napi_error)?,
                        label: s.label.clone(),
                        oxidation: s.oxidation,
                        occupancy: s.occupancy,
                        u_iso: s.u_iso,
                    })
                })
                .collect::<napi::Result<_>>()?;
            Ok(cifmi::Site {
                label: site.label.clone(),
                position,
                occupants,
            })
        })
        .collect::<napi::Result<Vec<_>>>()?;
    let cell = &parts.cell;
    cifmi::Structure::new(
        parts.name.clone(),
        CellParameters {
            a: cell.a,
            b: cell.b,
            c: cell.c,
            alpha: cell.alpha,
            beta: cell.beta,
            gamma: cell.gamma,
        },
        operations,
        sites,
    )
    .map_err(to_napi_error)
}

/// A structure as CIF 1.1 text (synchronous): one data block in the core
/// dictionary's names, in the structure's own setting, which `readCifStr`
/// reads back as the same structure for one it read. A structure that cannot
/// be written as a CIF that cifmi reads is an error with the reason.
#[napi]
pub fn write_cif_str(structure: StructureParts) -> napi::Result<String> {
    cifmi::write_cif_str(&self::structure(&structure)?).map_err(to_napi_error)
}

/// The work of `writeCifFile`, done off the main thread.
pub struct WriteFile {
    path: String,
    structure: StructureParts,
}

impl Task for WriteFile {
    type Output = Result<(), cifmi::Error>;
    type JsValue = ();

    /// Checks the parts and writes them, off the main thread.
    fn compute(&mut self) -> napi::Result<Self::Output> {
        let structure = self::structure(&self.structure)?;
        Ok(cifmi::write_cif(&self.path, &structure))
    }

    fn resolve(&mut self, env: Env, output: Self::Output) -> napi::Result<Self::JsValue> {
        output.map_err(|err| file_error(env, err))
    }
}

/// Write a structure to a CIF file off the main thread, as `writeCifStr`
/// writes it; a structure that cannot be written rejects the promise, and a
/// folder that does not exist rejects it with an error whose `code` is
/// `ENOENT`.
#[napi(ts_return_type = "Promise<void>")]
pub fn write_cif_file(path: String, structure: StructureParts) -> AsyncTask<WriteFile> {
    AsyncTask::new(WriteFile { path, structure })
}
