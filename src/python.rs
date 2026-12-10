//! Python bindings (`cifmi._core`): structures as read-only objects with
//! the fields of the Node addon's, read from CIF or built from their parts,
//! and written as CIF. The package in `python/cifmi` re-exports them.
//!
//! The objects are values, as frozen dataclasses are: they compare and hash
//! by their fields and show them in their repr. Their sequences are tuples;
//! those of objects are built on first access, the same tuple after.

use crate::{
    CellParameters, CifOptions, Element, Error, Occupant, SymOp, SymmetrySource as Source,
};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::sync::PyOnceLock;
use pyo3::types::PyTuple;
use std::fmt;
use std::hash::{Hash, Hasher};
use std::path::PathBuf;

/// I/O failures become the `OSError` subclass Python raises for them, such as
/// `FileNotFoundError`. Every other failure becomes `ValueError`.
fn to_py_err(err: Error) -> PyErr {
    match err {
        Error::Io(err) => err.into(),
        other => PyValueError::new_err(other.to_string()),
    }
}

fn cif_options(block: Option<String>) -> CifOptions {
    CifOptions {
        block,
        ..CifOptions::default()
    }
}

/// `Name(field=value, ...)` with each field's repr, as a dataclass shows
/// itself.
fn fields_repr(object: &Bound<'_, PyAny>, fields: &[&str]) -> PyResult<String> {
    let fields = fields
        .iter()
        .map(|field| Ok(format!("{field}={}", object.getattr(*field)?.repr()?)))
        .collect::<PyResult<Vec<_>>>()?;
    Ok(format!(
        "{}({})",
        object.get_type().name()?,
        fields.join(", ")
    ))
}

/// Feeds floats to a hasher, as Rust's `Hash` does not: by their bits, with
/// −0.0 as 0.0, which it equals. A NaN hashes by its bits, the same on every
/// call. The classes' `Hash`, which `#[pyclass(hash)]` makes their `__hash__`,
/// uses it for their floats.
fn hash_floats<H: Hasher>(values: &[f64], state: &mut H) {
    for &x in values {
        let x = if x == 0.0 { 0.0 } else { x };
        x.to_bits().hash(state);
    }
}

/// Three values as a tuple.
fn triple<T: Copy>([x, y, z]: [T; 3]) -> (T, T, T) {
    (x, y, z)
}

/// A 3 × 3 matrix as a tuple of its rows.
type Rows<T> = ((T, T, T), (T, T, T), (T, T, T));

fn rows<T: Copy>([a, b, c]: [[T; 3]; 3]) -> Rows<T> {
    (triple(a), triple(b), triple(c))
}

/// Objects kept as Rust values and shown to Python as one tuple, built on
/// first access: every access after gets the same tuple.
struct CachedTuple<T> {
    items: Vec<T>,
    tuple: PyOnceLock<Py<PyTuple>>,
}

impl<T> CachedTuple<T> {
    fn new(items: Vec<T>) -> Self {
        CachedTuple {
            items,
            tuple: PyOnceLock::new(),
        }
    }
}

impl<T: Clone + for<'py> IntoPyObject<'py>> CachedTuple<T> {
    fn get<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        let tuple = self.tuple.get_or_try_init(py, || {
            PyTuple::new(py, self.items.iter().cloned()).map(Bound::unbind)
        })?;
        Ok(tuple.bind(py).clone())
    }
}

/// A copy builds its tuple anew.
impl<T: Clone> Clone for CachedTuple<T> {
    fn clone(&self) -> Self {
        CachedTuple::new(self.items.clone())
    }
}

impl<T: PartialEq> PartialEq for CachedTuple<T> {
    fn eq(&self, other: &Self) -> bool {
        self.items == other.items
    }
}

impl<T: Hash> Hash for CachedTuple<T> {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.items.hash(state);
    }
}

impl<T: fmt::Debug> fmt::Debug for CachedTuple<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.items.fmt(f)
    }
}

/// Cell edge lengths in Å and angles in degrees, as the file gives them.
#[pyclass(module = "cifmi._core", frozen, eq, hash, get_all, from_py_object)]
#[derive(Clone, Debug, PartialEq)]
pub struct Cell {
    /// Length of the edge a, in Å.
    a: f64,
    /// Length of the edge b, in Å.
    b: f64,
    /// Length of the edge c, in Å.
    c: f64,
    /// Angle between b and c, in degrees.
    alpha: f64,
    /// Angle between a and c, in degrees.
    beta: f64,
    /// Angle between a and b, in degrees.
    gamma: f64,
}

/// The space group as the file names it; what it leaves out is None.
#[pyclass(module = "cifmi._core", frozen, eq, hash, get_all)]
#[derive(Clone, Debug, PartialEq, Hash)]
pub struct SpaceGroup {
    /// Number in the International Tables, 1 to 230.
    number: Option<u8>,
    /// Hermann-Mauguin symbol, as written.
    symbol: Option<String>,
    /// Hall symbol, as written.
    hall_symbol: Option<String>,
}

/// Where the operations came from: "listed" in the file under `tag`,
/// looked up in a "table" from the name or number `value` given under `tag`,
/// "p1" when nothing usable was given, or "given" with a structure built from
/// its parts.
#[pyclass(module = "cifmi._core", frozen, eq, hash, get_all)]
#[derive(Clone, Debug, PartialEq, Hash)]
pub struct SymmetrySource {
    /// "listed", "table", "p1" or "given".
    kind: &'static str,
    /// The data name the operations are listed under, or the space-group
    /// name or number is given under; None for "p1" and "given".
    tag: Option<String>,
    /// The space-group name or number as the file gives it, for "table";
    /// None otherwise.
    value: Option<String>,
}

/// A species on a site.
#[pyclass(module = "cifmi._core", frozen, eq, hash, get_all, from_py_object)]
#[derive(Clone, Debug, PartialEq)]
pub struct Species {
    /// Label of the file's row this species comes from; of the first, when
    /// rows of one species merge.
    label: String,
    /// Element symbol, such as "Fe"; "D" for deuterium.
    element: &'static str,
    /// Share of the site, 0 to 1.
    occupancy: f64,
    /// Oxidation state from the file; 0 when absent.
    oxidation: f64,
    /// Isotropic displacement U in Å²; 0 when absent.
    u_iso: f64,
}

/// A site of the asymmetric unit.
#[pyclass(module = "cifmi._core", frozen, eq, hash, from_py_object)]
#[derive(Clone, Debug, PartialEq)]
pub struct Site {
    /// Label of the first row on the site, its first species' label.
    #[pyo3(get)]
    label: String,
    fractional: [f64; 3],
    species: CachedTuple<Species>,
}

/// x' = R x + t on fractional coordinates.
#[pyclass(module = "cifmi._core", frozen, eq, hash, from_py_object)]
#[derive(Clone, Debug, PartialEq)]
pub struct Operation {
    rotation: [[i32; 3]; 3],
    translation: [f64; 3],
}

/// An atom of the unit cell: an image of a site.
#[pyclass(module = "cifmi._core", frozen, eq, hash)]
#[derive(Clone, Debug, PartialEq)]
pub struct Atom {
    /// Index of its site in `sites`.
    #[pyo3(get)]
    site: usize,
    fractional: [f64; 3],
}

/// Something the file left open or got wrong, reported rather than fixed.
#[pyclass(module = "cifmi._core", frozen, eq, hash, get_all)]
#[derive(Clone, Debug, PartialEq, Hash)]
pub struct Diagnostic {
    /// A stable name, such as "setting-chosen".
    kind: &'static str,
    /// What was found, naming the data, rows or values involved.
    message: String,
}

/// A crystal structure read from one CIF data block, or built from its parts
/// as they are by `Structure(name, cell, operations, sites)`: the vectors set
/// from the cell and the atoms as the sites' orbits, with no space-group
/// names, the symmetry source "given" and no diagnostics. Parts that cannot
/// be written as a CIF that cifmi reads raise ValueError with the reason.
#[pyclass(module = "cifmi._core", frozen, eq, hash)]
#[derive(Debug, PartialEq)]
pub struct Structure {
    /// Name of the data block, without `data_`.
    #[pyo3(get)]
    name: String,
    /// The cell, with the symmetry of `operations`: read from CIF, the mean
    /// of the file's cell's images under them; built from parts, the cell as
    /// given.
    #[pyo3(get)]
    cell: Cell,
    vectors: [[f64; 3]; 3],
    /// The space group as the file names it.
    #[pyo3(get)]
    space_group: SpaceGroup,
    /// Where `operations` came from.
    #[pyo3(get)]
    symmetry_source: SymmetrySource,
    sites: CachedTuple<Site>,
    operations: CachedTuple<Operation>,
    atoms: CachedTuple<Atom>,
    diagnostics: CachedTuple<Diagnostic>,
}

impl Cell {
    const FIELDS: &[&str] = &["a", "b", "c", "alpha", "beta", "gamma"];
}

impl SpaceGroup {
    const FIELDS: &[&str] = &["number", "symbol", "hall_symbol"];
}

impl SymmetrySource {
    const FIELDS: &[&str] = &["kind", "tag", "value"];
}

impl Species {
    const FIELDS: &[&str] = &["label", "element", "occupancy", "oxidation", "u_iso"];
}

impl Site {
    const FIELDS: &[&str] = &["label", "fractional", "species"];
}

impl Operation {
    const FIELDS: &[&str] = &["rotation", "translation"];
}

impl Atom {
    const FIELDS: &[&str] = &["site", "fractional"];
}

impl Diagnostic {
    const FIELDS: &[&str] = &["kind", "message"];
}

impl Hash for Cell {
    fn hash<H: Hasher>(&self, state: &mut H) {
        hash_floats(
            &[self.a, self.b, self.c, self.alpha, self.beta, self.gamma],
            state,
        );
    }
}

impl Hash for Species {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.label.hash(state);
        self.element.hash(state);
        hash_floats(&[self.occupancy, self.oxidation, self.u_iso], state);
    }
}

impl Hash for Site {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.label.hash(state);
        hash_floats(&self.fractional, state);
        self.species.hash(state);
    }
}

impl Hash for Operation {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.rotation.hash(state);
        hash_floats(&self.translation, state);
    }
}

impl Hash for Atom {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.site.hash(state);
        hash_floats(&self.fractional, state);
    }
}

impl Hash for Structure {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.name.hash(state);
        self.cell.hash(state);
        hash_floats(self.vectors.as_flattened(), state);
        self.space_group.hash(state);
        self.symmetry_source.hash(state);
        self.sites.hash(state);
        self.operations.hash(state);
        self.atoms.hash(state);
        self.diagnostics.hash(state);
    }
}

#[pymethods]
impl Cell {
    #[new]
    fn new(a: f64, b: f64, c: f64, alpha: f64, beta: f64, gamma: f64) -> Self {
        Cell {
            a,
            b,
            c,
            alpha,
            beta,
            gamma,
        }
    }

    fn __repr__(slf: &Bound<'_, Self>) -> PyResult<String> {
        fields_repr(slf.as_any(), Self::FIELDS)
    }
}

#[pymethods]
impl SpaceGroup {
    fn __repr__(slf: &Bound<'_, Self>) -> PyResult<String> {
        fields_repr(slf.as_any(), Self::FIELDS)
    }
}

#[pymethods]
impl SymmetrySource {
    fn __repr__(slf: &Bound<'_, Self>) -> PyResult<String> {
        fields_repr(slf.as_any(), Self::FIELDS)
    }
}

#[pymethods]
impl Species {
    /// `element` is a symbol such as "Fe", or "D" for deuterium.
    #[new]
    #[pyo3(signature = (label, element, occupancy, oxidation=0.0, u_iso=0.0))]
    fn new(
        label: String,
        element: &str,
        occupancy: f64,
        oxidation: f64,
        u_iso: f64,
    ) -> PyResult<Self> {
        Ok(Species {
            label,
            element: Element::from_symbol(element).map_err(to_py_err)?.symbol(),
            occupancy,
            oxidation,
            u_iso,
        })
    }

    fn __repr__(slf: &Bound<'_, Self>) -> PyResult<String> {
        fields_repr(slf.as_any(), Self::FIELDS)
    }
}

#[pymethods]
impl Site {
    #[new]
    fn new(label: String, fractional: [f64; 3], species: Vec<Species>) -> Self {
        Site {
            label,
            fractional,
            species: CachedTuple::new(species),
        }
    }

    /// Fractional coordinates the site's atoms are generated from.
    #[getter]
    fn fractional(&self) -> (f64, f64, f64) {
        triple(self.fractional)
    }

    /// Species on the site, in the order the rows list them.
    #[getter]
    fn species<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        self.species.get(py)
    }

    fn __repr__(slf: &Bound<'_, Self>) -> PyResult<String> {
        fields_repr(slf.as_any(), Self::FIELDS)
    }
}

#[pymethods]
impl Operation {
    #[new]
    fn new(rotation: [[i32; 3]; 3], translation: [f64; 3]) -> Self {
        Operation {
            rotation,
            translation,
        }
    }

    /// The rotation R, by rows.
    #[getter]
    fn rotation(&self) -> Rows<i32> {
        rows(self.rotation)
    }

    /// The translation t, in fractional coordinates.
    #[getter]
    fn translation(&self) -> (f64, f64, f64) {
        triple(self.translation)
    }

    fn __repr__(slf: &Bound<'_, Self>) -> PyResult<String> {
        fields_repr(slf.as_any(), Self::FIELDS)
    }
}

#[pymethods]
impl Atom {
    /// Fractional coordinates, wrapped into the cell.
    #[getter]
    fn fractional(&self) -> (f64, f64, f64) {
        triple(self.fractional)
    }

    fn __repr__(slf: &Bound<'_, Self>) -> PyResult<String> {
        fields_repr(slf.as_any(), Self::FIELDS)
    }
}

#[pymethods]
impl Diagnostic {
    fn __repr__(slf: &Bound<'_, Self>) -> PyResult<String> {
        fields_repr(slf.as_any(), Self::FIELDS)
    }
}

#[pymethods]
impl Structure {
    #[new]
    fn new(
        name: String,
        cell: Cell,
        operations: Vec<Operation>,
        sites: Vec<Site>,
    ) -> PyResult<Self> {
        core_structure(name, &cell, &operations, &sites)
            .map(Structure::from)
            .map_err(to_py_err)
    }

    /// Cell vectors a, b, c as rows in Cartesian Å, set from `cell` with c
    /// along z and a in the xz plane.
    #[getter]
    fn vectors(&self) -> Rows<f64> {
        rows(self.vectors)
    }

    /// The asymmetric unit: the file's atom rows, those on one position (up
    /// to symmetry) merged into one site.
    #[getter]
    fn sites<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        self.sites.get(py)
    }

    /// Operations that generate `atoms` from `sites`.
    #[getter]
    fn operations<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        self.operations.get(py)
    }

    /// Every atom of the unit cell.
    #[getter]
    fn atoms<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        self.atoms.get(py)
    }

    /// What the reader found that the file left open or got wrong, in the
    /// order found.
    #[getter]
    fn diagnostics<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        self.diagnostics.get(py)
    }

    fn __repr__(&self, py: Python<'_>) -> PyResult<String> {
        Ok(format!(
            "<cifmi.Structure {}: {} sites, {} atoms, {} operations>",
            self.name.as_str().into_pyobject(py)?.repr()?,
            self.sites.items.len(),
            self.atoms.items.len(),
            self.operations.items.len(),
        ))
    }
}

/// The core structure of a Python one's parts, checked as
/// `crate::Structure::new` checks them.
fn core_structure(
    name: String,
    cell: &Cell,
    operations: &[Operation],
    sites: &[Site],
) -> Result<crate::Structure, Error> {
    let sites = sites
        .iter()
        .map(|site| {
            let occupants = site
                .species
                .items
                .iter()
                .map(|s| {
                    Ok(Occupant {
                        label: s.label.clone(),
                        element: Element::from_symbol(s.element)?,
                        oxidation: s.oxidation,
                        occupancy: s.occupancy,
                        u_iso: s.u_iso,
                    })
                })
                .collect::<Result<_, Error>>()?;
            Ok(crate::Site {
                label: site.label.clone(),
                position: site.fractional,
                occupants,
            })
        })
        .collect::<Result<_, Error>>()?;
    crate::Structure::new(
        name,
        CellParameters {
            a: cell.a,
            b: cell.b,
            c: cell.c,
            alpha: cell.alpha,
            beta: cell.beta,
            gamma: cell.gamma,
        },
        operations
            .iter()
            .map(|op| SymOp {
                rotation: op.rotation,
                translation: op.translation,
            })
            .collect(),
        sites,
    )
}

impl From<crate::Structure> for Structure {
    fn from(s: crate::Structure) -> Self {
        let kind = s.symmetry_source.code();
        let (tag, value) = match s.symmetry_source {
            Source::Listed { tag } => (Some(tag), None),
            Source::Table { tag, value } => (Some(tag), Some(value)),
            Source::P1 | Source::Given => (None, None),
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
            vectors: *s.lattice.matrix(),
            space_group: SpaceGroup {
                number: s.space_group.number,
                symbol: s.space_group.hermann_mauguin,
                hall_symbol: s.space_group.hall,
            },
            symmetry_source: SymmetrySource { kind, tag, value },
            sites: CachedTuple::new(
                s.sites
                    .into_iter()
                    .map(|site| Site {
                        label: site.label,
                        fractional: site.position,
                        species: CachedTuple::new(
                            site.occupants
                                .iter()
                                .map(|o| Species {
                                    label: o.label.clone(),
                                    element: o.element.symbol(),
                                    occupancy: o.occupancy,
                                    oxidation: o.oxidation,
                                    u_iso: o.u_iso,
                                })
                                .collect(),
                        ),
                    })
                    .collect(),
            ),
            operations: CachedTuple::new(
                s.operations
                    .iter()
                    .map(|op| Operation {
                        rotation: op.rotation,
                        translation: op.translation,
                    })
                    .collect(),
            ),
            atoms: CachedTuple::new(
                s.atoms
                    .iter()
                    .map(|atom| Atom {
                        site: atom.site,
                        fractional: atom.position,
                    })
                    .collect(),
            ),
            diagnostics: CachedTuple::new(
                s.diagnostics
                    .into_iter()
                    .map(|d| Diagnostic {
                        kind: d.kind.code(),
                        message: d.message,
                    })
                    .collect(),
            ),
        }
    }
}

/// Read the first structure in a CIF file; `block` names the data block to
/// read, by default the first that lists atom positions and yields a
/// structure.
#[pyfunction]
#[pyo3(signature = (path, *, block=None))]
fn read_cif(py: Python<'_>, path: PathBuf, block: Option<String>) -> PyResult<Structure> {
    let options = cif_options(block);
    // Reading uses no Python objects, so other Python threads can run meanwhile.
    py.detach(|| crate::read_cif(&path, &options))
        .map(Structure::from)
        .map_err(to_py_err)
}

/// Read the first structure in CIF text (see `read_cif`).
#[pyfunction]
#[pyo3(signature = (text, *, block=None))]
fn read_cif_str(py: Python<'_>, text: &str, block: Option<String>) -> PyResult<Structure> {
    let options = cif_options(block);
    py.detach(|| crate::read_cif_str(text, &options))
        .map(Structure::from)
        .map_err(to_py_err)
}

/// The core structure of `structure`, to write.
fn to_write(structure: &Structure) -> PyResult<crate::Structure> {
    core_structure(
        structure.name.clone(),
        &structure.cell,
        &structure.operations.items,
        &structure.sites.items,
    )
    .map_err(to_py_err)
}

/// Write a structure to a CIF file, as `write_cif_str` writes it.
#[pyfunction]
fn write_cif(py: Python<'_>, path: PathBuf, structure: PyRef<'_, Structure>) -> PyResult<()> {
    let structure = to_write(&structure)?;
    py.detach(|| crate::write_cif(&path, &structure))
        .map_err(to_py_err)
}

/// A structure, read or built, as CIF 1.1 text: one data block in the core
/// dictionary's names, in the structure's own setting, which `read_cif_str`
/// reads back as the same structure for one cifmi read. A structure that
/// cannot be written as a CIF that cifmi reads raises ValueError with the
/// reason.
#[pyfunction]
fn write_cif_str(py: Python<'_>, structure: PyRef<'_, Structure>) -> PyResult<String> {
    let structure = to_write(&structure)?;
    py.detach(|| crate::write_cif_str(&structure))
        .map_err(to_py_err)
}

#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add_class::<Structure>()?;
    m.add_class::<Cell>()?;
    m.add_class::<SpaceGroup>()?;
    m.add_class::<SymmetrySource>()?;
    m.add_class::<Site>()?;
    m.add_class::<Species>()?;
    m.add_class::<Operation>()?;
    m.add_class::<Atom>()?;
    m.add_class::<Diagnostic>()?;
    m.add_function(wrap_pyfunction!(read_cif, m)?)?;
    m.add_function(wrap_pyfunction!(read_cif_str, m)?)?;
    m.add_function(wrap_pyfunction!(write_cif, m)?)?;
    m.add_function(wrap_pyfunction!(write_cif_str, m)?)?;
    Ok(())
}
