//! Reads CIF files into crystal structures, and writes crystal structures
//! as CIF.
//!
//! A [`Structure`] keeps the sites the file lists (rows on one position
//! merged into a site), the symmetry operations, and every atom of the unit
//! cell those operations generate.
//!
//! The reading is crystallographic: standard CIF syntax; listed symmetry
//! operations checked to form a group, or the settings a space-group name
//! admits settled by the atoms; sites snapped onto their special positions
//! so every orbit has its crystallographic multiplicity. What a file leaves
//! open or gets wrong is reported in [`Structure::diagnostics`];
//! [`CifOptions`] holds the tolerances.
//!
//! [`write_cif`] and [`write_cif_str`] write a structure, read or built with
//! [`Structure::new`], as a CIF 1.1 data block in the core dictionary's
//! names, in the structure's own setting; cifmi reads it back as the same
//! structure.
//!
//! Units: lengths in Å, angles in degrees, displacement parameters U in Å²,
//! occupancies as site fractions.
//!
//! ```
//! let text = "data_Cu
//! _cell_length_a 3.615
//! _cell_length_b 3.615
//! _cell_length_c 3.615
//! _cell_angle_alpha 90
//! _cell_angle_beta 90
//! _cell_angle_gamma 90
//! _symmetry_space_group_name_H-M 'F m -3 m'
//! loop_
//! _atom_site_label
//! _atom_site_fract_x
//! _atom_site_fract_y
//! _atom_site_fract_z
//! Cu1 0 0 0
//! ";
//! let structure = cifmi::read_cif_str(text, &cifmi::CifOptions::default())?;
//! assert_eq!(structure.space_group.hermann_mauguin.as_deref(), Some("F m -3 m"));
//! assert_eq!(structure.sites.len(), 1);
//! assert_eq!(structure.operations.len(), 192);
//! assert_eq!(structure.atoms.len(), 4); // face-centred cubic
//!
//! let written = cifmi::write_cif_str(&structure)?;
//! assert!(written.contains("_space_group_name_H-M_alt   'F m -3 m'"));
//! let again = cifmi::read_cif_str(&written, &cifmi::CifOptions::default())?;
//! assert_eq!(cifmi::write_cif_str(&again)?, written);
//! # Ok::<(), cifmi::Error>(())
//! ```

mod crystallographic;
mod document;
mod element;
mod error;
mod lattice;
mod lexer;
mod options;
#[cfg(feature = "python")]
mod python;
mod sites;
mod spacegroups;
mod structure;
mod symmetry;
mod symop;
mod writer;

pub use element::{parse_species, Element};
pub use error::Error;
pub use lattice::Lattice;
pub use options::CifOptions;
pub use structure::{
    Atom, CellParameters, Diagnostic, DiagnosticKind, Occupant, Site, SpaceGroupNames, Structure,
    SymmetrySource,
};
pub use symop::SymOp;

use std::path::Path;

/// Read the first crystal structure in a CIF file, as [`read_cif_str`]
/// reads its text. Bytes that are not UTF-8 are read as U+FFFD.
///
/// # Errors
///
/// [`Error::Io`] when the file cannot be read, otherwise as
/// [`read_cif_str`].
///
/// # Examples
///
/// ```no_run
/// let structure = cifmi::read_cif("quartz.cif", &cifmi::CifOptions::default())?;
/// println!("{:?}: {} atoms", structure.space_group.hermann_mauguin, structure.atoms.len());
/// # Ok::<(), cifmi::Error>(())
/// ```
pub fn read_cif<P: AsRef<Path>>(path: P, options: &CifOptions) -> Result<Structure, Error> {
    let bytes = std::fs::read(path)?;
    read_cif_str(&String::from_utf8_lossy(&bytes), options)
}

/// Read the first crystal structure in CIF text: of the data block
/// `options.block` names, or by default of the first block that lists atom
/// positions and yields a structure.
///
/// # Errors
///
/// [`Error::Cif`] or [`Error::Invalid`] with the reason when the text is
/// not CIF or no data block yields a structure; of the blocks tried, the
/// first one's reason.
///
/// # Examples
///
/// ```
/// // Polonium, simple cubic: one atom in the cell.
/// let text = "data_Po
/// _cell_length_a 3.359
/// _cell_length_b 3.359
/// _cell_length_c 3.359
/// _cell_angle_alpha 90
/// _cell_angle_beta 90
/// _cell_angle_gamma 90
/// _space_group_name_H-M_alt 'P m -3 m'
/// loop_
/// _atom_site_label
/// _atom_site_fract_x
/// _atom_site_fract_y
/// _atom_site_fract_z
/// Po1 0 0 0
/// ";
/// let structure = cifmi::read_cif_str(text, &cifmi::CifOptions::default())?;
/// assert_eq!(structure.operations.len(), 48);
/// assert_eq!(structure.atoms.len(), 1);
/// assert!(structure.diagnostics.is_empty());
/// # Ok::<(), cifmi::Error>(())
/// ```
pub fn read_cif_str(text: &str, options: &CifOptions) -> Result<Structure, Error> {
    crystallographic::read(text, options)
}

/// Write a structure to a CIF file, as [`write_cif_str`] writes it.
///
/// # Errors
///
/// [`Error::Io`] when the file cannot be written, otherwise as
/// [`write_cif_str`].
///
/// # Examples
///
/// ```no_run
/// let structure = cifmi::read_cif("quartz.cif", &cifmi::CifOptions::default())?;
/// cifmi::write_cif("quartz-copy.cif", &structure)?;
/// # Ok::<(), cifmi::Error>(())
/// ```
pub fn write_cif<P: AsRef<Path>>(path: P, structure: &Structure) -> Result<(), Error> {
    let text = write_cif_str(structure)?;
    std::fs::write(path, text)?;
    Ok(())
}

/// A structure as CIF 1.1 text: one data block in the core dictionary's
/// current names, in the structure's own setting, axes and origin, with its
/// sites as they are. The space group is named where the table of settings
/// has its operations' setting; every operation is listed; each species of
/// each site is a row of the atom-site loop with its site's multiplicity.
/// A structure cifmi read reads back from the text as the same structure,
/// with repeated labels made unique, and writing that again gives the same
/// text; one built from its parts is read by the reading's rules. A
/// structure that cannot be written as a CIF that cifmi reads is an error
/// with the reason (see [`Structure::new`]).
///
/// # Errors
///
/// [`Error::Cif`] or [`Error::Invalid`] with the reason when the structure
/// cannot be written as a CIF that cifmi reads.
///
/// # Examples
///
/// ```
/// let text = "data_Po
/// _cell_length_a 3.359
/// _cell_length_b 3.359
/// _cell_length_c 3.359
/// _cell_angle_alpha 90
/// _cell_angle_beta 90
/// _cell_angle_gamma 90
/// _space_group_name_H-M_alt 'P m -3 m'
/// loop_
/// _atom_site_label
/// _atom_site_fract_x
/// _atom_site_fract_y
/// _atom_site_fract_z
/// Po1 0 0 0
/// ";
/// let options = cifmi::CifOptions::default();
/// let structure = cifmi::read_cif_str(text, &options)?;
/// let written = cifmi::write_cif_str(&structure)?;
/// let again = cifmi::read_cif_str(&written, &options)?;
/// assert_eq!(again.sites, structure.sites);
/// assert_eq!(cifmi::write_cif_str(&again)?, written);
/// # Ok::<(), cifmi::Error>(())
/// ```
pub fn write_cif_str(structure: &Structure) -> Result<String, Error> {
    writer::write(structure)
}
