//! The reading on real files and on small constructed ones: what cifmi
//! reads and what it reports.

use cifmi::{read_cif, read_cif_str, CifOptions, DiagnosticKind, Structure, SymmetrySource};
use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::path::PathBuf;

fn fixture(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/cif")
        .join(name)
}

/// Occupancy summed over every atom of the cell, by element.
fn composition(s: &Structure) -> BTreeMap<String, f64> {
    let mut out = BTreeMap::new();
    for atom in &s.atoms {
        for o in &s.sites[atom.site].occupants {
            *out.entry(o.element.symbol().to_string()).or_insert(0.0) += o.occupancy;
        }
    }
    out.into_iter()
        .map(|(k, v)| (k, (v * 1e6).round() / 1e6))
        .collect()
}

fn formula(pairs: &[(&str, f64)]) -> BTreeMap<String, f64> {
    pairs.iter().map(|(k, v)| (k.to_string(), *v)).collect()
}

fn kinds(s: &Structure) -> Vec<DiagnosticKind> {
    s.diagnostics.iter().map(|d| d.kind).collect()
}

fn read_text(text: &str) -> Structure {
    read_cif_str(text, &CifOptions::default()).unwrap()
}

/// A 5 × 6 × 7 Å orthorhombic cell with `symmetry` and the atom rows `atoms`
/// (label, type symbol, x, y, z, occupancy).
fn cif(symmetry: &str, atoms: &str) -> String {
    format!(
        "data_test\n_cell_length_a 5\n_cell_length_b 6\n_cell_length_c 7\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n{symmetry}loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n{atoms}"
    )
}

// ---------------------------------------------------------------------------
// Syntax.

#[test]
fn a_byte_order_mark_is_not_data_before_the_first_block() {
    let text = format!(
        "\u{feff}{}",
        cif("_symmetry_space_group_name_H-M 'P 1'\n", "O1 O 0 0 0 1\n")
    );
    let read = read_text(&text);
    assert_eq!(read.name, "test");
    assert_eq!(read.atoms.len(), 1);
}

#[test]
fn values_beyond_ascii_read_without_aborting() {
    // Each value's fifth byte falls inside a character; the heading check
    // once sliced there and panicked, which aborts the host process.
    let text = cif(
        "_symmetry_space_group_name_H-M 'P 1'\n_chemical_name_common Größe\n_journal_coden_ASTM αβγδε\n",
        "O1 O 0 0 0 1\n",
    );
    assert_eq!(read_text(&text).atoms.len(), 1);
    // A Latin-1 file: read_cif reads its degree sign as U+FFFD, three bytes.
    let latin1 = cif(
        "_symmetry_space_group_name_H-M 'P 1'\n_cell_measurement_temperature 123\u{b0}C\n",
        "O1 O 0 0 0 1\n",
    );
    let bytes: Vec<u8> = latin1.chars().map(|c| c as u8).collect();
    assert_eq!(read_text(&String::from_utf8_lossy(&bytes)).atoms.len(), 1);
}

#[test]
fn a_cell_without_the_symmetry_of_its_operations_is_refused() {
    // COD 5910128 names the cubic P 42 3 2 for a 2.82 × 5.52 × 11.46 Å cell;
    // the group's three-fold axes make the three edges one length.
    let text = cif(
        "_symmetry_space_group_name_H-M 'P 42 3 2'\n",
        "O1 O 0.1 0.2 0.3 1\n",
    );
    let err = read_cif_str(&text, &CifOptions::default())
        .unwrap_err()
        .to_string();
    assert!(
        err.contains(
            "the cell does not have the symmetry of _symmetry_space_group_name_h-m \"P 42 3 2\": a is 5 Å, where the symmetry makes it 6.0553 Å"
        ),
        "{err}"
    );
    // Listed operations are held to the same rule.
    let listed = cif(&operations("x,y,z\nz,x,y\ny,z,x\n"), "O1 O 0.1 0.2 0.3 1\n");
    let err = read_cif_str(&listed, &CifOptions::default())
        .unwrap_err()
        .to_string();
    assert!(
        err.contains(
            "the cell does not have the symmetry of its operations: a is 5 Å, where the symmetry makes it 6.0553 Å"
        ),
        "{err}"
    );
}

#[test]
fn a_cell_slightly_off_the_symmetry_of_its_operations_is_read_with_it() {
    // Monoclinic operations, b unique, with alpha given as 90.06°: read as
    // 90°, the mean of the cell's images under the operations, and the
    // departure, beyond the precision of the digits given, reported.
    let text = "data_test\n_cell_length_a 5\n_cell_length_b 6\n_cell_length_c 7\n_cell_angle_alpha 90.06\n_cell_angle_beta 90\n_cell_angle_gamma 90\nloop_\n_symmetry_equiv_pos_as_xyz\n'x,y,z'\n'-x,y,-z'\n'-x,-y,-z'\n'x,-y,z'\nloop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nO1 O 0.1 0.2 0.3\n";
    let read = read_text(text);
    assert_eq!(read.atoms.len(), 4);
    assert_eq!(read.cell.alpha, 90.0);
    assert_eq!(kinds(&read), [DiagnosticKind::CellSymmetryMismatch]);
    let message = &read.diagnostics[0].message;
    assert!(
        message.ends_with("read with the symmetry: α 90.06° as 90.000°"),
        "{message}"
    );
    // Within three standard uncertainties of the symmetry, the cell is read
    // with it and nothing is reported.
    let precise =
        read_text(&text.replace("_cell_angle_alpha 90.06\n", "_cell_angle_alpha 90.06(3)\n"));
    assert_eq!((precise.cell.alpha, kinds(&precise)), (90.0, vec![]));
    // The angle the two-fold axis allows to be oblique is no departure.
    let oblique = text.replace(
        "_cell_angle_alpha 90.06\n_cell_angle_beta 90",
        "_cell_angle_alpha 90\n_cell_angle_beta 95",
    );
    assert_eq!(kinds(&read_text(&oblique)), []);
    // Beyond 1°, the established default, the cell does not have the
    // symmetry of its operations.
    let far = text.replace("_cell_angle_alpha 90.06\n", "_cell_angle_alpha 91.5\n");
    let err = read_cif_str(&far, &CifOptions::default())
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("the cell does not have the symmetry of its operations: α is 91.5°, where the symmetry makes it 90.0000°"),
        "{err}"
    );
}

#[test]
fn the_name_is_read_where_the_cell_does_not_have_the_symmetry_of_the_listed_operations() {
    // R 3 in hexagonal axes with its operations listed in rhombohedral
    // ones: the cell has the symmetry of the setting the name admits.
    let text = cif(
        &format!(
            "_symmetry_space_group_name_H-M 'R 3'\n{}",
            operations("x,y,z\nz,x,y\ny,z,x\n")
        ),
        "O1 O 0.1 0.2 0.3 1\n",
    )
    .replace("_cell_length_b 6\n", "_cell_length_b 5\n")
    .replace("_cell_angle_gamma 90\n", "_cell_angle_gamma 120\n");
    let read = read_text(&text);
    assert_eq!((read.operations.len(), read.atoms.len()), (9, 9));
    assert_eq!(
        kinds(&read),
        [
            DiagnosticKind::SpaceGroupMismatch,
            DiagnosticKind::SettingChosen
        ]
    );
    assert!(
        read.diagnostics[0].message.starts_with(
            "the cell does not have the symmetry of the operations under _symmetry_equiv_pos_as_xyz but has that of _symmetry_space_group_name_h-m \"R 3\""
        ),
        "{}",
        read.diagnostics[0].message
    );
}

#[test]
fn the_cell_settles_the_unique_axis_of_a_short_monoclinic_symbol() {
    // P 21/b exists on axes c and a; gamma is the oblique angle here.
    let text = "data_test\n_cell_length_a 5\n_cell_length_b 6\n_cell_length_c 7\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 100\n_symmetry_space_group_name_H-M 'P 21/b'\nloop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nO1 O 0.1 0.2 0.3\n";
    let read = read_text(text);
    assert_eq!(read.operations.len(), 4);
    assert_eq!(read.atoms.len(), 4);
    assert_eq!(kinds(&read), [DiagnosticKind::SettingChosen]);
    let message = &read.diagnostics[0].message;
    assert!(
        message.contains("P 1 1 21/b is read: the cell does not have the symmetry of the others"),
        "{message}"
    );
}

// ---------------------------------------------------------------------------
// Real files.

#[test]
fn anisotropic_displacements_give_u_where_no_isotropic_one_is_listed() {
    let path = fixture("cod__1000126.cif");
    let read = read_cif(&path, &CifOptions::default()).unwrap();
    let u = |s: &Structure| -> Vec<f64> {
        s.sites.iter().map(|site| site.occupants[0].u_iso).collect()
    };
    assert!(
        u(&read).iter().all(|&v| v > 0.001 && v < 0.04),
        "{:?}",
        u(&read)
    );
}

#[test]
fn dummy_atoms_are_skipped() {
    let path = fixture("cod__1010642.cif");
    let read = read_cif(&path, &CifOptions::default()).unwrap();
    assert_eq!(composition(&read), formula(&[("Mg", 2.0), ("W", 2.0)]));
    assert_eq!(kinds(&read), [DiagnosticKind::DummyAtom]);
}

#[test]
fn rows_repeating_a_partly_present_atom_are_read_once_where_the_formula_says_so() {
    // A listing partly expanded: Pd1* and Pd2* repeat Pd1 and Pd2 at their
    // inversion images, O1's is not listed. Pd1 and Pd1* would fill their
    // site to 1.6, which opens the question; read once, every repeat holds
    // the declared O2 Pd2, where added and scaled they hold Pd 2.8.
    let rows = "Pd1 Pd 0.1 0.2 0.3 0.8\nPd1* Pd -0.1 -0.2 -0.3 0.8\nPd2 Pd 0.3 0.2 0.1 0.2\nPd2* Pd -0.3 -0.2 -0.1 0.2\nO1 O 0.25 0.1 0.4 1\n";
    let symmetry = "_symmetry_space_group_name_H-M 'P -1'\n";
    let declared = format!("{symmetry}_chemical_formula_sum 'O2 Pd2'\n_cell_formula_units_Z 1\n");
    let read = read_text(&cif(&declared, rows));
    assert_eq!(composition(&read), formula(&[("O", 2.0), ("Pd", 2.0)]));
    assert_eq!(kinds(&read), [DiagnosticKind::RepeatedAtom]);
    assert!(
        read.diagnostics[0]
            .message
            .starts_with("Pd1*, Pd2*: rows repeating a partly present atom of their site"),
        "{}",
        read.diagnostics[0].message
    );
    // Without declared contents, the rows add as rows on one position do,
    // and the site they overfill is scaled to a full one.
    let plain = read_text(&cif(symmetry, rows));
    assert_eq!(composition(&plain), formula(&[("O", 2.0), ("Pd", 2.8)]));
    assert_eq!(kinds(&plain), [DiagnosticKind::OverfullSite]);
    // A row repeats an earlier row, not the sum of those before it: the
    // third of three Pd rows of 0.45 fills the site past 1.
    let thrice = "Pd1 Pd 0.1 0.2 0.3 0.45\nPd1a Pd 0.1 0.2 0.3 0.45\nPd1b Pd 0.1 0.2 0.3 0.45\n";
    let declared = "_symmetry_space_group_name_H-M 'P 1'\n_chemical_formula_sum 'Pd0.45'\n_cell_formula_units_Z 1\n";
    let read = read_text(&cif(declared, thrice));
    assert_eq!(composition(&read), formula(&[("Pd", 0.45)]));
    assert_eq!(kinds(&read), [DiagnosticKind::RepeatedAtom]);
}

#[test]
fn rows_repeating_a_full_atom_are_read_once() {
    // Rows such as Br1F* repeat full atoms at symmetry images, a listing
    // partly expanded: a site cannot hold two full atoms.
    let path = fixture("cod__1100217.cif");
    let read = read_cif(&path, &CifOptions::default()).unwrap();
    // C12 H38 Br2 N8 Ni P2, Z = 4.
    let expected = formula(&[
        ("Br", 8.0),
        ("C", 48.0),
        ("H", 152.0),
        ("N", 32.0),
        ("Ni", 4.0),
        ("P", 8.0),
    ]);
    assert_eq!(composition(&read), expected);
    assert_eq!(kinds(&read), [DiagnosticKind::RepeatedAtom]);
    assert!(
        read.diagnostics[0]
            .message
            .ends_with("rows repeating a full atom of their site, which cannot hold two; each atom is read once"),
        "{}",
        read.diagnostics[0].message
    );
}

#[test]
fn the_atoms_settle_an_origin_choice_the_name_gets_wrong() {
    // The Hall symbol names origin choice 1 of F d -3 m; the coordinates are
    // origin choice 2's.
    let path = fixture("cod__2003493.cif");
    let read = read_cif(&path, &CifOptions::default()).unwrap();
    // O7 Ru2 Y2, Z = 8.
    assert_eq!(
        composition(&read),
        formula(&[("O", 56.0), ("Ru", 16.0), ("Y", 16.0)])
    );
    assert_eq!(kinds(&read), [DiagnosticKind::SettingChosen]);
    assert!(read.diagnostics[0].message.contains("F d -3 m:2 is read"));
}

#[test]
fn rhombohedral_axes_are_read_from_the_atoms() {
    // Willemite named only R -3, in rhombohedral axes.
    let path = fixture("cod__5910103.cif");
    let read = read_cif(&path, &CifOptions::default()).unwrap();
    assert_eq!(read.operations.len(), 6);
    assert_eq!(
        composition(&read),
        formula(&[("O", 24.0), ("Si", 6.0), ("Zn", 12.0)])
    );
    assert!(read.diagnostics[0].message.contains("R -3:R is read"));
}

#[test]
fn a_site_whose_mirror_images_straddle_the_merge_tolerance_is_one_atom() {
    // Sc1 lies on (x, x + 1/2, 0) to the file's four decimals, so its two
    // diagonal-mirror images are 1e-4 away: rounding takes one inside the
    // merge tolerance and leaves the other out. Snapping averages over the
    // subgroup they generate, which puts Sc1 on the special position.
    let path = fixture("cod__4001733.cif");
    let read = read_cif(&path, &CifOptions::default()).unwrap();
    // B2 Fe Ir5 Sc2, Z = 2.
    let expected = formula(&[("B", 4.0), ("Fe", 2.0), ("Ir", 10.0), ("Sc", 4.0)]);
    assert_eq!(composition(&read), expected);
    assert!(kinds(&read).is_empty(), "{:?}", kinds(&read));
}

#[test]
fn a_third_stays_as_its_site_moves_onto_its_special_position() {
    // F1 lies on (x, ½ − x, ¼) of R -3 c in rhombohedral axes, listed at
    // (−0.1667, 0.6667). 0.6667 is ⅔, which the mean of F1's images would
    // move to 0.666683, for reading again to snap back and move half way
    // on. The third stays, and x follows it along the special position.
    let path = fixture("cod__1528562.cif");
    let read = read_cif(&path, &CifOptions::default()).unwrap();
    let f1 = read.sites[0].position;
    assert_eq!((f1[1], f1[2]), (2.0 / 3.0, 0.25));
    assert!((f1[0] + 1.0 / 6.0).abs() < 1e-15, "{f1:?}");
    // F3 In, Z = 2.
    assert_eq!(composition(&read), formula(&[("F", 6.0), ("In", 2.0)]));
    assert!(kinds(&read).is_empty(), "{:?}", kinds(&read));
}

#[test]
fn a_site_read_onto_another_is_one_site_with_it() {
    // Cr2 is listed at (0.83, 0.6614, ¼), 0.004 Å off (x, 2x, ¼), and the
    // distance reads it onto the special position, where Fe2 is: one site,
    // holding both, as rows on one position make.
    let path = fixture("cod__1539664.cif");
    let read = read_cif(&path, &CifOptions::default()).unwrap();
    let fe2 = read.sites.iter().find(|s| s.label == "Fe2").unwrap();
    let species: Vec<(&str, f64)> = fe2
        .occupants
        .iter()
        .map(|o| (o.label.as_str(), o.occupancy))
        .collect();
    assert_eq!(species, [("Fe2", 0.757), ("Cr2", 0.243)]);
    assert!(read.sites.iter().all(|s| s.label != "Cr2"));
    let elements = composition(&read);
    assert_eq!((elements["Cr"], elements["Fe"]), (1.946, 6.054));
    assert_eq!(
        kinds(&read),
        [
            DiagnosticKind::MergedSites,
            DiagnosticKind::AmbiguousSpecialPosition
        ]
    );
    assert!(read.diagnostics[0].message.starts_with("Cr2 on Fe2: "));
    assert!(read.diagnostics[1]
        .message
        .ends_with("Cr2 (occupancy 0.243, 0.004 Å from it) on it"));
}

#[test]
fn sites_as_far_apart_as_the_tolerance_once_on_their_special_positions_stay_two() {
    // Se1 is listed at (0.8632, 0.8635, 0.8635), off the three-fold axis S1
    // is on at 0.8635, and its occupancy puts it on the axis, at 0.8634:
    // 1e-4 from S1, which the site tolerance keeps apart. The positions are
    // compared as written, where reading the written text compares them, so
    // rounding in the mean cannot put the two on one position in one
    // reading and apart in the other.
    let path = fixture("cod__1526224.cif");
    let read = read_cif(&path, &CifOptions::default()).unwrap();
    let labels: Vec<&str> = read.sites.iter().map(|s| s.label.as_str()).collect();
    assert_eq!(labels, ["S2", "S1", "V1", "Se1", "Ga1"]);
    // Ga0.5 S2 Se2 V2, Z = 8.
    let expected = formula(&[("Ga", 4.0), ("S", 16.0), ("Se", 16.0), ("V", 16.0)]);
    assert_eq!(composition(&read), expected);
    assert!(kinds(&read).is_empty(), "{:?}", kinds(&read));
}

#[test]
fn half_atoms_at_mirror_images_add_up_to_full_ones() {
    // SHELX lists the two H of a CH2 on a mirror at half occupancy each; they
    // add up to full atoms, as the formula says.
    let path = fixture("cod__7046814.cif");
    let read = read_cif(&path, &CifOptions::default()).unwrap();
    // C8 H16 Br2 O2 Yb, Z = 2.
    let expected = formula(&[
        ("Br", 4.0),
        ("C", 16.0),
        ("H", 32.0),
        ("O", 4.0),
        ("Yb", 2.0),
    ]);
    assert_eq!(composition(&read), expected);
}

#[test]
fn slightly_overfull_sites_are_scaled_to_full_ones() {
    let path = fixture("cod__9005920.cif");
    let read = read_cif(&path, &CifOptions::default()).unwrap();
    let site = read.sites.iter().find(|s| s.label == "MgM2").unwrap();
    let total: f64 = site.occupants.iter().map(|o| o.occupancy).sum();
    assert!((total - 1.0).abs() < 1e-12, "{total}");
    assert_eq!(kinds(&read), [DiagnosticKind::OverfullSite]);
}

#[test]
fn magnetic_structures_are_read_without_their_moments() {
    // The operations on positions are each centring after each operation,
    // time reversal left out.
    let text = "data_magnetic
_cell_length_a 5
_cell_length_b 6
_cell_length_c 7
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
loop_
_space_group_symop_magn_operation.id
_space_group_symop_magn_operation.xyz
1 x,y,z,+1
2 -x,-y,-z,+1
loop_
_space_group_symop_magn_centering.id
_space_group_symop_magn_centering.xyz
1 x,y,z,+1
2 x+1/2,y+1/2,z,-1
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Fe1 Fe 0.1 0.2 0.3
loop_
_atom_site_moment.label
_atom_site_moment.crystalaxis_x
_atom_site_moment.crystalaxis_y
_atom_site_moment.crystalaxis_z
Fe1 3.5 0 0
";
    let read = read_text(text);
    assert_eq!((read.operations.len(), read.atoms.len()), (4, 4));
    assert_eq!(kinds(&read), [DiagnosticKind::IgnoredMagnetism]);
    // Translations rounded in the file are read exact before they combine,
    // so that their rounding does not add up past what is read exact.
    let rounded = text
        .replace("2 -x,-y,-z,+1", "2 -x+0.0009,-y,-z,+1")
        .replace("2 x+1/2,y+1/2,z,-1", "2 x+0.5009,y+0.5,z,-1");
    assert_eq!(read_text(&rounded).operations.len(), 4);
}

#[test]
fn cartesian_coordinates_are_read_through_the_files_transformation() {
    let text = |transformation: &str| {
        format!(
            "data_cartesian\n_cell_length_a 4\n_cell_length_b 4\n_cell_length_c 4\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n_symmetry_space_group_name_H-M 'P 1'\n{transformation}loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_Cartn_x\n_atom_site_Cartn_y\n_atom_site_Cartn_z\nNa1 Na 1 2 3\n"
        )
    };
    let fract = "_atom_sites_fract_tran_matrix_11 0.25\n_atom_sites_fract_tran_matrix_12 0\n_atom_sites_fract_tran_matrix_13 0\n_atom_sites_fract_tran_matrix_21 0\n_atom_sites_fract_tran_matrix_22 0.25\n_atom_sites_fract_tran_matrix_23 0\n_atom_sites_fract_tran_matrix_31 0\n_atom_sites_fract_tran_matrix_32 0\n_atom_sites_fract_tran_matrix_33 0.25\n";
    // The transformation the other way is inverted.
    let cartn = fract
        .replace("fract_tran", "Cartn_tran")
        .replace(" 0.25\n", " 4\n");
    for transformation in [fract.to_string(), cartn] {
        let read = read_text(&text(&transformation));
        assert_eq!(read.sites[0].position, [0.25, 0.5, 0.75]);
    }
    // Without the file's transformation, there is no reading.
    let err = read_cif_str(&text(""), &CifOptions::default())
        .unwrap_err()
        .to_string();
    assert!(err.contains("Cartesian coordinates need"), "{err}");
    // A singular map gives no three-dimensional coordinates in either direction.
    for name in ["fract", "Cartn"] {
        let singular = fract
            .replace("fract", name)
            .replace("_matrix_22 0.25", "_matrix_22 0");
        let err = read_cif_str(&text(&singular), &CifOptions::default())
            .unwrap_err()
            .to_string();
        assert!(
            err.contains(&format!("_atom_sites_{name}_tran_matrix has no inverse")),
            "{err}"
        );
    }
    // Nor where it takes a position beyond the numbers.
    let beyond = fract.replace("_matrix_12 0\n", "_matrix_12 1e308\n");
    let err = read_cif_str(&text(&beyond), &CifOptions::default())
        .unwrap_err()
        .to_string();
    assert!(err.contains("no finite fractional position"), "{err}");
    // An exponent at the end of its range gives a coordinate's precision.
    let read = read_text(&text(fract).replace("Na1 Na 1 2 3", "Na1 Na 0.0e-2147483648 2 3"));
    assert_eq!(read.sites[0].position, [0.0, 0.5, 0.75]);
}

#[test]
fn modulated_structures_are_read_as_their_average() {
    // The first three dimensions of the superspace operations, and the
    // average structure's atoms.
    let path = fixture("cod__2100690.cif");
    let read = read_cif(&path, &CifOptions::default()).unwrap();
    // Its 16 listed operations are kept, placing the 7 sites' 52 atoms.
    assert_eq!(
        read.symmetry_source,
        SymmetrySource::Listed {
            tag: "_space_group_symop_ssg_operation_algebraic".into()
        }
    );
    assert_eq!(
        (read.operations.len(), read.sites.len(), read.atoms.len()),
        (16, 7, 52)
    );
    assert!(
        kinds(&read).contains(&DiagnosticKind::IgnoredModulation),
        "{:?}",
        kinds(&read)
    );
}

// ---------------------------------------------------------------------------
// Syntax.

const CSCL_ATOMS: &str = "loop_
_atom_site.label
_atom_site.type_symbol
_atom_site.fract_x
_atom_site.fract_y
_atom_site.fract_z
Cs1 Cs 0 0 0
Cl1 Cl 0.5 0.5 0.5
";

#[test]
fn standard_syntax_ddlm_names_text_fields_and_end_lines() {
    let text = format!(
        "data_ddlm
_Cell.Length_A 4.1
_cell.length_b 4.1
_CELL.LENGTH_C 4.1
_cell.angle_alpha 90
_cell.angle_beta 90
_cell.angle_gamma 90
_space_group.name_H-M_alt 'P m -3 m'
_publ_section_title 'A # in a title'   # a comment
_iucr_refine_fcf_details
;
data_embedded
_refln_index_h 1
;
{CSCL_ATOMS}END
not CIF, after the END line
"
    );
    let read = read_text(&text);
    assert_eq!(read.name, "ddlm");
    assert_eq!(read.cell.a, 4.1);
    assert_eq!(read.operations.len(), 48);
    assert_eq!(composition(&read), formula(&[("Cl", 1.0), ("Cs", 1.0)]));
    assert_eq!(
        read.symmetry_source,
        SymmetrySource::Table {
            tag: "_space_group_name_h-m_alt".into(),
            value: "P m -3 m".into()
        }
    );
    assert!(read.diagnostics.is_empty(), "{:?}", read.diagnostics);
}

#[test]
fn cif2_files_read_with_their_lists_and_triple_quotes() {
    let text = format!(
        "#\\#CIF_2.0
data_cif2
_audit_conform.dict_name ['cif_core.dic' 'cif_pow.dic']
_publ_section_title '''A title
over two lines'''
_cell.length_a 4.1
_cell.length_b 4.1
_cell.length_c 4.1
_cell.angle_alpha 90
_cell.angle_beta 90
_cell.angle_gamma 90
_space_group.name_H-M_alt 'P m -3 m'
{CSCL_ATOMS}"
    );
    let read = read_text(&text);
    assert_eq!(composition(&read), formula(&[("Cl", 1.0), ("Cs", 1.0)]));
}

// ---------------------------------------------------------------------------
// Rows.

#[test]
fn species_sharing_a_site_keep_their_rows_labels() {
    // A disordered site listed as two rows; a third row of Fe on the same
    // position adds to the first and keeps its label.
    let text = cif(
        "",
        "Fe1 Fe 0.1 0.2 0.3 0.4\nMn1 Mn 0.1 0.2 0.3 0.3\nFe2 Fe 0.1 0.2 0.3 0.2\nO1 O 0.5 0.5 0.5 1\n",
    );
    let read = read_text(&text);
    let labels: Vec<Vec<&str>> = read
        .sites
        .iter()
        .map(|site| site.occupants.iter().map(|o| o.label.as_str()).collect())
        .collect();
    assert_eq!(labels, [vec!["Fe1", "Mn1"], vec!["O1"]]);
}

#[test]
fn groups_deuterium_and_placeholder_elements() {
    let text = cif(
        "",
        "O1 OH 0.1 0.1 0.1 1\nD1 D 0.2 0.2 0.2 1\nO2 Ow 0.3 0.3 0.3 1\nW1 H2O 0.4 0.4 0.4 1\n",
    );
    // A type symbol written as the formula of a group is its first atom
    // other than hydrogen; Ow is O by its first letter; deuterium stays D.
    let read = read_text(&text);
    assert_eq!(composition(&read), formula(&[("D", 1.0), ("O", 3.0)]));
    assert_eq!(
        kinds(&read),
        [DiagnosticKind::PseudoAtom, DiagnosticKind::NoSymmetry]
    );
    assert!(read.diagnostics[0]
        .message
        .contains("O1 (OH as O), W1 (H2O as O)"));
    // Two letters naming one element whose first letter names another are
    // read as the first letter where the declared formula lists it alone.
    let open = "data_test\n_cell_length_a 5\n_cell_length_b 6\n_cell_length_c 7\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n_symmetry_space_group_name_H-M 'P 1'\nloop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nCN1 0.1 0.2 0.3\nN1 0.3 0.3 0.3\n";
    let declared = open.replace(
        "_symmetry_space_group_name_H-M 'P 1'\n",
        "_symmetry_space_group_name_H-M 'P 1'\n_chemical_formula_sum 'C N'\n_cell_formula_units_Z 1\n",
    );
    let read = read_text(&declared);
    assert_eq!(composition(&read), formula(&[("C", 1.0), ("N", 1.0)]));
    assert_eq!(kinds(&read), [DiagnosticKind::AmbiguousElement]);
    // The formula names its elements without Z. Labels as mineral databases
    // write them: Wat is water's oxygen, NH4 the ammonium's nitrogen.
    let labels = open
        .replace(
            "_symmetry_space_group_name_H-M 'P 1'\n",
            "_symmetry_space_group_name_H-M 'P 1'\n_chemical_formula_sum 'C H4 N2 O'\n",
        )
        .replace(
            "N1 0.3 0.3 0.3\n",
            "N1 0.3 0.3 0.3\nNH4 0.5 0.5 0.5\nWat1 0.7 0.7 0.7\n",
        );
    let read = read_text(&labels);
    assert_eq!(
        composition(&read),
        formula(&[("C", 1.0), ("N", 2.0), ("O", 1.0)])
    );
    assert_eq!(
        kinds(&read),
        [DiagnosticKind::PseudoAtom, DiagnosticKind::AmbiguousElement]
    );
    assert!(read.diagnostics[0].message.contains("Wat1 (Wat1 as O)"));
    assert!(read.diagnostics[1]
        .message
        .contains("CN1 (CN1 as C), NH4 (NH4 as N)"));
    // Without one, the two letters are the element.
    let read = read_text(open);
    assert_eq!(composition(&read), formula(&[("Cn", 1.0), ("N", 1.0)]));
    assert_eq!(kinds(&read), []);
    // A placeholder type names no element.
    for code in ["M", "X"] {
        let err = read_cif_str(
            &cif("", &format!("A1 {code} 0.1 0.1 0.1 1\n")),
            &CifOptions::default(),
        )
        .unwrap_err()
        .to_string();
        assert!(
            err.contains(&format!("A1: {code:?} names no element")),
            "{err}"
        );
    }
}

#[test]
fn missing_values_take_the_dictionary_defaults() {
    let text = "data_missing
_cell_length_a 5
_cell_length_b 5
_cell_length_c 5
loop_
_atom_site_label
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Na1 0 0 0 .
Cl1 0.5 0.5 0.5 1
X1 ? ? ? ?
K1 0.1 . 0.3 1
O1 0.25 0.25 0.25 0
";
    let read = read_text(text);
    assert_eq!(read.cell.gamma, 90.0);
    assert_eq!(composition(&read), formula(&[("Cl", 1.0), ("Na", 1.0)]));
    // A row giving a placeholder for any coordinate gives no position.
    let placeholders = &read.diagnostics[3].message;
    assert!(
        placeholders.starts_with("2 atom row(s) give a placeholder"),
        "{placeholders}"
    );
    assert_eq!(
        kinds(&read),
        [
            DiagnosticKind::DefaultValue,
            DiagnosticKind::DefaultValue,
            DiagnosticKind::DefaultValue,
            DiagnosticKind::PlaceholderRow,
            DiagnosticKind::ZeroOccupancy,
            DiagnosticKind::NoSymmetry,
        ]
    );
}

#[test]
fn an_uncertainty_must_end_the_number() {
    let row = |x: &str| cif("", &format!("O1 O {x} 0 0 1\n"));
    for x in ["0.1(2)", "1e-1(2)", "1.0E-1(2)"] {
        assert_eq!(read_text(&row(x)).sites[0].position[0], 0.1);
    }
    for x in [
        "0.1(2",
        "0.1()",
        "0.1(a)",
        "0.1(2)junk",
        "0.1(2)(3)",
        "1.0(2)e-1",
    ] {
        let err = read_cif_str(&row(x), &CifOptions::default()).unwrap_err();
        assert!(err.to_string().contains("is not a number"), "{x}: {err}");
    }
    let bad = cif("", "Fe1 Fe 0 0 0 0.33(9)junk\n");
    assert!(read_cif_str(&bad, &CifOptions::default()).is_err());
}

#[test]
fn negative_occupancy_cannot_be_read_as_zero() {
    let text = cif("", "Fe1 Fe 0 0 0 -0.2\nO1 O 0.5 0.5 0.5 1\n");
    let err = read_cif_str(&text, &CifOptions::default()).unwrap_err();
    assert!(err.to_string().contains("Fe1: negative occupancy -0.2"));
}

#[test]
fn a_full_occupant_with_rounding_excess_can_be_written() {
    for rows in [
        "Fe1 Fe 0 0 0 1.0000005\n",
        "Fe1 Fe 0 0 0 0.5\nFe2 Fe 0 0 0 0.5000005\n",
    ] {
        let read = read_text(&cif("_space_group_IT_number 1\n", rows));
        assert_eq!(read.sites[0].occupants[0].occupancy, 1.0);
        let written = cifmi::write_cif_str(&read).unwrap();
        let again = read_text(&written);
        assert_eq!(again.sites, read.sites);
        assert_eq!(cifmi::write_cif_str(&again).unwrap(), written);
    }
}

#[test]
fn negative_displacements_are_read_as_none() {
    let text = "data_b
_cell_length_a 5
_cell_length_b 5
_cell_length_c 5
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
loop_
_atom_site_label
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_U_iso_or_equiv
Na1 0 0 0 -0.01
Cl1 0.5 0.5 0.5 0.01
";
    let read = read_text(text);
    assert_eq!(read.sites[0].occupants[0].u_iso, 0.0);
    assert_eq!(read.sites[1].occupants[0].u_iso, 0.01);
    assert!(kinds(&read).contains(&DiagnosticKind::IgnoredDisplacement));
}

#[test]
fn b_is_read_as_u_and_a_listed_u_comes_first() {
    let text = "data_b
_cell_length_a 5
_cell_length_b 5
_cell_length_c 5
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
loop_
_atom_site_label
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_B_iso_or_equiv
_atom_site_U_iso_or_equiv
Na1 0 0 0 1.5 ?
Cl1 0.5 0.5 0.5 1.5 0.02
";
    let read = read_text(text);
    let u: Vec<f64> = read
        .sites
        .iter()
        .map(|site| site.occupants[0].u_iso)
        .collect();
    assert_eq!(u, [1.5 / (8.0 * PI * PI), 0.02]);
}

#[test]
fn an_unreadable_oxidation_number_leaves_the_others_theirs() {
    // Fe's number cannot be read and O's is a placeholder: Mn keeps its own
    // and Fe's is reported.
    let text = cif(
        "loop_\n_atom_type_symbol\n_atom_type_oxidation_number\nFe3+ x\nMn2+ 2\nO2- ?\n",
        "Fe1 Fe3+ 0 0 0 1\nMn1 Mn2+ 0.5 0.5 0.5 1\nO1 O2- 0.5 0 0 1\n",
    );
    let oxidation = |s: &Structure| -> BTreeMap<String, f64> {
        s.sites
            .iter()
            .map(|site| (site.label.clone(), site.occupants[0].oxidation))
            .collect()
    };
    let expected = |fe, mn, o| formula(&[("Fe1", fe), ("Mn1", mn), ("O1", o)]);
    let read = read_text(&text);
    assert_eq!(oxidation(&read), expected(0.0, 2.0, 0.0));
    let note = read
        .diagnostics
        .iter()
        .find(|d| d.kind == DiagnosticKind::IgnoredOxidationState)
        .expect("the unreadable number is reported");
    assert!(note.message.starts_with("Fe3+ (x)"), "{}", note.message);
}

#[test]
fn missing_oxidation_numbers_do_not_take_another_types_number() {
    let read = |types: &str| {
        read_text(&cif(
            &format!("loop_\n_atom_type_symbol\n_atom_type_oxidation_number\n{types}"),
            "Fe1 Fe2+ 0 0 0 0.5\nFe2 Fe3+ 0 0 0 0.5\nFe3 Fe 0.5 0.5 0.5 1\n",
        ))
    };
    for missing in ["?", ".", "bad"] {
        let s = read(&format!("Fe2+ {missing}\nFe3+ 3\nFe {missing}\n"));
        let mixed = &s.sites[0].occupants;
        assert_eq!(mixed.len(), 2);
        assert_eq!((mixed[0].oxidation, mixed[0].occupancy), (0.0, 0.5));
        assert_eq!((mixed[1].oxidation, mixed[1].occupancy), (3.0, 0.5));
        assert_eq!(s.sites[1].occupants[0].oxidation, 0.0);
        assert_eq!(
            kinds(&s).contains(&DiagnosticKind::IgnoredOxidationState),
            missing == "bad"
        );
        let again = read_text(&cifmi::write_cif_str(&s).unwrap());
        assert_eq!(again.sites, s.sites);
    }
    // A bare, unlisted type has no unique number when two are given.
    for types in ["Fe2+ 2\nFe3+ 3\n", "Fe3+ 3\nFe2+ 2\n"] {
        let s = read(types);
        assert_eq!(s.sites[1].occupants[0].oxidation, 0.0);
    }
    // A single number can be read under the bare symbol, but cannot
    // supply the number of a different charge.
    let s = read("Fe3+ 3\n");
    assert_eq!(s.sites[1].occupants[0].oxidation, 3.0);
    assert_eq!(s.sites[0].occupants[0].oxidation, 0.0);
}

#[test]
fn oxidation_table_matches_equivalent_charge_spellings() {
    let s = read_text(&cif(
        "loop_\n_atom_type_symbol\n_atom_type_oxidation_number\nLi+ 1\nO-2 -2\nFe3+ 2.8\nFe2+ 2\n",
        "Li1 Li1+ 0 0 0 1\nO1 O2- 0.5 0.5 0.5 1\nFe1 Fe+3 0.5 0 0 1\n",
    ));
    let numbers: Vec<_> = s
        .sites
        .iter()
        .map(|site| site.occupants[0].oxidation)
        .collect();
    assert_eq!(numbers, [1.0, -2.0, 2.8]);
}

#[test]
fn oxidation_aliases_match_parsed_charges_and_respect_exact_entries() {
    let oxidation = |types: &str, code: &str| {
        let text = cif(
            &format!("loop_\n_atom_type_symbol\n_atom_type_oxidation_number\n{types}"),
            &format!("Fe1 {code} 0 0 0 1\n"),
        );
        read_text(&text).sites[0].occupants[0].oxidation
    };
    for code in ["Fe03+", "Fe+003", "FE3+", "fe+3"] {
        assert_eq!(oxidation("Fe3+ 2.8\n", code), 2.8, "{code}");
    }
    assert_eq!(oxidation("FE03+ 2.8\n", "Fe3+"), 2.8);
    let neutral = "Fe 3\nFe0+ 0\n";
    assert_eq!(oxidation(neutral, "Fe3+"), 3.0);
    assert_eq!(oxidation(neutral, "FE"), 3.0);
    assert_eq!(oxidation(neutral, "FE+0"), 0.0);
    assert_eq!(oxidation("Fe0+ 0.2\nFe 3\n", "Fe-0"), 0.2);
    for types in ["Fe3+ 2.8\nFe+3 3\n", "Fe+3 3\nFe3+ 2.8\n"] {
        assert_eq!(oxidation(types, "Fe3+"), 2.8);
        assert_eq!(oxidation(types, "Fe+3"), 3.0);
        assert_eq!(oxidation(types, "Fe03+"), 0.0);
    }
    let types = "Fe 3\nFe3+ 2.8\nFe03+ ?\n";
    assert_eq!(oxidation(types, "Fe03+"), 0.0);
    assert_eq!(oxidation(types, "Fe3+"), 2.8);
    assert_eq!(oxidation(types, "FE3+"), 0.0);
}

#[test]
fn charged_types_and_labels_only_use_compatible_bare_numbers() {
    for (code, expected) in [
        ("FE3+", 3.0),
        ("FE2+", 0.0),
        ("Fe0+", 0.0),
        ("fe+03", 3.0),
        ("Fe++3", 0.0),
        ("Fe-3+", 0.0),
        ("FE--3", 0.0),
        ("Fe+-A", 0.0),
        ("Fe128+", 0.0),
    ] {
        let table = "loop_\n_atom_type_symbol\n_atom_type_oxidation_number\nFe 3\n";
        let typed = cif(table, &format!("Fe1 {code} 0 0 0 1\n"));
        let label =
            cif(table, &format!("{code} 0 0 0 1\n")).replace("_atom_site_type_symbol\n", "");
        for text in [typed, label] {
            assert_eq!(
                read_text(&text).sites[0].occupants[0].oxidation,
                expected,
                "{text}"
            );
        }
    }
}

#[test]
fn bare_oxidation_numbers_match_charges_and_hyphenated_labels() {
    let table = "loop_\n_atom_type_symbol\n_atom_type_oxidation_number\nLi 1\nO -2\nFe 3\n";
    let numbers = |text: &str| {
        read_text(text)
            .sites
            .iter()
            .map(|site| site.occupants[0].oxidation)
            .collect::<Vec<_>>()
    };
    let typed = cif(
        table,
        "Li1 Li+ 0 0 0 1\nO1 O2- 0.5 0 0 1\nFe1 Fe+3 0 0.5 0 1\nFe2 Fe2+ 0 0 0.5 1\n",
    );
    assert_eq!(numbers(&typed), [1.0, -2.0, 3.0, 0.0]);
    let labels = cif(
        table,
        "Fe1-A 0 0 0 1\nO1-bridge 0.5 0 0 1\nFe2+ 0 0.5 0 1\n",
    )
    .replace("_atom_site_type_symbol\n", "");
    assert_eq!(numbers(&labels), [3.0, -2.0, 0.0]);
}

#[test]
fn unrelated_loops_do_not_assign_oxidation_numbers_by_row() {
    let s = read_text(&cif(
        "loop_\n_atom_type_symbol\nFe\nO\nloop_\n_atom_type_oxidation_number\n-2\n3\n",
        "Fe1 Fe 0 0 0 1\nO1 O 0.5 0.5 0.5 1\n",
    ));
    assert!(s
        .sites
        .iter()
        .all(|site| site.occupants[0].oxidation == 0.0));
    assert!(kinds(&s).contains(&DiagnosticKind::IgnoredOxidationState));
}

#[test]
fn an_oversized_multiplicity_cannot_be_an_order() {
    let text = cif("_space_group_IT_number 2\n", "Fe1 Fe 0.1 0.2 0.3 1 1e22\n").replace(
        "_atom_site_occupancy\n",
        "_atom_site_occupancy\n_atom_site_symmetry_multiplicity\n",
    );
    let read = read_text(&text);
    assert_eq!(read.atoms.len(), 2);
    assert!(kinds(&read).contains(&DiagnosticKind::MultiplicityMismatch));
}

// ---------------------------------------------------------------------------
// Symmetry.

fn operations(list: &str) -> String {
    format!("loop_\n_symmetry_equiv_pos_as_xyz\n{list}")
}

#[test]
fn listed_operations_must_form_a_group() {
    let text = cif(
        &operations("x,y,z\n-x,y+1/2,-z\nx+1/2,y,z\n"),
        "Na1 Na 0.1 0.2 0.3 1\n",
    );
    let err = read_cif_str(&text, &CifOptions::default())
        .unwrap_err()
        .to_string();
    assert!(err.contains("do not form a group"), "{err}");
}

#[test]
fn repeated_and_misnamed_operations_are_reported() {
    let text = cif(
        &format!(
            "_symmetry_space_group_name_H-M 'P 21/c'\n{}",
            operations("x,y,z\n-x,-y,-z\nx,y,z\n")
        ),
        "Na1 Na 0.1 0.2 0.3 1\n",
    );
    let read = read_text(&text);
    assert_eq!(read.operations.len(), 2);
    assert_eq!(read.atoms.len(), 2);
    assert_eq!(
        kinds(&read),
        [
            DiagnosticKind::DuplicateOperation,
            DiagnosticKind::SpaceGroupMismatch
        ]
    );
}

#[test]
fn operations_under_the_current_name_are_read_before_the_older_one() {
    // COD 7711056 lists P -1's two operations under
    // _space_group_symop_operation_xyz and a stray identity under
    // _symmetry_equiv_pos_as_xyz; COD 1557221 lists one operation of its
    // C 2/c under the older name, which is no group.
    let current = "loop_\n_space_group_symop_operation_xyz\n'x, y, z'\n'-x, -y, -z'\n";
    for older in [
        "_symmetry_equiv_pos_as_xyz 'x, y, z'\n",
        "loop_\n_symmetry_equiv_pos_as_xyz\n-x,y,-z+1/2\n",
    ] {
        let text = cif(
            &format!("_space_group_name_H-M_alt 'P -1'\n{current}{older}"),
            "Na1 Na 0.1 0.2 0.3 1\n",
        );
        let read = read_text(&text);
        assert_eq!(
            read.symmetry_source,
            SymmetrySource::Listed {
                tag: "_space_group_symop_operation_xyz".into()
            }
        );
        assert_eq!(read.operations.len(), 2);
        assert_eq!(read.atoms.len(), 2);
        assert_eq!(kinds(&read), []);
    }
}

#[test]
fn listed_multiplicities_and_colliding_atoms_are_checked() {
    let text = "data_checks
_cell_length_a 5
_cell_length_b 6
_cell_length_c 7
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
loop_
_symmetry_equiv_pos_as_xyz
x,y,z
-x,-y,-z
loop_
_atom_site_label
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_symmetry_multiplicity
Na1 0.1 0.2 0.3 1
Cl1 0.14 0.2 0.3 2
";
    let read = read_text(text);
    assert_eq!(
        kinds(&read),
        [
            DiagnosticKind::MultiplicityMismatch,
            DiagnosticKind::CollidingAtoms
        ]
    );
    assert!(read.diagnostics[0]
        .message
        .contains("Na1 (listed 1, orbit 2)"));
    assert!(read.diagnostics[1]
        .message
        .contains("Na1 and Cl1, 0.200 Å apart"));
}

#[test]
fn a_column_of_site_symmetry_orders_is_read_as_orders() {
    // SHELXL writes the site-symmetry order under the multiplicity tag, the
    // older name or the current one: 1 for a general position, 2 for a site
    // on the mirror of P 2/m.
    let tagged = |tag: &str, column: &str| {
        format!(
            "data_shelxl\n_cell_length_a 5\n_cell_length_b 6\n_cell_length_c 7\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\nloop_\n_symmetry_equiv_pos_as_xyz\nx,y,z\n-x,y,-z\n-x,-y,-z\nx,-y,z\nloop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n{tag}\n{column}"
        )
    };
    for tag in [
        "_atom_site_symmetry_multiplicity",
        "_atom_site_site_symmetry_multiplicity",
    ] {
        let orders = read_text(&tagged(tag, "Na1 0.1 0.2 0.3 1\nCl1 0.3 0 0.3 2\n"));
        assert!(
            orders.diagnostics.is_empty(),
            "{tag}: {:?}",
            orders.diagnostics
        );
        assert_eq!(orders.atoms.len(), 6, "{tag}");
    }
    let text = |column: &str| tagged("_atom_site_symmetry_multiplicity", column);
    // The same listing with multiplicities reads the same, and a column
    // that is neither is reported.
    let multiplicities = read_text(&text("Na1 0.1 0.2 0.3 4\nCl1 0.3 0 0.3 2\n"));
    assert!(multiplicities.diagnostics.is_empty());
    assert_eq!(multiplicities.atoms.len(), 6);
    let wrong = read_text(&text("Na1 0.1 0.2 0.3 8\nCl1 0.3 0 0.3 2\n"));
    assert_eq!(kinds(&wrong), [DiagnosticKind::MultiplicityMismatch]);
    assert!(wrong.diagnostics[0]
        .message
        .contains("Na1 (listed 8, orbit 4)"));
}

#[test]
fn names_that_disagree_are_settled_by_the_declared_contents() {
    // The Hall symbol names P 1 2 1, the Hermann-Mauguin symbol C 2/m; the
    // formula puts eight atoms in the cell, which only C 2/m's orbit holds.
    let text = cif(
        "_symmetry_space_group_name_Hall 'P 2y'\n_symmetry_space_group_name_H-M 'C 2/m'\n_chemical_formula_sum 'Na8'\n_cell_formula_units_Z 1\n",
        "Na1 Na 0.1 0.2 0.3 1\n",
    );
    let read = read_text(&text);
    assert_eq!(
        kinds(&read),
        [
            DiagnosticKind::SpaceGroupMismatch,
            DiagnosticKind::SettingChosen
        ]
    );
    assert_eq!((read.operations.len(), read.atoms.len()), (8, 8));
    let chosen = &read.diagnostics[1].message;
    assert!(
        chosen.contains("C 1 2/m 1 is read: it holds the cell's declared contents"),
        "{chosen}"
    );
    // Without a formula, nothing tells them apart and the Hall symbol wins.
    let bare = read_text(&cif(
        "_symmetry_space_group_name_Hall 'P 2y'\n_symmetry_space_group_name_H-M 'C 2/m'\n",
        "Na1 Na 0.1 0.2 0.3 1\n",
    ));
    assert_eq!((bare.operations.len(), bare.atoms.len()), (2, 2));
    assert!(bare.diagnostics[1]
        .message
        .contains("P 1 2 1 is read: the file names it"));
    // A number that disagrees with the symbol is settled the same way.
    let numbered = read_text(&cif(
        "_symmetry_space_group_name_H-M 'P 2'\n_space_group_IT_number 10\n_chemical_formula_sum 'Na4'\n_cell_formula_units_Z 1\n",
        "Na1 Na 0.1 0.2 0.3 1\n",
    ));
    assert_eq!(
        kinds(&numbered),
        [
            DiagnosticKind::SpaceGroupMismatch,
            DiagnosticKind::SettingChosen
        ]
    );
    assert_eq!((numbered.operations.len(), numbered.atoms.len()), (4, 4));
}

#[test]
fn the_declared_contents_settle_a_site_near_a_special_position() {
    // Na off the mirror y = 0 by 0.024 Å at occupancy 0.5, which the file
    // places neither on it nor off it: one atom on the mirror holds half a
    // sodium per cell, an atom split around it one. The declared contents
    // settle it either way, before the precision of its coordinates; a
    // formula agreeing with neither reading leaves the precision to decide,
    // as does none.
    let mirror = operations("x,y,z\nx,-y,z\n");
    let read = |formula: &str, row: &str| {
        read_text(&cif(
            &format!("{mirror}_chemical_formula_sum '{formula}'\n_cell_formula_units_Z 1\n"),
            &format!("{row}O1 O 0.5 0.5 0.5 1\n"),
        ))
    };
    let on = read("Na0.5 O", "Na1 Na 0.1 0.004 0.1 0.5\n");
    assert_eq!((on.atoms.len(), on.sites[0].position[1]), (2, 0.0));
    assert_eq!(kinds(&on), [DiagnosticKind::AmbiguousSpecialPosition]);
    assert!(
        on.diagnostics[0].message.contains(
            "settled by the cell's declared contents: Na1 (occupancy 0.5, 0.024 Å from it) on it"
        ),
        "{}",
        on.diagnostics[0].message
    );
    let split = read("Na O", "Na1 Na 0.1 0.004 0.1 0.5\n");
    assert_eq!(split.atoms.len(), 3);
    assert!(split.diagnostics[0]
        .message
        .contains("settled by the cell's declared contents: Na1 (occupancy 0.5, 0.024 Å from it) split around it"));
    // Within three standard uncertainties of the mirror, the precision alone
    // would put it on the mirror; the contents say split.
    let apart = read("Na O", "Na1 Na 0.1 0.002(1) 0.1 0.5\n");
    assert_eq!(apart.atoms.len(), 3);
    // Three sodiums agree with neither reading: the precision decides, and
    // says so.
    let neither = read("Na3 O", "Na1 Na 0.1 0.004 0.1 0.5\n");
    assert_eq!(neither.atoms.len(), 3);
    assert!(
        neither.diagnostics[0].message.contains(
            "and the declared contents do not settle, read on it where their listed coordinates lie within their precision of it, else split around it: Na1 (occupancy 0.5, 0.024 Å from it) split around it"
        ),
        "{}",
        neither.diagnostics[0].message
    );
    // Occupancies written to one decimal leave both readings within the
    // rounding of the digits; the contents choose the nearer.
    let rounded = read(
        "Na5.5 O",
        "Na1 Na 0.1 0.004 0.1 0.5\nNa2 Na 0.2 0.2 0.2 0.5\nNa3 Na 0.3 0.3 0.3 0.5\nNa4 Na 0.4 0.3 0.2 0.5\nNa5 Na 0.3 0.2 0.4 0.5\nNa6 Na 0.2 0.4 0.3 0.5\n",
    );
    let na1 = rounded.atoms.iter().filter(|a| a.site == 0).count();
    assert_eq!(na1, 1);
    assert!(rounded.diagnostics[0].message.contains(
        "settled by the cell's declared contents: Na1 (occupancy 0.5, 0.024 Å from it) on it"
    ));
    // Two open sites of one element are settled together: K at 0.25 near
    // the mirror and the Na above, with the formula holding both split.
    let both = read(
        "Na K0.5 O",
        "Na1 Na 0.1 0.004 0.1 0.5\nK1 K 0.3 0.003 0.3 0.25\n",
    );
    assert_eq!(both.atoms.len(), 5);
    assert!(both.diagnostics[0]
        .message
        .contains("Na1 (occupancy 0.5, 0.024 Å from it) split around it, K1 (occupancy 0.25, 0.018 Å from it) split around it"));
}

#[test]
fn sites_near_special_positions_snap_where_the_file_says_so() {
    // Off the mirror y = 0 by 0.024 Å (y = 0.004 in a 6 Å cell).
    let mirror = operations("x,y,z\nx,-y,z\n");
    let read = |row: &str| read_text(&cif(&mirror, row));
    // At occupancy 1 the two images cannot both be atoms: snapped.
    let full = read("Na1 Na 0.1 0.004 0.1 1\n");
    assert_eq!((full.atoms.len(), full.sites[0].position[1]), (1, 0.0));
    assert!(full.diagnostics.is_empty(), "{:?}", full.diagnostics);
    // At 0.5 they can be an atom split around the mirror: listed off it by
    // more than the rounding of the digits, kept apart and reported.
    let half = read("Na1 Na 0.1 0.004 0.1 0.5\n");
    assert_eq!(half.atoms.len(), 2);
    assert_eq!(kinds(&half), [DiagnosticKind::AmbiguousSpecialPosition]);
    assert!(half.diagnostics[0].message.contains("split around it"));
    // Within three standard uncertainties of it: on the mirror.
    let near = read("Na1 Na 0.1 0.004(2) 0.1 0.5\n");
    assert_eq!(near.atoms.len(), 1);
    assert!(near.diagnostics[0].message.contains("on it"));
    // Within the site tolerance, images are one atom whatever the occupancy.
    let rounded = read("Na1 Na 0.1 0.00004 0.1 0.5\n");
    assert_eq!(rounded.atoms.len(), 1);
    assert!(rounded.diagnostics.is_empty(), "{:?}", rounded.diagnostics);
    // A listed site symmetry order decides without the distance.
    let listed = |order: u32| {
        let text = cif(&mirror, "Na1 Na 0.1 0.004 0.1 0.5\n").replace(
            "_atom_site_occupancy\n",
            "_atom_site_occupancy\n_atom_site_site_symmetry_order\n",
        );
        read_text(&text.replace("0.5\n", &format!("0.5 {order}\n")))
    };
    assert_eq!(listed(2).atoms.len(), 1);
    assert_eq!(listed(1).atoms.len(), 2);
    assert!(listed(1).diagnostics.is_empty());
}

/// [`cif`] with the column `tag` after the occupancy, its values ending the
/// rows of `atoms`.
fn with_column(symmetry: &str, tag: &str, atoms: &str) -> String {
    cif(symmetry, atoms).replace(
        "_atom_site_occupancy\n",
        &format!("_atom_site_occupancy\n{tag}\n"),
    )
}

#[test]
fn the_file_places_a_site_near_a_special_position_by_its_own_word() {
    // Na 0.024 Å off the mirror y = 0 at occupancy 0.5: one atom on the
    // mirror, or an atom split around it. The site-symmetry multiplicity, a
    // special-position constraint among the refinement flags and a
    // negative disorder group (disordered about a special position) each
    // place it, as the CIF dictionary defines them, without the distance.
    let mirror = operations("x,y,z\nx,-y,z\n");
    let read = |tag: &str, value: &str| {
        read_text(&with_column(
            &mirror,
            tag,
            &format!("Na1 Na 0.1 0.004 0.1 0.5 {value}\n"),
        ))
    };
    for (tag, value, atoms) in [
        ("_atom_site_site_symmetry_multiplicity", "1", 1),
        ("_atom_site_site_symmetry_multiplicity", "2", 2),
        ("_atom_site_refinement_flags_posn", "S", 1),
        ("_atom_site_refinement_flags", "SDU", 1),
        ("_atom_site_disorder_group", "-1", 2),
    ] {
        let read = read(tag, value);
        assert_eq!(read.atoms.len(), atoms, "{tag} {value}");
        assert!(
            read.diagnostics.is_empty(),
            "{tag} {value}: {:?}",
            read.diagnostics
        );
    }
    // A positive disorder group says nothing of it, nor do a constraint and
    // a negative group together: the distance decides, and is reported.
    for (tag, value) in [
        ("_atom_site_disorder_group", "1"),
        ("_atom_site_refinement_flags_posn", "."),
    ] {
        let read = read(tag, value);
        assert_eq!(read.atoms.len(), 2, "{tag} {value}");
        assert_eq!(kinds(&read), [DiagnosticKind::AmbiguousSpecialPosition]);
    }
    let both = read_text(
        &with_column(
            &mirror,
            "_atom_site_refinement_flags_posn",
            "Na1 Na 0.1 0.004 0.1 0.5 S -1\n",
        )
        .replace(
            "_atom_site_refinement_flags_posn\n",
            "_atom_site_refinement_flags_posn\n_atom_site_disorder_group\n",
        ),
    );
    assert_eq!(kinds(&both), [DiagnosticKind::AmbiguousSpecialPosition]);
    // On a site its own images already put on a special position, a
    // constraint says nothing more, and a negative group keeps the site
    // split, beside a constraint or not. Na on the mirror x = 0, 0.012 Å
    // from the two-fold axis, at occupancy 0.25: two atoms on the mirror, or
    // one on the axis.
    let axis = operations("x,y,z\n-x,-y,z\n-x,y,z\nx,-y,z\n");
    let flagged = |flags: &str, group: &str| {
        read_text(
            &with_column(
                &axis,
                "_atom_site_refinement_flags_posn",
                &format!("Na1 Na 0 0.002(1) 0.1 0.25 {flags} {group}\n"),
            )
            .replace(
                "_atom_site_refinement_flags_posn\n",
                "_atom_site_refinement_flags_posn\n_atom_site_disorder_group\n",
            ),
        )
    };
    for (flags, group) in [("S", "-1"), (".", "-1")] {
        let read = flagged(flags, group);
        assert_eq!(read.atoms.len(), 2, "{flags} {group}");
        assert_eq!(kinds(&read), [], "{flags} {group}");
    }
    let constrained = flagged("S", ".");
    assert_eq!(constrained.atoms.len(), 1);
    assert_eq!(
        kinds(&constrained),
        [DiagnosticKind::AmbiguousSpecialPosition]
    );
    // At occupancy 1 the images cannot be two atoms, whatever the file says:
    // one atom on the mirror, its listed multiplicity reported.
    let full = read_text(&with_column(
        &mirror,
        "_atom_site_site_symmetry_multiplicity",
        "Na1 Na 0.1 0.004 0.1 1 2\n",
    ));
    assert_eq!((full.atoms.len(), full.sites[0].position[1]), (1, 0.0));
    assert_eq!(kinds(&full), [DiagnosticKind::MultiplicityMismatch]);
}

#[test]
fn a_site_the_file_places_on_a_special_position_is_read_on_it_from_farther_off() {
    // B1 of COD 7104468 has site-symmetry order 2 and a special-position
    // constraint, its images 0.08 Å apart: one boron on the special
    // position, as the file says, not two. Here Na is 0.06 Å off the mirror
    // y = 0, its images 0.12 Å apart.
    let mirror = operations("x,y,z\nx,-y,z\n");
    for (tag, value) in [
        ("_atom_site_site_symmetry_order", "2"),
        ("_atom_site_site_symmetry_multiplicity", "1"),
        ("_atom_site_refinement_flags_posn", "S"),
    ] {
        let read = read_text(&with_column(
            &mirror,
            tag,
            &format!("Na1 Na 0.1 0.01 0.1 1 {value}\n"),
        ));
        assert_eq!(
            (read.atoms.len(), read.sites[0].position[1]),
            (1, 0.0),
            "{tag}"
        );
        assert_eq!(kinds(&read), [DiagnosticKind::DeclaredSpecialPosition]);
        assert!(
            read.diagnostics[0]
                .message
                .starts_with("Na1 (0.060 Å from it): listed off the special position"),
            "{}",
            read.diagnostics[0].message
        );
    }
    // Without the file's word they are two atoms, too close together.
    let bare = read_text(&cif(&mirror, "Na1 Na 0.1 0.01 0.1 1\n"));
    assert_eq!(bare.atoms.len(), 2);
    assert_eq!(kinds(&bare), [DiagnosticKind::CollidingAtoms]);
    // Images farther apart than the collision distance can be two atoms:
    // the file's word does not move them, and its multiplicity is reported
    // (Cl1, at a general position, shows the column holds multiplicities).
    let apart = read_text(&with_column(
        &mirror,
        "_atom_site_site_symmetry_multiplicity",
        "Na1 Na 0.1 0.05 0.1 1 1\nCl1 Cl 0.3 0.3 0.3 1 2\n",
    ));
    assert_eq!(apart.atoms.len(), 4);
    assert_eq!(kinds(&apart), [DiagnosticKind::MultiplicityMismatch]);
}

#[test]
fn a_site_split_around_one_special_position_on_another_is_read_as_listed() {
    // Na 0.01 Å off the mirror x = 0 and 0.012 Å off y = 0 in P m m 2, with
    // multiplicity 2. At occupancy 0.5 it is on the nearer mirror, split
    // around the two-fold axis, its halves one sodium together. At
    // occupancy 1 they would be two atoms 0.024 Å apart: one atom on the
    // axis, its listed multiplicity reported.
    let mm2 = operations("x,y,z\n-x,-y,z\nx,-y,z\n-x,y,z\n");
    let read = |occupancy: &str| {
        read_text(&with_column(
            &mm2,
            "_atom_site_site_symmetry_multiplicity",
            &format!("Na1 Na 0.002 0.002 0.1 {occupancy} 2\n"),
        ))
    };
    let half = read("0.5");
    assert_eq!(
        (half.atoms.len(), half.sites[0].position),
        (2, [0.0, 0.002, 0.1])
    );
    assert!(half.diagnostics.is_empty(), "{:?}", half.diagnostics);
    let full = read("1");
    assert_eq!(
        (full.atoms.len(), full.sites[0].position),
        (1, [0.0, 0.0, 0.1])
    );
    assert_eq!(kinds(&full), [DiagnosticKind::MultiplicityMismatch]);
}

#[test]
fn a_reading_that_keeps_images_too_close_together_does_not_stand() {
    // Na 0.02 Å from the mirror x = 0 and 0.019 Å from y = 0 in P m m 2,
    // with multiplicity 2. At occupancy 0.6, on either mirror it would keep
    // two images 0.04 Å apart that hold 1.2 atoms: one atom on the two-fold
    // axis, its listed multiplicity reported. At occupancy 0.5 the two hold
    // one atom: on the nearer mirror, y = 0.
    let mm2 = operations("x,y,z\n-x,-y,z\nx,-y,z\n-x,y,z\n");
    let read = |occupancy: &str| {
        read_text(&with_column(
            &mm2,
            "_atom_site_site_symmetry_multiplicity",
            &format!("Na1 Na 0.004 0.0032 0.1 {occupancy} 2\n"),
        ))
    };
    let crowded = read("0.6");
    assert_eq!(
        (crowded.atoms.len(), crowded.sites[0].position),
        (1, [0.0, 0.0, 0.1])
    );
    assert_eq!(kinds(&crowded), [DiagnosticKind::MultiplicityMismatch]);
    assert!(
        crowded.diagnostics[0]
            .message
            .contains("Na1 (listed 2, orbit 1)"),
        "{}",
        crowded.diagnostics[0].message
    );
    let half = read("0.5");
    assert_eq!(
        (half.atoms.len(), half.sites[0].position),
        (2, [0.004, 0.0, 0.1])
    );
    assert!(half.diagnostics.is_empty(), "{:?}", half.diagnostics);
}

#[test]
fn the_declared_order_is_found_past_a_nearer_special_position() {
    // Na in P -6, 0.07 Å from the mirror z = 0 and 0.1 Å from the
    // three-fold axis, at occupancy 0.3. The mirror moves it least, and the
    // subgroups grown in the order the operations move it go from the
    // mirror straight to the whole group. Order 3 puts it on the axis: two
    // atoms 0.14 Å apart across the mirror, as the file says, not six.
    let p6 = operations("x,y,z\n-y,x-y,z\n-x+y,-x,z\nx,y,-z\n-y,x-y,-z\n-x+y,-x,-z\n");
    for (tag, value) in [
        ("_atom_site_site_symmetry_order", "3"),
        ("_atom_site_site_symmetry_multiplicity", "2"),
    ] {
        let read = read_text(
            &with_column(&p6, tag, &format!("Na1 Na 0.02 0 0.01 0.3 {value}\n"))
                .replace("_cell_length_b 6\n", "_cell_length_b 5\n")
                .replace("_cell_angle_gamma 90\n", "_cell_angle_gamma 120\n"),
        );
        let [x, y, z] = read.sites[0].position;
        assert_eq!((read.atoms.len(), x, y), (2, 0.0, 0.0), "{tag}");
        assert!((z - 0.01).abs() < 1e-12, "{tag}: {z}");
        assert_eq!(kinds(&read), [DiagnosticKind::DeclaredSpecialPosition]);
        assert!(
            read.diagnostics[0]
                .message
                .starts_with("Na1 (0.100 Å from it): listed off the special position"),
            "{}",
            read.diagnostics[0].message
        );
    }
}

#[test]
fn a_special_position_that_nearer_images_give_is_not_reported_as_the_files_word() {
    // Na in P -3, 0.03 Å from the origin, whose site symmetry is -3, as N2S
    // of COD 4100886 lies by its point. The -3 rotoinversions move it 0.03 Å
    // and generate the whole site symmetry, so the images within the
    // special-position distance give the point, though the inversion moves
    // the site 0.06 Å. It is read there with the file's word or without it,
    // and not reported as placed there by the file.
    let p3 = operations("x,y,z\n-y,x-y,z\n-x+y,-x,z\n-x,-y,-z\ny,-x+y,-z\nx-y,x,-z\n");
    let hexagonal = |text: String| {
        text.replace("_cell_length_b 6\n", "_cell_length_b 5\n")
            .replace("_cell_angle_gamma 90\n", "_cell_angle_gamma 120\n")
    };
    for (tag, value) in [
        ("_atom_site_site_symmetry_order", "6"),
        ("_atom_site_site_symmetry_multiplicity", "1"),
    ] {
        let read = read_text(&hexagonal(with_column(
            &p3,
            tag,
            &format!("Na1 Na 0.006 0 0 1 {value}\n"),
        )));
        assert_eq!(
            (read.atoms.len(), read.sites[0].position),
            (1, [0.0; 3]),
            "{tag}"
        );
        assert_eq!(kinds(&read), [], "{tag}");
    }
    let bare = read_text(&hexagonal(cif(&p3, "Na1 Na 0.006 0 0 1\n")));
    assert_eq!((bare.atoms.len(), bare.sites[0].position), (1, [0.0; 3]));
    assert_eq!(kinds(&bare), []);
}

#[test]
fn a_listed_site_symmetry_order_is_checked_against_the_orbit() {
    // Na far from the two-fold axis of P 2 with order 2, which gives one
    // atom: the orbit holds two, reported as the multiplicities a column of
    // orders gives are. Order 3, which no site of P 2 has, gives no
    // multiplicity and is reported as the order.
    let axis = operations("x,y,z\n-x,y,-z\n");
    let read = |order: &str| {
        read_text(&with_column(
            &axis,
            "_atom_site_site_symmetry_order",
            &format!("Na1 Na 0.1 0.2 0.3 1 {order}\n"),
        ))
    };
    let wrong = read("2");
    assert_eq!(wrong.atoms.len(), 2);
    assert_eq!(kinds(&wrong), [DiagnosticKind::MultiplicityMismatch]);
    assert!(
        wrong.diagnostics[0]
            .message
            .contains("Na1 (listed 1, orbit 2)"),
        "{}",
        wrong.diagnostics[0].message
    );
    let impossible = read("3");
    assert_eq!(impossible.atoms.len(), 2);
    assert_eq!(kinds(&impossible), [DiagnosticKind::MultiplicityMismatch]);
    assert!(
        impossible.diagnostics[0]
            .message
            .contains("Na1 (listed order 3, orbit 2)"),
        "{}",
        impossible.diagnostics[0].message
    );
    let right = read("1");
    assert!(right.diagnostics.is_empty(), "{:?}", right.diagnostics);
    // A column of orders under the multiplicity's older name, as SHELXL-97
    // writes, is checked the same way: Na1 at a general position and Na2
    // on the axis fit it, and Na3's order 3 fits no orbit.
    let column = read_text(&with_column(
        &axis,
        "_atom_site_symmetry_multiplicity",
        "Na1 Na 0.1 0.2 0.3 1 1\nNa2 Na 0 0.6 0 1 2\nNa3 Na 0.3 0.1 0.6 1 3\n",
    ));
    assert_eq!(kinds(&column), [DiagnosticKind::MultiplicityMismatch]);
    assert!(
        column.diagnostics[0]
            .message
            .starts_with("Na3 (listed order 3, orbit 2):"),
        "{}",
        column.diagnostics[0].message
    );
}

#[test]
fn a_site_whose_image_rounds_onto_the_site_tolerance_is_on_its_special_position() {
    // N3 of COD 7058429 on the mirror (x, 2x, z), listed at (-0.0984,
    // 0.8033): its image is 1e-4 away, which rounding puts inside the site
    // tolerance or outside it depending on how the image is computed. It is
    // one atom on the mirror, not two 0.001 Å apart.
    let text = "data_test\n_cell_length_a 10.3072\n_cell_length_b 10.3072\n_cell_length_c 45.528\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 120\nloop_\n_space_group_symop_operation_xyz\nx,y,z\n-x+y,y,z\nloop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nN3 N -0.0984 0.8033 0.23505\n";
    let read = read_text(text);
    assert_eq!(read.atoms.len(), 1);
    let [x, y, _] = read.sites[0].position;
    assert!((2.0 * x + 1.0 - y).abs() < 1e-12, "{x} {y}");
    assert_eq!(kinds(&read), []);
}

/// A 5 × 5 × 7 Å tetragonal cell with `symmetry` and the atom rows `atoms`,
/// as [`cif`] gives them.
fn tetragonal(symmetry: &str, atoms: &str) -> String {
    cif(symmetry, atoms).replace("_cell_length_b 6\n", "_cell_length_b 5\n")
}

#[test]
fn thirds_stay_on_a_special_position_that_ties_them_to_another_coordinate() {
    // Na1 on the mirror x + y = ½, listed at (0.1667, 0.33333): 0.33333 is
    // ⅓, and the mean of Na1 and its image, (0.166683, 0.333317), would
    // move it off again. The third stays, and x follows along the mirror.
    let mirror = operations("x,y,z\n-y+1/2,-x+1/2,z\n");
    let read = read_text(&tetragonal(&mirror, "Na1 Na 0.1667 0.33333 0.1 1\n"));
    let na1 = read.sites[0].position;
    assert_eq!((na1[1], na1[2]), (1.0 / 3.0, 0.1));
    assert!((na1[0] - 1.0 / 6.0).abs() < 1e-15, "{na1:?}");
    assert_eq!(read.atoms.len(), 1);
    // On the three-fold axis (x, x, x) of a cube, two thirds and a
    // coordinate listed less precisely, which they set to ⅓ too.
    let axis = operations("x,y,z\nz,x,y\ny,z,x\n");
    let cube = tetragonal(&axis, "Na1 Na 0.33333 0.33333 0.33337 1\n")
        .replace("_cell_length_c 7\n", "_cell_length_c 5\n");
    let na1 = read_text(&cube).sites[0].position;
    assert_eq!((na1[0], na1[1]), (1.0 / 3.0, 1.0 / 3.0));
    assert!((na1[2] - 1.0 / 3.0).abs() < 1e-15, "{na1:?}");
}

#[test]
fn sites_that_end_on_one_position_are_one_site() {
    // Fe1 on the mirror x = y; Cr1 listed 1.3e-4 from it, beyond the site
    // tolerance, but 9e-5 from it once on the mirror. They are one site, by
    // the rules for rows on one position, reported.
    let mirror = operations("x,y,z\ny,x,z\n");
    let read = |rows: &str| read_cif_str(&tetragonal(&mirror, rows), &CifOptions::default());
    let mixed = read("Fe1 Fe 0.2 0.2 0.1 0.6\nCr1 Cr 0.20013 0.20005 0.1 0.4\n").unwrap();
    assert_eq!(mixed.sites.len(), 1);
    assert_eq!(mixed.sites[0].position, [0.2, 0.2, 0.1]);
    let species: Vec<(&str, f64)> = mixed.sites[0]
        .occupants
        .iter()
        .map(|o| (o.label.as_str(), o.occupancy))
        .collect();
    assert_eq!(species, [("Fe1", 0.6), ("Cr1", 0.4)]);
    assert_eq!(kinds(&mixed), [DiagnosticKind::MergedSites]);
    assert!(
        mixed.diagnostics[0].message.starts_with("Cr1 on Fe1: "),
        "{}",
        mixed.diagnostics[0].message
    );
    // Halves of one species add up to a full atom.
    let halves = read("Na1 Na 0.2 0.2 0.1 0.5\nNa2 Na 0.20013 0.20005 0.1 0.5\n").unwrap();
    assert_eq!(halves.sites.len(), 1);
    assert_eq!(halves.sites[0].occupants[0].occupancy, 1.0);
    // Two full atoms of two species on one position fill it twice over: the
    // site is scaled to a full one, half of each.
    let full = read("Fe1 Fe 0.2 0.2 0.1 1\nCr1 Cr 0.20013 0.20005 0.1 1\n").unwrap();
    let species: Vec<(&str, f64)> = full.sites[0]
        .occupants
        .iter()
        .map(|o| (o.label.as_str(), o.occupancy))
        .collect();
    assert_eq!(species, [("Fe1", 0.5), ("Cr1", 0.5)]);
    assert_eq!(
        kinds(&full),
        [DiagnosticKind::MergedSites, DiagnosticKind::OverfullSite]
    );
    // Rows listed 1.00008e-4 apart, to more decimals than cifmi writes, are
    // 1e-4 apart, within the tolerance, once written: one site too.
    let p1 = "_symmetry_space_group_name_H-M 'P 1'\n";
    let rows = "Na1 Na 0.199999996 0.3 0.4 0.5\nNa2 Na 0.200100004 0.3 0.4 0.5\n";
    let written_close = read_text(&cif(p1, rows));
    assert_eq!(written_close.sites.len(), 1);
    assert_eq!(written_close.sites[0].occupants[0].occupancy, 1.0);
    assert_eq!(kinds(&written_close), [DiagnosticKind::MergedSites]);
}
