//! Space-group operations.

use crate::spacegroups::OPS;
use crate::Error;

/// A space-group operation x' = R x + t on fractional column vectors.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SymOp {
    /// The rotation R, by rows.
    pub rotation: [[i32; 3]; 3],
    /// The translation t, in fractional coordinates.
    pub translation: [f64; 3],
}

impl SymOp {
    /// The identity, `x,y,z`.
    pub const IDENTITY: SymOp = SymOp {
        rotation: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        translation: [0.0; 3],
    };

    /// Parse a CIF-style operation such as `"-x+1/2, y, -z"` or `"x-y,x,z+1/6"`.
    ///
    /// # Errors
    ///
    /// [`Error::Invalid`] when `text` is not three comma-separated
    /// components, each a sum of x, y and z with whole coefficients and of
    /// numbers or fractions, or when its rotation is not unimodular
    /// (determinant 1 or −1).
    pub fn parse(text: &str) -> Result<Self, Error> {
        let bad = |why: &str| Error::invalid(format!("symmetry operation {text:?}: {why}"));
        let parts: Vec<&str> = text.trim().trim_matches(['\'', '"']).split(',').collect();
        if parts.len() != 3 {
            return Err(bad("expected three comma-separated components"));
        }
        let mut op = SymOp {
            rotation: [[0; 3]; 3],
            translation: [0.0; 3],
        };
        for (row, part) in parts.iter().enumerate() {
            let expr: String = part.chars().filter(|c| !c.is_whitespace()).collect();
            let expr = expr.to_ascii_lowercase();
            if expr.is_empty() {
                return Err(bad("empty component"));
            }
            let bytes = expr.as_bytes();
            let mut i = 0;
            while i < bytes.len() {
                let mut sign = 1.0;
                if bytes[i] == b'+' || bytes[i] == b'-' {
                    if bytes[i] == b'-' {
                        sign = -1.0;
                    }
                    i += 1;
                }
                let start = i;
                while i < bytes.len()
                    && (bytes[i].is_ascii_digit() || bytes[i] == b'.' || bytes[i] == b'/')
                {
                    i += 1;
                }
                let number = &expr[start..i];
                let coefficient = if number.is_empty() {
                    None
                } else {
                    Some(parse_number(number).ok_or_else(|| bad("bad number"))?)
                };
                if i < bytes.len() && bytes[i] == b'*' {
                    i += 1;
                }
                if i < bytes.len() && matches!(bytes[i], b'x' | b'y' | b'z') {
                    let col = (bytes[i] - b'x') as usize;
                    let c = sign * coefficient.unwrap_or(1.0);
                    if c.fract() != 0.0 {
                        return Err(bad("non-integer rotation coefficient"));
                    }
                    let entry = &mut op.rotation[row][col];
                    *entry = (f64::from(i32::MIN)..=f64::from(i32::MAX))
                        .contains(&c)
                        .then(|| entry.checked_add(c as i32))
                        .flatten()
                        .ok_or_else(|| bad("rotation coefficient out of range"))?;
                    i += 1;
                    // A trailing constant written as "x/2" is not crystallographic.
                } else {
                    let c = coefficient.ok_or_else(|| bad("dangling sign"))?;
                    op.translation[row] += sign * c;
                }
            }
        }
        let det = determinant(&op.rotation);
        if det != 1 && det != -1 {
            return Err(bad("rotation part is not unimodular"));
        }
        Ok(op)
    }

    /// Image of a fractional position.
    pub fn apply(&self, x: [f64; 3]) -> [f64; 3] {
        let r = &self.rotation;
        let mut out = self.translation;
        for (i, o) in out.iter_mut().enumerate() {
            *o += r[i][0] as f64 * x[0] + r[i][1] as f64 * x[1] + r[i][2] as f64 * x[2];
        }
        out
    }

    /// Image of Miller indices under the reciprocal action h' = h R.
    #[inline]
    pub fn apply_hkl(&self, h: [i32; 3]) -> [i32; 3] {
        let r = &self.rotation;
        [
            h[0] * r[0][0] + h[1] * r[1][0] + h[2] * r[2][0],
            h[0] * r[0][1] + h[1] * r[1][1] + h[2] * r[2][1],
            h[0] * r[0][2] + h[1] * r[1][2] + h[2] * r[2][2],
        ]
    }
}

/// `a` after `b`: x ↦ a(b(x)); `None` where a rotation entry overflows.
/// Always inlined: `check_group` composes every pair of operations.
#[inline(always)]
pub(crate) fn compose(a: &SymOp, b: &SymOp) -> Option<SymOp> {
    let mut rotation = [[0; 3]; 3];
    for (i, row) in rotation.iter_mut().enumerate() {
        for (j, value) in row.iter_mut().enumerate() {
            *value = (0..3).try_fold(0i32, |sum, k| {
                sum.checked_add(a.rotation[i][k].checked_mul(b.rotation[k][j])?)
            })?;
        }
    }
    Some(SymOp {
        rotation,
        translation: a.apply(b.translation),
    })
}

/// Whether `a` and `b` are one operation of a space group: one rotation, and
/// translations within `tolerance` of each other on every axis, up to
/// lattice translations.
pub(crate) fn same_modulo_lattice(a: &SymOp, b: &SymOp, tolerance: f64) -> bool {
    a.rotation == b.rotation
        && (0..3).all(|i| {
            let d = a.translation[i] - b.translation[i];
            (d - d.round()).abs() <= tolerance
        })
}

/// Whether `a` and `b` are one map of positions: one rotation, and
/// translations less than `tolerance` apart on every axis. Unlike
/// [`same_modulo_lattice`], operations a lattice translation apart differ:
/// they take a point to different images.
pub(crate) fn same_map(a: &SymOp, b: &SymOp, tolerance: f64) -> bool {
    a.rotation == b.rotation
        && (0..3).all(|i| (a.translation[i] - b.translation[i]).abs() < tolerance)
}

/// The table of settings gives translations in whole numbers of 24ths:
/// every space-group setting translates by multiples of 1/24.
pub(crate) const TRANSLATION_DENOMINATOR: i32 = 24;

/// Operations of a generated table: indices into `OPS`, whose translations
/// are in 24ths (see [`TRANSLATION_DENOMINATOR`]).
pub(crate) fn table_operations(indices: &[u16]) -> Vec<SymOp> {
    indices
        .iter()
        .map(|&i| {
            let (r, t) = OPS[i as usize];
            SymOp {
                rotation: [
                    [r[0] as i32, r[1] as i32, r[2] as i32],
                    [r[3] as i32, r[4] as i32, r[5] as i32],
                    [r[6] as i32, r[7] as i32, r[8] as i32],
                ],
                translation: t.map(|v| f64::from(v) / f64::from(TRANSLATION_DENOMINATOR)),
            }
        })
        .collect()
}

/// A number or fraction, where finite.
fn parse_number(text: &str) -> Option<f64> {
    let value = match text.split_once('/') {
        Some((n, d)) => {
            let (n, d): (f64, f64) = (n.parse().ok()?, d.parse().ok()?);
            (d != 0.0).then_some(n / d)?
        }
        None => text.parse().ok()?,
    };
    value.is_finite().then_some(value)
}

/// The determinant, in a type wide enough for any entries.
fn determinant(r: &[[i32; 3]; 3]) -> i128 {
    let r = r.map(|row| row.map(i128::from));
    r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1])
        - r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0])
        + r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_operations() {
        let op = SymOp::parse("-x+1/2, y, -z").unwrap();
        assert_eq!(op.rotation, [[-1, 0, 0], [0, 1, 0], [0, 0, -1]]);
        assert_eq!(op.translation, [0.5, 0.0, 0.0]);
        let op = SymOp::parse("x-y,x,z+1/6").unwrap();
        assert_eq!(op.rotation, [[1, -1, 0], [1, 0, 0], [0, 0, 1]]);
        assert!((op.translation[2] - 1.0 / 6.0).abs() < 1e-15);
        let op = SymOp::parse("'1/2+X,0.5-Y,Z'").unwrap();
        assert_eq!(op.rotation, [[1, 0, 0], [0, -1, 0], [0, 0, 1]]);
        assert_eq!(op.translation, [0.5, 0.5, 0.0]);
        assert!(SymOp::parse("x,y").is_err());
        assert!(SymOp::parse("x,x,z").is_err());
    }

    #[test]
    fn coefficients_out_of_range_are_errors() {
        assert!(SymOp::parse("2147483647x+x,y,z").is_err());
        assert!(SymOp::parse("99999999999x,y,z").is_err());
        assert!(SymOp::parse(&format!("x+{},y,z", "9".repeat(400))).is_err());
        // 3 × -1431655765 is 1 in 32-bit arithmetic that wraps around.
        assert!(SymOp::parse("3x,-1431655765y,z").is_err());
        // The 32-bit range reaches one further below zero than above it.
        assert!(SymOp::parse("x-2147483648y,y,z").is_ok());
        assert!(SymOp::parse("x+2147483648y,y,z").is_err());
    }

    #[test]
    fn hkl_action_preserves_structure_factor_magnitude() {
        // h' = h R: for the 4-fold x,y,z -> -y,x,z the (1,2,0) maps to (2,-1,0).
        let op = SymOp::parse("-y,x,z").unwrap();
        assert_eq!(op.apply_hkl([1, 2, 0]), [2, -1, 0]);
    }
}
