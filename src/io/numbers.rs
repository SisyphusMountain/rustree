//! Decimal formatting shared by tree and table writers.

use std::io::Write;

const THREE_DIGIT_TABLE: [[u8; 3]; 1000] = build_three_digit_table();

const fn build_three_digit_table() -> [[u8; 3]; 1000] {
    let mut table = [[b'0'; 3]; 1000];
    let mut i = 0usize;
    while i < 1000 {
        table[i][0] = b'0' + ((i / 100) % 10) as u8;
        table[i][1] = b'0' + ((i / 10) % 10) as u8;
        table[i][2] = b'0' + (i % 10) as u8;
        i += 1;
    }
    table
}

/// Append a separator and a length with exactly six fractional digits.
/// Use one fixed-size write for the common single-digit integer part.
#[inline]
pub(crate) fn fixed6(out: &mut Vec<u8>, separator: u8, length: f64) -> std::io::Result<()> {
    let scaled = length * 1_000_000.0;
    if (0.0..10_000_000.0).contains(&scaled) {
        let base = scaled as u32;
        let fraction = scaled - base as f64;
        let rounded = base + u32::from(fraction > 0.5);
        // Delegate ties and near ties to the standard formatter. Half an
        // ulp of the scaled value is below 1e-9 throughout this interval.
        if (fraction - 0.5).abs() > 1e-9 && rounded < 10_000_000 {
            let digit = (rounded / 1_000_000) as u8;
            let [a, b, c] = THREE_DIGIT_TABLE[(rounded / 1000 % 1000) as usize];
            let [d, e, f] = THREE_DIGIT_TABLE[(rounded % 1000) as usize];
            out.extend_from_slice(&[separator, b'0' + digit, b'.', a, b, c, d, e, f]);
            return Ok(());
        }
    } else if (10_000_000.0..9_007_199_254_740_992.0).contains(&scaled) {
        let base = scaled as u64;
        let fraction = scaled - base as f64;
        if (fraction - 0.5).abs() > 1e-9 {
            let rounded = base + u64::from(fraction > 0.5);
            out.push(separator);
            out.extend_from_slice(itoa::Buffer::new().format(rounded / 1_000_000).as_bytes());
            let [a, b, c] = THREE_DIGIT_TABLE[(rounded / 1000 % 1000) as usize];
            let [d, e, f] = THREE_DIGIT_TABLE[(rounded % 1000) as usize];
            out.extend_from_slice(&[b'.', a, b, c, d, e, f]);
            return Ok(());
        }
    }
    out.push(separator);
    write!(out, "{length:.6}")?;
    Ok(())
}

/// Preserve the exact decimal spelling of Rust's Display, including its
/// rounding of halfway cases. On [1e-4, 2^16), a shortest decimal has at
/// most 20 fractional digits. If any low 12 bits are set, the reduced
/// binary denominator is at least 2^26, so the value cannot be an integer
/// or halfway between two such decimals (denominator at most 2^21).
#[inline]
pub(crate) fn shortest(buffer: &mut zmij::Buffer, length: f64) -> Option<&str> {
    if (1e-4..65536.0).contains(&length) && length.to_bits() & 0xfff != 0 {
        let printed = buffer.format_finite(length);
        if !printed.contains('e') {
            return Some(printed);
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn fast_numbers_agree_with_display_at_boundaries_and_near_half_steps() {
        let mut rng = StdRng::seed_from_u64(904);
        let mut bytes = Vec::new();
        let mut check = |x: f64| {
            bytes.clear();
            fixed6(&mut bytes, b',', x).unwrap();
            assert_eq!(bytes, format!(",{x:.6}").as_bytes(), "{x:?}");
            if let Some(s) = shortest(&mut zmij::Buffer::new(), x) {
                assert_eq!(s, x.to_string(), "{x:?}");
            }
        };
        for value in [
            0.0,
            -0.5,
            0.0000005,
            0.0000015,
            1e-4,
            9.9999995,
            10.0,
            65536.0,
            9_007_199_254.740992,
            1e20,
            f64::INFINITY,
            f64::NAN,
        ] {
            check(value);
        }
        for _ in 0..2000 {
            let x = (rng.gen_range(0..100_000_000) as f64 + 0.5) / 1e6;
            check(f64::from_bits(x.to_bits() - 1));
            check(x);
            check(f64::from_bits(x.to_bits() + 1));
            check(rng.gen_range(0.0..65536.0));
        }
    }
}
