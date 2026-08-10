//! Shared simulation utilities

use rand::Rng;

/// Number of decimal digits needed to write `n`, used to zero-pad the index in
/// generated file names so they sort in numeric order (`family_007`, not `family_7`).
pub(crate) fn digit_width(n: usize) -> usize {
    if n == 0 {
        1
    } else {
        ((n as f64).log10().floor() as usize) + 1
    }
}

/// Draws an exponential waiting time for the next event.
/// If rates are zero, it is possible that total_rate is zero, in which case we return infinity
/// to indicate no more events will occur.
/// We will therefore only get speciations, and this edge case must be handled
/// elsewhere throughout the code.
#[inline]
pub(crate) fn draw_waiting_time<R: Rng>(total_rate: f64, rng: &mut R) -> f64 {
    if total_rate > 0.0 {
        let u: f64 = rng.gen::<f64>().max(f64::EPSILON);
        -u.ln() / total_rate
    } else {
        f64::INFINITY
    }
}

#[cfg(test)]
mod tests {
    use super::digit_width;

    #[test]
    fn digit_width_counts_decimal_digits() {
        assert_eq!(digit_width(0), 1);
        assert_eq!(digit_width(9), 1);
        assert_eq!(digit_width(10), 2);
        assert_eq!(digit_width(99), 2);
        assert_eq!(digit_width(100), 3);
        assert_eq!(digit_width(1000), 4);
    }
}
