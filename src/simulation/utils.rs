// Shared simulation utilities

use rand::Rng;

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

/// Draws one item from `items` with probability proportional to `weight(item)`.
///
/// This is the single weighted-choice primitive used by the simulators; every
/// cumulative-sum draw (species selection, gene-copy selection, assortative
/// transfer recipients) goes through it so the conventions below hold
/// everywhere.
///
/// `total` must be the sum of `weight` over `items`. Callers normally have it
/// cached (per-interval rate sums, incrementally maintained totals), which is
/// why it is passed in rather than recomputed here.
///
/// # Returns
///
/// `Some((item, residual))` where `residual` is the leftover threshold *inside*
/// the chosen item's weight band, i.e. `0.0 <= residual < weight(item)`. Callers
/// that treat an item as a bucket of equally weighted sub-elements can reuse it
/// via [`weighted_offset`] instead of drawing a second random number. Callers
/// that only need the item ignore it.
///
/// `None` is returned only when no item has strictly positive weight (including
/// `total <= 0.0` or a non-finite `total`).
///
/// # Fallback
///
/// Floating-point error means the accumulated bands can fall a hair short of
/// `total`, leaving the threshold past the end of the last band. The single
/// documented fallback is **the last item with strictly positive weight** —
/// never an item of weight zero, which must never be selected.
pub(crate) fn sample_weighted<I, T, W, R>(
    items: I,
    mut weight: W,
    total: f64,
    rng: &mut R,
) -> Option<(T, f64)>
where
    I: IntoIterator<Item = T>,
    W: FnMut(&T) -> f64,
    R: Rng,
{
    // NaN and non-positive totals both mean "nothing to draw from".
    if total.is_nan() || total <= 0.0 {
        return None;
    }

    let mut threshold = rng.gen::<f64>() * total;
    let mut last_eligible: Option<(T, f64)> = None;

    for item in items {
        let w = weight(&item);
        if w.is_nan() || w <= 0.0 {
            continue;
        }
        if threshold < w {
            return Some((item, threshold));
        }
        threshold -= w;
        // Keep a residual strictly inside this band in case we fall off the end.
        last_eligible = Some((item, w.next_down()));
    }

    last_eligible
}

/// Turns the residual returned by [`sample_weighted`] into an index into a
/// bucket of `len` equally weighted sub-elements, each of weight `unit_weight`.
///
/// The clamp is load-bearing, not defensive: `residual < unit_weight * len` does
/// not imply `floor(residual / unit_weight) < len` in floating point (e.g.
/// `unit_weight = 1e-6`, `len = 3`, `residual = 2.9999999999999997e-6` divides
/// to exactly `3.0`), and the residual carries accumulated cancellation error
/// from the bands that were subtracted before it.
///
/// `len` must be non-zero; callers skip empty buckets, which can never be
/// selected anyway because their weight is zero.
#[inline]
pub(crate) fn weighted_offset(residual: f64, unit_weight: f64, len: usize) -> usize {
    debug_assert!(len > 0, "weighted_offset called on an empty bucket");
    // `as usize` saturates: negatives and NaN become 0, huge values become
    // usize::MAX, so the `min` below always yields an in-bounds index.
    ((residual / unit_weight).floor() as usize).min(len - 1)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::rngs::StdRng;
    use rand::SeedableRng;

    /// The exact `(unit_weight, len, residual)` combination found by brute force
    /// that used to index one past the end of the bucket.
    #[test]
    fn weighted_offset_clamps_the_known_overflow_case() {
        let rate = 1e-6_f64;
        let len = 3_usize;
        let residual = 2.9999999999999997e-6_f64;

        // The unclamped computation really does produce `len`.
        assert_eq!((residual / rate).floor(), 3.0);
        assert!(residual < rate * len as f64);

        assert_eq!(weighted_offset(residual, rate, len), 2);
    }

    #[test]
    fn weighted_offset_is_exact_inside_the_bucket() {
        assert_eq!(weighted_offset(0.0, 2.0, 4), 0);
        assert_eq!(weighted_offset(1.9, 2.0, 4), 0);
        assert_eq!(weighted_offset(2.0, 2.0, 4), 1);
        assert_eq!(weighted_offset(5.5, 2.0, 4), 2);
        assert_eq!(weighted_offset(7.99, 2.0, 4), 3);
    }

    #[test]
    fn weighted_offset_clamps_degenerate_inputs() {
        assert_eq!(weighted_offset(f64::NAN, 1.0, 3), 0);
        assert_eq!(weighted_offset(-1.0, 1.0, 3), 0);
        assert_eq!(weighted_offset(f64::INFINITY, 1.0, 3), 2);
        assert_eq!(weighted_offset(0.0, 0.0, 3), 0);
    }

    #[test]
    fn sample_weighted_never_returns_a_zero_weight_item() {
        let items = [0usize, 1, 2, 3];
        let weights = [0.0, 1.0, 0.0, 0.0];
        let mut rng = StdRng::seed_from_u64(7);
        for _ in 0..1000 {
            let (&item, residual) =
                sample_weighted(items.iter(), |&&i| weights[i], 1.0, &mut rng).unwrap();
            assert_eq!(item, 1);
            assert!((0.0..1.0).contains(&residual));
        }
    }

    #[test]
    fn sample_weighted_falls_back_to_the_last_positive_weight_item() {
        // `total` is deliberately larger than the true sum, so every draw with
        // `threshold >= 3.0` falls off the end of the bands.
        let items = [1.0f64, 2.0, 0.0];
        let mut rng = StdRng::seed_from_u64(11);
        let mut fallbacks = 0;
        for _ in 0..1000 {
            let (&w, residual) = sample_weighted(items.iter(), |&&w| w, 6.0, &mut rng).unwrap();
            assert_ne!(w, 0.0, "a zero-weight item must never be selected");
            assert!(residual >= 0.0 && residual < w);
            if w == 2.0 {
                fallbacks += 1;
            }
        }
        // Half the draws land past the end and must all resolve to the 2.0 item.
        assert!(
            fallbacks > 400,
            "expected many fallback draws, got {fallbacks}"
        );
    }

    #[test]
    fn sample_weighted_returns_none_without_positive_weights() {
        let mut rng = StdRng::seed_from_u64(3);
        let empty: [f64; 0] = [];
        assert!(sample_weighted(empty.iter(), |&&w| w, 0.0, &mut rng).is_none());
        assert!(sample_weighted([0.0f64, 0.0].iter(), |&&w| w, 1.0, &mut rng).is_none());
        assert!(sample_weighted([1.0f64].iter(), |&&w| w, -1.0, &mut rng).is_none());
        assert!(sample_weighted([1.0f64].iter(), |&&w| w, f64::NAN, &mut rng).is_none());
    }

    #[test]
    fn sample_weighted_respects_the_weights() {
        let weights = [1.0f64, 3.0, 6.0];
        let total: f64 = weights.iter().sum();
        let mut rng = StdRng::seed_from_u64(2024);
        let mut counts = [0usize; 3];
        let n = 100_000;
        for _ in 0..n {
            let (idx, _) = sample_weighted(0..3usize, |&i| weights[i], total, &mut rng).unwrap();
            counts[idx] += 1;
        }
        for i in 0..3 {
            let p = weights[i] / total;
            let se = (p * (1.0 - p) / n as f64).sqrt();
            let observed = counts[i] as f64 / n as f64;
            assert!(
                (observed - p).abs() < 4.0 * se,
                "bucket {i}: observed {observed:.4}, expected {p:.4} (4 SE = {:.4})",
                4.0 * se
            );
        }
    }
}
