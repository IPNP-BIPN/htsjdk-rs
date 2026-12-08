//! `jmath::math::round` against the contract in decision 0053: the closest `long`, ties toward
//! positive infinity, NaN to 0, saturating at both ends.

use jmath::math::round;

/// The same contract computed a different way: the integer part and the fraction come from the
/// bit pattern, and the tie test is an exact integer comparison of the fraction against one half.
fn reference(x: f64) -> i64 {
    if x.is_nan() {
        return 0;
    }
    if x.is_infinite() {
        return if x > 0.0 { i64::MAX } else { i64::MIN };
    }
    let bits = x.to_bits();
    let negative = bits >> 63 == 1;
    let exponent = ((bits >> 52) & 0x7ff) as i32;
    if exponent == 0 {
        return 0; // zero or subnormal, far below one half
    }
    let mantissa = ((bits & ((1u64 << 52) - 1)) | (1u64 << 52)) as i128;
    // |x| = mantissa * 2^shift
    let shift = exponent - 1075;
    if shift > 20 {
        // |x| >= 2^73, far past either end of the long range.
        return if negative { i64::MIN } else { i64::MAX };
    }
    if shift <= -64 {
        return 0; // |x| < 2^-11: a non-zero fraction well below one half either side of zero
    }
    let magnitude_floor_and_fraction = if shift >= 0 {
        (mantissa << shift, 0i128, 1i128)
    } else {
        let denominator = 1i128 << -shift;
        (
            mantissa >> -shift,
            mantissa & (denominator - 1),
            denominator,
        )
    };
    let (whole, fraction, denominator) = magnitude_floor_and_fraction;
    // Signed floor and the fraction above it, as fraction / denominator in [0, 1).
    let (floor, fraction) = if !negative || fraction == 0 {
        (if negative { -whole } else { whole }, fraction)
    } else {
        (-whole - 1, denominator - fraction)
    };
    let nearest = if 2 * fraction >= denominator {
        floor + 1
    } else {
        floor
    };
    nearest.clamp(i64::MIN as i128, i64::MAX as i128) as i64
}

#[test]
fn witnesses() {
    let two_to_63 = 9_223_372_036_854_775_808.0_f64;
    let below_two_to_63 = f64::from_bits(two_to_63.to_bits() - 1);
    let cases: [(f64, i64); 20] = [
        (0.49999999999999994, 0),
        (0.5, 1),
        (-0.5, 0),
        (-0.49999999999999994, 0),
        (-1.5, -1),
        (-2.5, -2),
        (2.5, 3),
        (-0.0, 0),
        (f64::NAN, 0),
        (f64::INFINITY, i64::MAX),
        (f64::NEG_INFINITY, i64::MIN),
        (1e300, i64::MAX),
        (-1e300, i64::MIN),
        (4503599627370497.0, 4503599627370497),
        (-4503599627370497.0, -4503599627370497),
        (9007199254740992.0, 9007199254740992),
        (below_two_to_63, 9223372036854774784),
        (two_to_63, i64::MAX),
        (-two_to_63, i64::MIN),
        (4503599627370495.5, 4503599627370496),
    ];
    for (x, expected) in cases {
        assert_eq!(round(x), expected, "round({x:e})");
        assert_eq!(reference(x), expected, "reference({x:e})");
    }
}

#[test]
fn random_bit_patterns_match_an_exact_computation() {
    // splitmix64, so the test needs no dependency and is reproducible.
    let mut state = 0x0123_4567_89ab_cdefu64;
    let mut next = || {
        state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    };
    for i in 0..2_000_000u32 {
        let raw = next();
        // Half the draws are any bit pattern; the other half have exponents near 2^0..2^64, where
        // the fraction, the ties and the saturation are.
        let bits = if i % 2 == 0 {
            raw
        } else {
            (raw & 0x800f_ffff_ffff_ffff) | ((1013 + (raw >> 52) % 76) << 52)
        };
        let x = f64::from_bits(bits);
        assert_eq!(round(x), reference(x), "x = {x:e} ({bits:#018x})");
        // The halfway point above the floor, exercised on purpose.
        let tie = x.floor() + 0.5;
        if tie.is_finite() {
            assert_eq!(round(tie), reference(tie), "tie = {tie:e}");
        }
    }
}
