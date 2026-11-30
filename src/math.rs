//! Small integer helpers (no floating point).

/// Saturating conversion `i64 -> i32`.
#[inline]
pub(crate) fn sat_i32(v: i64) -> i32 {
    if v > i32::MAX as i64 {
        i32::MAX
    } else if v < i32::MIN as i64 {
        i32::MIN
    } else {
        v as i32
    }
}

/// Exact `floor(sqrt(n))` for a `u64` (bitwise method, no division).
pub(crate) fn isqrt_u64(n: u64) -> u32 {
    let mut op = n;
    let mut res: u64 = 0;
    let mut one: u64 = 1 << 62;
    while one > op {
        one >>= 2;
    }
    while one != 0 {
        if op >= res + one {
            op -= res + one;
            res = (res >> 1) + one;
        } else {
            res >>= 1;
        }
        one >>= 2;
    }
    res as u32
}

/// Exact `floor(sqrt(n))` for a `u128`.
pub(crate) fn isqrt_u128(n: u128) -> u64 {
    let mut op = n;
    let mut res: u128 = 0;
    let mut one: u128 = 1 << 126;
    while one > op {
        one >>= 2;
    }
    while one != 0 {
        if op >= res + one {
            op -= res + one;
            res = (res >> 1) + one;
        } else {
            res >>= 1;
        }
        one >>= 2;
    }
    res as u64
}

/// Right shift with round-half-up. `shift == 0` returns `v` unchanged.
#[inline]
pub(crate) fn rshift_round(v: i64, shift: u32) -> i64 {
    if shift == 0 {
        v
    } else {
        (v + (1i64 << (shift - 1))) >> shift
    }
}
