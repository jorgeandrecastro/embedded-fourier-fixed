use embedded_fourier_fixed::*;
use std::f64::consts::PI;

fn q(x: f64) -> Fixed {
    Fixed::from_raw((x * 65536.0).round() as i32)
}
fn f(x: Fixed) -> f64 {
    x.to_raw() as f64 / 65536.0
}

/// Reference O(N²) DFT in f64.
fn dft(x: &[f64]) -> Vec<(f64, f64)> {
    let n = x.len();
    (0..n)
        .map(|k| {
            let (mut re, mut im) = (0.0, 0.0);
            for (i, &v) in x.iter().enumerate() {
                let a = -2.0 * PI * (k * i) as f64 / n as f64;
                re += v * a.cos();
                im += v * a.sin();
            }
            (re, im)
        })
        .collect()
}

/// Deterministic pseudo-random signal in [-0.5, 0.5].
fn signal(n: usize) -> Vec<f64> {
    let mut s: u32 = 0x1234_5678;
    (0..n)
        .map(|_| {
            s = s.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            ((s >> 8) as f64 / (1u32 << 24) as f64) - 0.5
        })
        .collect()
}

fn check_against_dft(n: usize, tol: f64) {
    let x = signal(n);
    let xs: Vec<Fixed> = x.iter().map(|&v| q(v)).collect();
    let xr: Vec<f64> = xs.iter().map(|&v| f(v)).collect(); // use the quantized input as reference
    let mut out = vec![Complex::ZERO; n];
    fft_real(&xs, &mut out, Scaling::PerStage).unwrap();
    let r = dft(&xr);
    let mut worst: f64 = 0.0;
    for k in 0..n {
        let e_re = (f(out[k].re) - r[k].0 / n as f64).abs();
        let e_im = (f(out[k].im) - r[k].1 / n as f64).abs();
        worst = worst.max(e_re).max(e_im);
    }
    assert!(worst < tol, "N={n}: worst error {worst} >= {tol}");
}

#[test]
fn matches_reference_dft() {
    check_against_dft(2, 1e-4);
    check_against_dft(8, 1e-4);
    check_against_dft(64, 1e-4);
    check_against_dft(256, 2e-4);
    check_against_dft(1024, 3e-4);
}

#[test]
fn matches_reference_dft_large() {
    check_against_dft(4096, 5e-4);
}

#[test]
fn impulse_gives_flat_spectrum() {
    let mut buf = vec![Complex::ZERO; 16];
    buf[0] = Complex::from_real(q(1.0));
    fft(&mut buf, Scaling::None).unwrap();
    for c in &buf {
        assert!((f(c.re) - 1.0).abs() < 1e-4 && f(c.im).abs() < 1e-4);
    }
}

#[test]
fn shifted_impulse_has_unit_magnitude() {
    let mut buf = vec![Complex::ZERO; 32];
    buf[3] = Complex::from_real(q(0.5));
    fft(&mut buf, Scaling::None).unwrap();
    for c in &buf {
        assert!((f(c.magnitude()) - 0.5).abs() < 1e-3);
    }
}

#[test]
fn dc_signal() {
    let mut buf = vec![Complex::from_real(q(0.25)); 64];
    fft(&mut buf, Scaling::None).unwrap();
    assert!((f(buf[0].re) - 16.0).abs() < 1e-2);
    for c in &buf[1..] {
        assert!(f(c.magnitude()) < 1e-2);
    }
}

#[test]
fn sine_on_bin_none_and_perstage() {
    let n = 128;
    let k = 9;
    let amp = 0.4;
    let xs: Vec<Fixed> = (0..n)
        .map(|i| q(amp * (2.0 * PI * k as f64 * i as f64 / n as f64).sin()))
        .collect();

    let mut a = vec![Complex::ZERO; n];
    fft_real(&xs, &mut a, Scaling::None).unwrap();
    let expect = amp * n as f64 / 2.0;
    assert!(
        (f(a[k].magnitude()) - expect).abs() < 0.01,
        "{}",
        f(a[k].magnitude())
    );
    assert!((f(a[n - k].magnitude()) - expect).abs() < 0.01); // mirror

    let mut b = vec![Complex::ZERO; n];
    fft_real(&xs, &mut b, Scaling::PerStage).unwrap();
    assert!((f(b[k].magnitude()) - amp / 2.0).abs() < 1e-3);
    assert_eq!(peak_bin(&b), Some(k));
}

#[test]
fn roundtrip_both_orders() {
    let n = 256;
    let x = signal(n);
    let orig: Vec<Complex> = x.iter().map(|&v| Complex::from_real(q(v))).collect();
    let max_err = |a: &[Complex]| -> f64 {
        orig.iter()
            .zip(a.iter())
            .map(|(o, r)| (f(o.re) - f(r.re)).abs().max(f(r.im).abs()))
            .fold(0.0, f64::max)
    };

    // Preferred order: nearly exact (a few LSB).
    let mut b = orig.clone();
    fft(&mut b, Scaling::None).unwrap();
    ifft(&mut b, Scaling::PerStage).unwrap();
    assert!(
        max_err(&b) < 8.0 / 65536.0,
        "None->PerStage err {}",
        max_err(&b)
    );

    // Other order: error ~ N/2 LSB (documented), must stay below N LSB.
    let mut a = orig.clone();
    fft(&mut a, Scaling::PerStage).unwrap();
    ifft(&mut a, Scaling::None).unwrap();
    assert!(
        max_err(&a) < n as f64 / 65536.0,
        "PerStage->None err {}",
        max_err(&a)
    );
}

#[test]
fn invalid_lengths_are_rejected() {
    for n in [0usize, 3, 6, 100] {
        let mut buf = vec![Complex::ZERO; n];
        assert_eq!(
            fft(&mut buf, Scaling::None),
            Err(FourierError::InvalidLength)
        );
        assert_eq!(
            ifft(&mut buf, Scaling::None),
            Err(FourierError::InvalidLength)
        );
    }
    let x = vec![Fixed::ZERO; 8];
    let mut out = vec![Complex::ZERO; 16];
    assert_eq!(
        fft_real(&x, &mut out, Scaling::None),
        Err(FourierError::LengthMismatch)
    );
}

#[test]
fn length_one_is_identity() {
    let mut buf = [Complex::new(q(0.3), q(-0.2))];
    fft(&mut buf, Scaling::PerStage).unwrap();
    assert_eq!(buf[0], Complex::new(q(0.3), q(-0.2)));
}

#[test]
fn saturation_does_not_panic() {
    // Full-scale input without scaling must saturate, not overflow/panic.
    let mut buf = vec![Complex::from_real(Fixed::MAX); 1024];
    fft(&mut buf, Scaling::None).unwrap();
    let mut buf = vec![Complex::new(Fixed::MIN, Fixed::MIN); 1024];
    fft(&mut buf, Scaling::None).unwrap();
    ifft(&mut buf, Scaling::PerStage).unwrap();
}

#[test]
fn complex_ops() {
    let a = Complex::new(q(1.5), q(-2.0));
    let b = Complex::new(q(0.5), q(0.25));
    let p = a * b; // (1.5-2i)(0.5+0.25i) = 0.75+0.375i-i+0.5 = 1.25 - 0.625i
    assert!((f(p.re) - 1.25).abs() < 1e-4 && (f(p.im) + 0.625).abs() < 1e-4);
    assert_eq!(a.conj().im, q(2.0));
    assert!((f(Complex::new(q(3.0), q(4.0)).magnitude()) - 5.0).abs() < 1e-4);
    assert!((f(Complex::new(q(3.0), q(4.0)).norm_sqr()) - 25.0).abs() < 1e-3);
    // extreme magnitude doesn't overflow
    let m = Complex::new(Fixed::MIN, Fixed::MIN).magnitude();
    assert_eq!(m, Fixed::MAX);
}
