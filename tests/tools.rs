use embedded_fourier_fixed::*;
use std::f64::consts::PI;

fn q(x: f64) -> Fixed {
    Fixed::from_raw((x * 65536.0).round() as i32)
}
fn f(x: Fixed) -> f64 {
    x.to_raw() as f64 / 65536.0
}
fn tone(n: usize, fs: f64, hz: f64, amp: f64) -> Vec<Fixed> {
    (0..n)
        .map(|i| q(amp * (2.0 * PI * hz * i as f64 / fs).sin()))
        .collect()
}

// ---------------- windows ----------------

#[test]
fn window_coefficients_match_f64() {
    for &n in &[64usize, 100, 256] {
        for i in 0..n {
            let x = 2.0 * PI * i as f64 / n as f64;
            let cases = [
                (Window::Rectangular, 1.0),
                (Window::Hann, 0.5 - 0.5 * x.cos()),
                (Window::Hamming, 0.54 - 0.46 * x.cos()),
                (
                    Window::Blackman,
                    0.42 - 0.5 * x.cos() + 0.08 * (2.0 * x).cos(),
                ),
            ];
            for (w, expect) in cases {
                let got = f(w.coefficient(i, n));
                assert!(
                    (got - expect).abs() < 2e-4,
                    "{w:?} n={n} i={i}: {got} vs {expect}"
                );
            }
        }
    }
}

#[test]
fn window_edge_cases() {
    assert_eq!(Window::Hann.coefficient(0, 0), Fixed::ZERO);
    assert_eq!(Window::Hann.coefficient(5, 5), Fixed::ZERO);
    assert_eq!(Window::Hann.coefficient(0, 1), Fixed::ZERO); // periodic Hann, n=0
    let mut x = [q(1.0); 8];
    Window::Hann.apply(&mut x);
    assert_eq!(x[0], Fixed::ZERO);
    assert!((f(x[4]) - 1.0).abs() < 1e-4);
}

// ---------------- spectrum ----------------

#[test]
fn magnitudes_and_power() {
    let spec = [Complex::new(q(3.0), q(4.0)), Complex::new(q(0.0), q(-2.0))];
    let mut m = [Fixed::ZERO; 4];
    assert_eq!(magnitudes(&spec, &mut m), 2);
    assert!((f(m[0]) - 5.0).abs() < 1e-4 && (f(m[1]) - 2.0).abs() < 1e-4);
    let mut p = [Fixed::ZERO; 1];
    assert_eq!(power_spectrum(&spec, &mut p), 1);
    assert!((f(p[0]) - 25.0).abs() < 1e-3);
}

#[test]
fn peak_bin_edge_cases() {
    assert_eq!(peak_bin(&[]), None);
    assert_eq!(peak_bin(&[Complex::ZERO; 1]), None);
    assert_eq!(peak_bin(&[Complex::ZERO; 16]), None); // silence
                                                      // DC alone is ignored
    let mut s = [Complex::ZERO; 16];
    s[0] = Complex::from_real(q(100.0));
    assert_eq!(peak_bin(&s), None);
}

#[test]
fn bin_frequency() {
    assert_eq!(bin_frequency_hz(10, 8000, 1024), 78);
    assert_eq!(bin_frequency_hz(512, 8000, 1024), 4000);
    assert_eq!(bin_frequency_hz(1, 8000, 0), 0);
}

#[test]
fn peak_frequency_subbin_with_hann() {
    let (n, fs) = (1024usize, 8192.0);
    // 1000.4 Hz = bin 125.05 .. use an off-bin tone: 1003.7 Hz = bin 125.46
    for &hz in &[1003.7f64, 1000.0, 2500.3, 123.4] {
        let mut x = tone(n, fs, hz, 0.8);
        Window::Hann.apply(&mut x);
        let mut s = vec![Complex::ZERO; n];
        fft_real(&x, &mut s, Scaling::PerStage).unwrap();
        let est = peak_frequency_hz(&s, fs as u32).unwrap() as f64;
        let bin_hz = fs / n as f64; // 8 Hz
        assert!((est - hz).abs() < 0.2 * bin_hz, "tone {hz}: est {est}");
    }
}

#[test]
fn two_tones_resolved() {
    let (n, fs) = (512usize, 8000.0);
    let a = tone(n, fs, 1000.0, 0.3);
    let b = tone(n, fs, 2500.0, 0.2);
    let mut x: Vec<Fixed> = a.iter().zip(&b).map(|(&p, &q)| p + q).collect();
    Window::Hamming.apply(&mut x);
    let mut s = vec![Complex::ZERO; n];
    fft_real(&x, &mut s, Scaling::PerStage).unwrap();
    let mut m = vec![Fixed::ZERO; n];
    magnitudes(&s, &mut m);
    let k1 = (1000.0 * n as f64 / fs).round() as usize; // 64
    let k2 = (2500.0 * n as f64 / fs).round() as usize; // 160
    assert!(f(m[k1]) > f(m[k2])); // 0.3 > 0.2
    assert!(f(m[k2]) > 10.0 * f(m[100])); // clearly above the floor
}

#[test]
fn remove_dc_works() {
    let mut x = vec![q(0.5), q(0.7), q(0.9), q(0.7)];
    remove_dc(&mut x);
    let sum: i64 = x.iter().map(|v| v.to_raw() as i64).sum();
    assert!(sum.abs() <= 4);
    remove_dc(&mut []); // no panic
}

// ---------------- goertzel ----------------

#[test]
fn goertzel_amplitude_on_bin() {
    let (n, fs) = (256usize, 8000.0);
    let hz = 1000.0; // bin 32 exactly
    let x = tone(n, fs, hz, 0.6);
    let mut g = Goertzel::new(8000, 1000).unwrap();
    let a = g.process(&x);
    assert!((f(a) - 0.6).abs() < 2e-3, "amp {}", f(a));
    assert_eq!(g.len(), n as u32);

    // same via explicit bin
    let mut g2 = Goertzel::with_bin(32, 256).unwrap();
    assert!((f(g2.process(&x)) - 0.6).abs() < 2e-3);
}

#[test]
fn goertzel_rejects_other_frequencies() {
    let x = tone(256, 8000.0, 1000.0, 0.6);
    let mut g = Goertzel::with_bin(80, 256).unwrap(); // 2500 Hz
    assert!(f(g.process(&x)) < 0.01);
}

#[test]
fn goertzel_matches_fft_bin() {
    let n = 256;
    let x = tone(n, 8000.0, 1500.0, 0.5); // bin 48
    let mut s = vec![Complex::ZERO; n];
    fft_real(&x, &mut s, Scaling::None).unwrap();
    let mut g = Goertzel::with_bin(48, 256).unwrap();
    g.process(&x);
    assert!((f(g.magnitude()) - f(s[48].magnitude())).abs() < 0.05);
}

#[test]
fn goertzel_reset_and_errors() {
    let mut g = Goertzel::new(8000, 440).unwrap();
    assert!(g.is_empty());
    assert_eq!(g.amplitude(), Fixed::ZERO);
    g.push(q(0.5));
    assert!(!g.is_empty());
    g.reset();
    assert!(g.is_empty());
    assert_eq!(Goertzel::new(0, 100), Err(FourierError::InvalidParameter));
    assert_eq!(
        Goertzel::new(8000, 4001),
        Err(FourierError::InvalidParameter)
    );
    assert!(Goertzel::new(8000, 4000).is_ok());
    assert_eq!(
        Goertzel::with_bin(1, 0),
        Err(FourierError::InvalidParameter)
    );
    assert_eq!(
        Goertzel::with_bin(129, 256),
        Err(FourierError::InvalidParameter)
    );
}

#[test]
fn goertzel_long_block_no_overflow() {
    // 60000 full-scale-ish samples: i64 state must not overflow.
    let n = 60_000usize;
    let mut g = Goertzel::with_bin(1000, n as u32).unwrap();
    for i in 0..n {
        let v = if i % 2 == 0 { 0.9 } else { -0.9 };
        g.push(q(v));
    }
    let _ = g.amplitude();
    let _ = g.magnitude();
}
