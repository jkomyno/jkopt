//! Emit the inputs, individual products and prefix sums of sparse CPU rows.
//! Each prefix is a separate CSR row, so the production kernel stays unchanged.

use jkopt::{Csr, Real};

fn emit<T: Real>(label: &str, terms: &[(f64, f64)], matrix: &Csr<f64>, bits: impl Fn(T) -> u64) {
    let stored = matrix.cast::<T>();
    let x: Vec<_> = terms.iter().map(|&(_, v)| T::from_f64(v)).collect();

    print!("{label} {}", T::PRECISION);

    for (i, &(a, v)) in terms.iter().enumerate() {
        let b = stored.row(i).1[0];
        let product = stored.row_dot(i, &x);
        let prefix = stored.row_dot(terms.len() + i, &x);
        print!(
            " {:x} {:x} {:x} {:x} {:x} {:x}",
            a.to_bits(),
            v.to_bits(),
            bits(b),
            bits(x[i]),
            bits(product),
            bits(prefix)
        );
    }

    println!();
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let u = f64::from(f32::EPSILON);

    for (label, terms) in [
        ("Cast", &[(16_777_217., 1.), (-16_777_216., 1.)][..]),
        ("Product", &[(-(1. + u), 1. - u), (1., 1.)]),
        (
            "Sum32",
            &[(2_f64.powi(24), 1.), (1., 1.), (-2_f64.powi(24), 1.)],
        ),
        (
            "Sum64",
            &[(2_f64.powi(53), 1.), (1., 1.), (-2_f64.powi(53), 1.)],
        ),
        ("Tiny", &[(2_f64.powi(-150), 1.)]),
    ] {
        let n = terms.len();
        let mut entries = Vec::new();

        for (j, &(a, _)) in terms.iter().enumerate() {
            entries.push((j, j, a));
            entries.extend((j..n).map(|i| (n + i, j, a)));
        }

        let matrix = Csr::from_triplets(2 * n, n, entries)?;
        emit(label, terms, &matrix, |v: f32| u64::from(v.to_bits()));
        emit(label, terms, &matrix, f64::to_bits);
    }
    Ok(())
}
