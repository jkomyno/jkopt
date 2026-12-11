//! The executable entry point; reusable behavior lives in the library.

fn main() {
    println!("jkopt {}", env!("CARGO_PKG_VERSION"));
}
