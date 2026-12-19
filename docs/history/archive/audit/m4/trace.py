Archived from .audit/m4/trace.py (2026-12-11).

from pathlib import Path
import shutil
d=Path('.audit/m4/rays')
for f in ['Cargo.toml','Cargo.lock','mise.toml']:shutil.copy2(f,d)
for f in ['src','examples','benchmarks']:shutil.copytree(f,d/f,dirs_exist_ok=True)
p=d/'src/pdlp/certificate.rs'
s=p.read_text().replace('    for (col, value) in aty.into_iter().enumerate() {','''    let mut violation=0.0_f64;
    let norm = y.iter().map(|v| v.abs()).fold(0.0,f64::max);
    for (col, value) in aty.into_iter().enumerate() {
        if (value>0. && !problem.var_bounds().upper()[col].is_finite()) || (value<0. && !problem.var_bounds().lower()[col].is_finite()) {
            violation = violation.max(value.abs());
            continue;
        }''').replace('    gap.is_finite() && gap > 1e-10 * magnitude','''    eprintln!("{:.2e} {:.3e} {:.2e} {:.2e}", norm, gap / norm, violation/norm, violation/gap);
    false''')
p.write_text(s)
