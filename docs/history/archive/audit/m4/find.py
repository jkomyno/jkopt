Archived from .audit/m4/find.py (2026-12-11).

from pathlib import Path
import shutil
d=Path('.audit/m4/rays')
shutil.copytree('src',d/'src',dirs_exist_ok=True)
p=d/'src/pdlp/phase1.rs'
s=p.read_text().replace('for _ in 0..MAX_STEPS {', 'for k in 0..MAX_STEPS {').replace('        if let Some(proof)', '''        std::fs::write(format!(".audit/m4/yray-{k}"),ray.iter().map(|v|format!("{v}\\n")).collect::<String>()).unwrap();
        if let Some(proof)''')
p.write_text(s)
