//! Shared test helpers: OCCT reference lookup and comparisons.
#![allow(dead_code)]
use nano_kernel::mass::Mass;

/// Minimal reader for tests/models/reference.json: numbers and number arrays of one model.
pub struct Ref(pub String);
impl Ref {
    pub fn load(model: &str) -> Ref {
        let txt = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/models/reference.json")).unwrap();
        let key = format!("\"{}\": {{", model);
        let i = txt.find(&key).unwrap_or_else(|| panic!("no reference for {}", model));
        let j = txt[i..].find("\n }").unwrap();
        Ref(txt[i..i + j].to_string())
    }
    pub fn nums(&self, field: &str) -> Vec<f64> {
        let k = format!("\"{}\": ", field);
        let i = self.0.find(&k).unwrap_or_else(|| panic!("no field {}", field)) + k.len();
        let rest = &self.0[i..];
        let end = if rest.starts_with('[') {
            // matching bracket
            let mut d = 0;
            let mut e = 0;
            for (n, c) in rest.char_indices() {
                if c == '[' {
                    d += 1
                } else if c == ']' {
                    d -= 1;
                    if d == 0 {
                        e = n;
                        break;
                    }
                }
            }
            e
        } else {
            rest.find(|c: char| c == ',' || c == '\n').unwrap()
        };
        rest[..end].split(|c: char| c == ',' || c == '[' || c == ']' || c.is_whitespace()).filter(|s| !s.is_empty()).map(|s| s.parse::<f64>().unwrap()).collect()
    }
    pub fn num(&self, f: &str) -> f64 {
        self.nums(f)[0]
    }
}

pub fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-9)
}

/// Compare kernel mass properties and bbox to OCCT; returns the worst relative error.
pub fn compare(name: &str, m: &Mass, bbox: &[f64; 6], r: &Ref, tol: f64) -> f64 {
    let vol = r.num("volume");
    let area = r.num("area");
    let c = r.nums("center");
    let ine = r.nums("inertia");
    let bb = r.nums("bbox");
    let scale = (bb[3] - bb[0]).max(bb[4] - bb[1]).max(bb[5] - bb[2]);
    let mut worst: f64 = 0.0;
    let mut w = |what: &str, e: f64| {
        if e > tol {
            println!("  {} {} rel err {:.3e}", name, what, e);
        }
        worst = worst.max(e);
    };
    w("volume", rel(m.volume, vol));
    w("area", rel(m.area, area));
    for k in 0..3 {
        w("center", (m.center[k] - c[k]).abs() / scale);
    }
    let imax = ine.iter().fold(0.0f64, |a, b| a.max(b.abs()));
    for i in 0..3 {
        for j in 0..3 {
            w("inertia", (m.inertia[i][j] - ine[i * 3 + j]).abs() / imax);
        }
    }
    // OCCT enlarges numerically found extremes by up to the confusion tolerance (1e-7)
    for k in 0..6 {
        w("bbox", ((bbox[k] - bb[k]).abs() - 1.01e-7).max(0.0) / scale);
    }
    println!(
        "{:22} vol {:>16.9} (occt {:>16.9})  area {:>14.8} (occt {:>14.8})  worst rel {:.2e}",
        name, m.volume, vol, m.area, area, worst
    );
    worst
}
