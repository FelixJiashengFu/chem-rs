use std::time::Instant;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let enc = std::fs::read_to_string(&a[1]).unwrap();
    let smi = std::fs::read_to_string(&a[2]).unwrap();
    let c = cr_selfies::current_constraints();
    let t = Instant::now();
    let mut n = 0;
    for _ in 0..5 { for l in enc.lines() { n += cr_selfies::decoder(l, &c).map(|s| s.len()).unwrap_or(0); } }
    println!("decode {:.2} us/mol {n}", t.elapsed().as_secs_f64() * 1e6 / (5 * enc.lines().count()) as f64);
    let t = Instant::now();
    for _ in 0..5 { for l in smi.lines() { n += cr_selfies::encoder(l, true, &c).map(|s| s.len()).unwrap_or(0); } }
    println!("encode {:.2} us/mol {n}", t.elapsed().as_secs_f64() * 1e6 / (5 * smi.lines().count()) as f64);
}
