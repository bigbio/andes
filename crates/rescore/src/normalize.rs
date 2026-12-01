use crate::pin::Pin;

pub use learn::norm::{per_row_sorted, score, Norm};

pub fn stdv(pin: &Pin) -> Norm {
    let nf = pin.rows.nfeat();
    let n = pin.rows.len() as f64;
    let mut mean = vec![0.0f64; nf];
    let mut lo = vec![f32::INFINITY; nf];
    let mut hi = vec![f32::NEG_INFINITY; nf];
    pin.rows.for_each_block(|_, block| {
        for row in block.chunks_exact(nf) {
            for (((m, l), h), &x) in mean.iter_mut().zip(&mut lo).zip(&mut hi).zip(row) {
                *m += f64::from(x);
                *l = l.min(x);
                *h = h.max(x);
            }
        }
    });
    if n > 0.0 {
        for m in mean.iter_mut() {
            *m /= n;
        }
    }
    for ((m, &l), &h) in mean.iter_mut().zip(&lo).zip(&hi) {
        if l == h {
            *m = f64::from(l);
        }
    }
    let mut ss = vec![0.0f64; nf];
    pin.rows.for_each_block(|_, block| {
        for row in block.chunks_exact(nf) {
            for ((s, &m), &x) in ss.iter_mut().zip(&mean).zip(row) {
                let d = f64::from(x) - m;
                *s += d * d;
            }
        }
    });
    let inv_sd = ss
        .iter()
        .map(|&s| {
            if s <= 0.0 || n == 0.0 {
                1.0
            } else {
                1.0 / (s / n).sqrt()
            }
        })
        .collect();
    Norm { mean, inv_sd }
}

pub fn raw_weights(norm: &Norm, w: &[f64]) -> Vec<f64> {
    let nf = norm.mean.len();
    let mut out = Vec::with_capacity(nf + 1);
    let mut sum = 0.0;
    for ((&wi, &sd), &m) in w.iter().zip(&norm.inv_sd).zip(&norm.mean) {
        let r = wi * sd;
        sum += m * r;
        out.push(r);
    }
    out.push(w[nf] - sum);
    out
}
