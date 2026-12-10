//! MS-Numpress codecs (Teleman et al., MCP 2014), byte-compatible with the
//! reference `MSNumpress.cpp`: linear prediction (m/z, RT), positive integer
//! compression (pic, counts) and short logged float (slof, intensities).

#[derive(Debug, PartialEq)]
pub enum Error { Corrupt(&'static str), InvalidInput(&'static str), Overflow }

fn encode_fixed_point(fp: f64, out: &mut Vec<u8>) { out.extend(fp.to_be_bytes()); }

fn decode_fixed_point(d: &[u8]) -> f64 { let mut b = [0u8; 8]; b.copy_from_slice(&d[..8]); f64::from_be_bytes(b) }

fn valid_fixed_point(fp: f64) -> bool { fp.is_finite() && fp > 0.0 }

fn validate_encoder(data: &[f64], fp: f64) -> Result<(), Error> {
    if !data.is_empty() && !valid_fixed_point(fp) {
        return Err(Error::InvalidInput("fixed point must be positive and finite"));
    }
    if data.iter().any(|x| !x.is_finite() || *x < 0.0) {
        return Err(Error::InvalidInput("data must be nonnegative and finite"));
    }
    Ok(())
}

/// Half-byte integer encoding; appends half bytes (low nibble significant).
fn encode_int(x: u32, hb: &mut Vec<u8>) {
    let mask: u32 = 0xf000_0000;
    let init = x & mask;
    if init == 0 {
        let mut l = 8;
        for i in 0..8 { if x & (mask >> (4 * i)) != 0 { l = i; break; } }
        hb.push(l as u8);
        for i in l..8 { hb.push((x >> (4 * (i - l))) as u8 & 0xf); }
    } else if init == mask {
        let mut l = 7;
        for i in 0..8 { let m = mask >> (4 * i); if x & m != m { l = i; break; } }
        hb.push((l + 8) as u8);
        for i in l..8 { hb.push((x >> (4 * (i - l))) as u8 & 0xf); }
    } else {
        hb.push(0);
        for i in 0..8 { hb.push((x >> (4 * i)) as u8 & 0xf); }
    }
}

fn flush(hb: &mut Vec<u8>, out: &mut Vec<u8>) {
    let mut i = 1;
    while i < hb.len() { out.push(((hb[i - 1] & 0xf) << 4) | (hb[i] & 0xf)); i += 2; }
    if hb.len() % 2 != 0 { let last = hb[hb.len() - 1]; hb.clear(); hb.push(last); } else { hb.clear(); }
}

fn decode_int(d: &[u8], di: &mut usize, half: &mut usize) -> Result<u32, Error> {
    let head = if *half == 0 { d[*di] >> 4 } else { let h = d[*di] & 0xf; *di += 1; h };
    *half = 1 - *half;
    let mut res: u32 = 0;
    let n = if head <= 8 { head as usize } else {
        let n = (head - 8) as usize;
        for i in 0..n { res |= 0xf000_0000u32 >> (4 * i); }
        n
    };
    if n == 8 { return Ok(res); }
    if *di + ((8 - n) - (1 - *half)) / 2 >= d.len() { return Err(Error::Corrupt("decodeInt")); }
    for i in n..8 {
        let hb = if *half == 0 { d[*di] >> 4 } else { let h = d[*di] & 0xf; *di += 1; h };
        res |= (hb as u32) << ((i - n) * 4);
        *half = 1 - *half;
    }
    Ok(res)
}

pub fn optimal_linear_fixed_point(data: &[f64]) -> f64 {
    match data.len() {
        0 => 0.0,
        n => {
            let mut maxd = data[0];
            if n > 1 { maxd = maxd.max(data[1]); }
            for i in 2..n {
                let extrapol = data[i - 1] + (data[i - 1] - data[i - 2]);
                let diff = data[i] - extrapol;
                maxd = maxd.max((diff.abs() + 1.0).ceil());
            }
            if maxd == 0.0 {
                1.0
            } else {
                (i32::MAX as f64 / maxd).floor().min(f64::MAX)
            }
        }
    }
}

pub fn encode_linear(data: &[f64], fp: f64) -> Result<Vec<u8>, Error> {
    validate_encoder(data, fp)?;
    let mut out = Vec::with_capacity(8 + data.len() * 5);
    encode_fixed_point(fp, &mut out);
    if data.is_empty() { return Ok(out); }
    let q = |x: f64| -> Result<i64, Error> {
        let v = x * fp + 0.5;
        if v >= i64::MAX as f64 { return Err(Error::Overflow); }
        Ok(v as i64)
    };
    let mut ints = [0i64; 3];
    ints[1] = q(data[0])?;
    out.extend(u32::try_from(ints[1]).map_err(|_| Error::Overflow)?.to_le_bytes());
    if data.len() == 1 { return Ok(out); }
    ints[2] = q(data[1])?;
    out.extend(u32::try_from(ints[2]).map_err(|_| Error::Overflow)?.to_le_bytes());
    let mut hb = Vec::with_capacity(16);
    for &x in &data[2..] {
        ints[0] = ints[1];
        ints[1] = ints[2];
        ints[2] = q(x)?;
        let extrapol = 2 * i128::from(ints[1]) - i128::from(ints[0]);
        let d = i32::try_from(i128::from(ints[2]) - extrapol).map_err(|_| Error::Overflow)?;
        encode_int(d as u32, &mut hb);
        flush(&mut hb, &mut out);
    }
    if hb.len() == 1 { out.push((hb[0] & 0xf) << 4); }
    Ok(out)
}

pub fn decode_linear(d: &[u8]) -> Result<Vec<f64>, Error> {
    if d.len() == 8 { return Ok(vec![]); }
    if d.len() < 8 { return Err(Error::Corrupt("not enough bytes to read fixed point")); }
    let fp = decode_fixed_point(d);
    if !valid_fixed_point(fp) { return Err(Error::Corrupt("invalid fixed point")); }
    if d.len() < 12 { return Err(Error::Corrupt("not enough bytes to read first value")); }
    let mut ints = [0i64; 3];
    for i in 0..4 { ints[1] |= (d[8 + i] as i64) << (i * 8); }
    let mut out = vec![ints[1] as f64 / fp];
    if d.len() == 12 { return Ok(out); }
    if d.len() < 16 { return Err(Error::Corrupt("not enough bytes to read second value")); }
    for i in 0..4 { ints[2] |= (d[12 + i] as i64) << (i * 8); }
    out.push(ints[2] as f64 / fp);
    let (mut di, mut half) = (16usize, 0usize);
    while di < d.len() {
        if di == d.len() - 1 && half == 1 && (d[di] & 0xf) == 0 { break; }
        ints[0] = ints[1];
        ints[1] = ints[2];
        let diff = decode_int(d, &mut di, &mut half)? as i32 as i64;
        let y = i64::try_from(2 * i128::from(ints[1]) - i128::from(ints[0]) + i128::from(diff))
            .map_err(|_| Error::Corrupt("linear prediction overflow"))?;
        out.push(y as f64 / fp);
        ints[2] = y;
    }
    Ok(out)
}

pub fn encode_pic(data: &[f64]) -> Result<Vec<u8>, Error> {
    let mut out = Vec::with_capacity(data.len() * 3);
    let mut hb = Vec::with_capacity(16);
    for &x in data {
        if !x.is_finite() || x < -0.5 { return Err(Error::InvalidInput("PIC data must be finite and round to nonnegative counts")); }
        if x + 0.5 > i32::MAX as f64 { return Err(Error::Overflow); }
        encode_int((x + 0.5) as u32, &mut hb);
        flush(&mut hb, &mut out);
    }
    if hb.len() == 1 { out.push((hb[0] & 0xf) << 4); }
    Ok(out)
}

pub fn decode_pic(d: &[u8]) -> Result<Vec<f64>, Error> {
    let mut out = Vec::with_capacity(d.len());
    let (mut di, mut half) = (0usize, 0usize);
    while di < d.len() {
        if di == d.len() - 1 && half == 1 && (d[di] & 0xf) == 0 { break; }
        out.push(decode_int(d, &mut di, &mut half)? as f64);
    }
    Ok(out)
}

pub fn optimal_slof_fixed_point(data: &[f64]) -> f64 {
    if data.is_empty() { return 0.0; }
    let mut maxd = 1.0f64;
    for &x in data { maxd = maxd.max((x + 1.0).ln()); }
    (0xFFFF as f64 / maxd).floor()
}

pub fn encode_slof(data: &[f64], fp: f64) -> Result<Vec<u8>, Error> {
    validate_encoder(data, fp)?;
    let mut out = Vec::with_capacity(8 + 2 * data.len());
    encode_fixed_point(fp, &mut out);
    for &x in data {
        let t = (x + 1.0).ln() * fp;
        if t > u16::MAX as f64 { return Err(Error::Overflow); }
        let v = (t + 0.5) as u16;
        out.push((v & 0xff) as u8);
        out.push((v >> 8) as u8);
    }
    Ok(out)
}

pub fn decode_slof(d: &[u8]) -> Result<Vec<f64>, Error> {
    if d.len() < 8 { return Err(Error::Corrupt("not enough bytes to read fixed point")); }
    if d.len() == 8 { return Ok(vec![]); }
    if (d.len() - 8) % 2 != 0 { return Err(Error::Corrupt("incomplete SLOF value")); }
    let fp = decode_fixed_point(d);
    if !valid_fixed_point(fp) { return Err(Error::Corrupt("invalid fixed point")); }
    let mut out = Vec::with_capacity((d.len() - 8) / 2);
    let mut i = 8;
    while i + 1 < d.len() {
        let x = d[i] as u16 | ((d[i + 1] as u16) << 8);
        out.push((x as f64 / fp).exp() - 1.0);
        i += 2;
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn roundtrip_linear() {
        let v: Vec<f64> = (0..1000).map(|i| 100.0 + i as f64 * 0.0137 + ((i * 7919) % 13) as f64 * 1e-3).collect();
        let fp = optimal_linear_fixed_point(&v);
        let d = decode_linear(&encode_linear(&v, fp).unwrap()).unwrap();
        assert_eq!(d.len(), v.len());
        for (a, b) in d.iter().zip(&v) { assert!((a - b).abs() <= 1.0 / fp); }
    }
    #[test]
    fn roundtrip_pic() {
        let v: Vec<f64> = (0..500).map(|i| ((i * 31) % 997) as f64).chain([0.0, 0.0, 0.0, 1.0, 0.0]).collect();
        assert_eq!(decode_pic(&encode_pic(&v).unwrap()).unwrap(), v);
    }
}
