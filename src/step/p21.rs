//! ISO 10303-21 (STEP physical file) reader: tokenises the DATA section into a compact
//! value arena. Values are 16 bytes; strings, enumerations and names are spans into the
//! source bytes (no copies). Lists are contiguous ranges of the arena. Complex
//! instances `#1 = (A(..) B(..));` are stored as a list of typed parts.
//! Numbers use a small exact-where-possible parser (Clinger fast path) instead of the
//! large core float parser.

use crate::err::{fail, Code, R, NONE};
use crate::topo::IdMap;
use alloc::vec::Vec;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum V {
    Null,
    Star,
    Num(f64),
    Ref(u32),
    /// string contents span (without quotes, escapes not decoded)
    Str(u32, u32),
    /// enumeration name span (without dots)
    Enum(u32, u32),
    /// arena range
    List(u32, u32),
    /// NAME(value): name span, arena index of the value
    Typed(u32, u32, u32),
}

#[derive(Clone, Copy, Debug)]
pub struct Ent {
    pub id: u32,
    /// name span; len 0 for a complex instance
    pub name: (u32, u32),
    /// arguments (simple) or typed parts (complex)
    pub args: (u32, u32),
}

pub struct P21<'a> {
    pub src: &'a [u8],
    pub vals: Vec<V>,
    pub ents: Vec<Ent>,
    map: IdMap,
}

const MAX_DEPTH: u32 = 64;

struct Lx<'a> {
    s: &'a [u8],
    i: usize,
}

impl<'a> Lx<'a> {
    fn ws(&mut self) {
        loop {
            while self.i < self.s.len() && self.s[self.i].is_ascii_whitespace() {
                self.i += 1;
            }
            if self.s[self.i..].starts_with(b"/*") {
                match find(&self.s[self.i + 2..], b"*/") {
                    Some(k) => self.i += k + 4,
                    None => self.i = self.s.len(),
                }
                continue;
            }
            break;
        }
    }
    fn peek(&mut self) -> u8 {
        self.ws();
        if self.i < self.s.len() { self.s[self.i] } else { 0 }
    }
    fn eat(&mut self, c: u8) -> R<()> {
        if self.peek() == c {
            self.i += 1;
            Ok(())
        } else {
            fail(Code::Parse, NONE, self.i as f64)
        }
    }
    fn ident(&mut self) -> (u32, u32) {
        self.ws();
        let st = self.i;
        while self.i < self.s.len() && (self.s[self.i].is_ascii_alphanumeric() || self.s[self.i] == b'_' || self.s[self.i] == b'-') {
            self.i += 1;
        }
        (st as u32, (self.i - st) as u32)
    }
    fn uint(&mut self) -> R<u32> {
        let st = self.i;
        let mut v: u64 = 0;
        while self.i < self.s.len() && self.s[self.i].is_ascii_digit() {
            v = v * 10 + (self.s[self.i] - b'0') as u64;
            self.i += 1;
            if v > u32::MAX as u64 - 1 {
                return fail(Code::Parse, NONE, st as f64);
            }
        }
        if self.i == st {
            return fail(Code::Parse, NONE, st as f64);
        }
        Ok(v as u32)
    }
}

fn find(h: &[u8], n: &[u8]) -> Option<usize> {
    h.windows(n.len()).position(|w| w == n)
}

/// Exact powers of ten representable in f64.
const P10: [f64; 23] = [1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15, 1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22];

pub fn pow10(e: i32) -> f64 {
    let mut r = 1.0;
    let mut k = e.unsigned_abs();
    while k > 22 {
        r *= 1e22;
        k -= 22;
    }
    r *= P10[k as usize];
    if e < 0 { 1.0 / r } else { r }
}

/// Parse a decimal number. Exact (correctly rounded) when the mantissa has at most 15
/// significant digits and |exponent| <= 22, which covers almost all CAD data;
/// otherwise within one or two units in the last place.
pub fn parse_num(s: &[u8]) -> Option<(f64, usize)> {
    let mut i = 0;
    let neg = match s.first() {
        Some(b'-') => {
            i += 1;
            true
        }
        Some(b'+') => {
            i += 1;
            false
        }
        _ => false,
    };
    let (mut m, mut e, mut nd, mut any) = (0u64, 0i32, 0u32, false);
    while i < s.len() && s[i].is_ascii_digit() {
        any = true;
        if nd < 19 {
            m = m * 10 + (s[i] - b'0') as u64;
            if m > 0 {
                nd += 1;
            }
        } else {
            e += 1;
        }
        i += 1;
    }
    if i < s.len() && s[i] == b'.' {
        i += 1;
        while i < s.len() && s[i].is_ascii_digit() {
            any = true;
            if nd < 19 {
                m = m * 10 + (s[i] - b'0') as u64;
                e -= 1;
                if m > 0 {
                    nd += 1;
                }
            }
            i += 1;
        }
    }
    if !any {
        return None;
    }
    if i < s.len() && (s[i] == b'E' || s[i] == b'e') {
        let mut j = i + 1;
        let en = match s.get(j) {
            Some(b'-') => {
                j += 1;
                true
            }
            Some(b'+') => {
                j += 1;
                false
            }
            _ => false,
        };
        let mut x: i32 = 0;
        let st = j;
        while j < s.len() && s[j].is_ascii_digit() {
            x = (x * 10 + (s[j] - b'0') as i32).min(100_000);
            j += 1;
        }
        if j > st {
            e += if en { -x } else { x };
            i = j;
        }
    }
    let v = if m == 0 {
        0.0
    } else if m < (1u64 << 53) && e.abs() <= 22 {
        if e < 0 { m as f64 / P10[(-e) as usize] } else { m as f64 * P10[e as usize] }
    } else if e < -300 {
        (m as f64 / P10[22]) * pow10(e + 22)
    } else {
        m as f64 * pow10(e)
    };
    Some((if neg { -v } else { v }, i))
}

/// Shortest of 15 or 17 significant digits that parses back to the same value, in
/// STEP real syntax (always with a decimal point).
pub fn fmt_num(x: f64, out: &mut Vec<u8>) {
    // (so small a number is none; its powers of ten would overflow)
    if x.abs() < 1e-280 || !x.is_finite() {
        out.extend_from_slice(b"0.");
        return;
    }
    if x < 0.0 {
        out.push(b'-');
    }
    let a = x.abs();
    for &nd in &[15i32, 17] {
        let mut e = crate::math::floor(crate::math::ln(a) / core::f64::consts::LN_10) as i32;
        let mut m;
        let mut raised = false;
        loop {
            let sc = nd - 1 - e;
            let v = if sc >= 0 { a * pow10(sc) } else { a / pow10(-sc) };
            m = crate::math::round(v) as u64;
            let lo = P10[(nd - 1) as usize] as u64;
            if m >= lo * 10 {
                e += 1;
                raised = true;
            } else if m < lo && raised {
                // a hair below a power of ten: rounded up to it at one scale and down at the
                // next, it is that power
                m = lo;
                break;
            } else if m < lo {
                e -= 1;
            } else {
                break;
            }
        }
        let mut digits = [0u8; 20];
        let mut k = nd as usize;
        let mut t = m;
        while k > 0 {
            k -= 1;
            digits[k] = b'0' + (t % 10) as u8;
            t /= 10;
        }
        let mut n = nd as usize;
        while n > 1 && digits[n - 1] == b'0' {
            n -= 1;
        }
        let start = out.len();
        if (-5..15).contains(&e) {
            if e < 0 {
                out.extend_from_slice(b"0.");
                for _ in 0..(-e - 1) {
                    out.push(b'0');
                }
                out.extend_from_slice(&digits[..n]);
            } else {
                let ip = (e + 1) as usize;
                for j in 0..ip {
                    out.push(if j < n { digits[j] } else { b'0' });
                }
                out.push(b'.');
                if n > ip {
                    out.extend_from_slice(&digits[ip..n]);
                }
            }
        } else {
            out.push(digits[0]);
            out.push(b'.');
            out.extend_from_slice(&digits[1..n]);
            out.push(b'E');
            if e < 0 {
                out.push(b'-');
            }
            fmt_uint(e.unsigned_abs() as u64, out);
        }
        if nd == 17 || parse_num(&out[start..]).map(|r| r.0) == Some(a) {
            return;
        }
        out.truncate(start);
    }
}

pub fn fmt_uint(mut v: u64, out: &mut Vec<u8>) {
    let mut d = [0u8; 20];
    let mut k = 20;
    loop {
        k -= 1;
        d[k] = b'0' + (v % 10) as u8;
        v /= 10;
        if v == 0 {
            break;
        }
    }
    out.extend_from_slice(&d[k..]);
}

impl<'a> P21<'a> {
    pub fn parse(src: &'a [u8]) -> R<P21<'a>> {
        let data = match find(src, b"DATA;") {
            Some(k) => k + 5,
            None => return fail(Code::Parse, NONE, 0.0),
        };
        // sized once: every value ends at a ',' or ')' (a typed one takes a second slot,
        // a sixteenth more covers those) and every instance at a ';'. Grown by doubling,
        // the arena would be copied at each step and end up to twice the size it needs.
        let (mut nv, mut ne) = (0usize, 0usize);
        for &b in &src[data..] {
            nv += (b == b',' || b == b')') as usize;
            ne += (b == b';') as usize;
        }
        let mut p = P21 { src, vals: Vec::with_capacity(nv + nv / 16 + 16), ents: Vec::with_capacity(ne + 16), map: IdMap::new(ne) };
        let mut lx = Lx { s: src, i: data };
        let mut stack: Vec<V> = Vec::new();
        loop {
            let c = lx.peek();
            if c == b'#' {
                lx.i += 1;
                let id = lx.uint()?;
                lx.eat(b'=')?;
                let e = if lx.peek() == b'(' {
                    // complex instance: list of NAME(args)
                    lx.i += 1;
                    let base = stack.len();
                    while lx.peek() != b')' {
                        let nm = lx.ident();
                        if nm.1 == 0 {
                            return fail(Code::Parse, id, lx.i as f64);
                        }
                        let a = p.plist(&mut lx, &mut stack, 0)?;
                        p.vals.push(a);
                        stack.push(V::Typed(nm.0, nm.1, p.vals.len() as u32 - 1));
                    }
                    lx.i += 1;
                    let r = p.flush(&mut stack, base);
                    Ent { id, name: (0, 0), args: r }
                } else {
                    let nm = lx.ident();
                    if nm.1 == 0 {
                        return fail(Code::Parse, id, lx.i as f64);
                    }
                    let V::List(o, n) = p.plist(&mut lx, &mut stack, 0)? else { return fail(Code::Parse, id, 0.0) };
                    Ent { id, name: nm, args: (o, n) }
                };
                lx.eat(b';')?;
                p.map.insert(id, p.ents.len() as u32);
                p.ents.push(e);
            } else if c == 0 || src[lx.i..].starts_with(b"ENDSEC") {
                break;
            } else {
                return fail(Code::Parse, NONE, lx.i as f64);
            }
        }
        Ok(p)
    }

    fn flush(&mut self, stack: &mut Vec<V>, base: usize) -> (u32, u32) {
        let o = self.vals.len() as u32;
        self.vals.extend_from_slice(&stack[base..]);
        let n = (stack.len() - base) as u32;
        stack.truncate(base);
        (o, n)
    }

    /// Parses `( v, v, ... )` and returns V::List.
    fn plist(&mut self, lx: &mut Lx, stack: &mut Vec<V>, depth: u32) -> R<V> {
        if depth > MAX_DEPTH {
            return fail(Code::Limit, NONE, lx.i as f64);
        }
        lx.eat(b'(')?;
        let base = stack.len();
        if lx.peek() == b')' {
            lx.i += 1;
            let r = self.flush(stack, base);
            return Ok(V::List(r.0, r.1));
        }
        loop {
            let v = self.value(lx, stack, depth)?;
            stack.push(v);
            match lx.peek() {
                b',' => lx.i += 1,
                b')' => {
                    lx.i += 1;
                    break;
                }
                _ => return fail(Code::Parse, NONE, lx.i as f64),
            }
        }
        let r = self.flush(stack, base);
        Ok(V::List(r.0, r.1))
    }

    fn value(&mut self, lx: &mut Lx, stack: &mut Vec<V>, depth: u32) -> R<V> {
        let c = lx.peek();
        let s = lx.s;
        Ok(match c {
            b'#' => {
                lx.i += 1;
                V::Ref(lx.uint()?)
            }
            b'$' => {
                lx.i += 1;
                V::Null
            }
            b'*' => {
                lx.i += 1;
                V::Star
            }
            b'(' => self.plist(lx, stack, depth + 1)?,
            b'\'' => {
                lx.i += 1;
                let st = lx.i;
                loop {
                    if lx.i >= s.len() {
                        return fail(Code::Parse, NONE, st as f64);
                    }
                    if s[lx.i] == b'\'' {
                        if lx.i + 1 < s.len() && s[lx.i + 1] == b'\'' {
                            lx.i += 2;
                            continue;
                        }
                        break;
                    }
                    lx.i += 1;
                }
                let r = V::Str(st as u32, (lx.i - st) as u32);
                lx.i += 1;
                r
            }
            b'.' => {
                lx.i += 1;
                let st = lx.i;
                while lx.i < s.len() && s[lx.i] != b'.' {
                    lx.i += 1;
                }
                let r = V::Enum(st as u32, (lx.i - st) as u32);
                lx.i += 1;
                r
            }
            b'"' => {
                // binary: keep as string span
                lx.i += 1;
                let st = lx.i;
                while lx.i < s.len() && s[lx.i] != b'"' {
                    lx.i += 1;
                }
                let r = V::Str(st as u32, (lx.i - st) as u32);
                lx.i += 1;
                r
            }
            b'-' | b'+' | b'0'..=b'9' => {
                let (v, n) = parse_num(&s[lx.i..]).ok_or(crate::err::Error::new(Code::Parse, NONE, lx.i as f64))?;
                lx.i += n;
                V::Num(v)
            }
            _ => {
                let nm = lx.ident();
                if nm.1 == 0 {
                    return fail(Code::Parse, NONE, lx.i as f64);
                }
                // typed parameter NAME(value)
                let V::List(o, n) = self.plist(lx, stack, depth + 1)? else { unreachable!() };
                let inner = if n == 1 { self.vals[o as usize] } else { V::List(o, n) };
                self.vals.push(inner);
                V::Typed(nm.0, nm.1, self.vals.len() as u32 - 1)
            }
        })
    }

    // ------------------------------------------------------------ access

    pub fn get(&self, id: u32) -> Option<&Ent> {
        self.map.get(id).map(|i| &self.ents[i as usize])
    }
    pub fn span(&self, sp: (u32, u32)) -> &'a [u8] {
        &self.src[sp.0 as usize..(sp.0 + sp.1) as usize]
    }
    pub fn name(&self, e: &Ent) -> &'a [u8] {
        self.span(e.name)
    }
    pub fn args(&self, e: &Ent) -> &[V] {
        &self.vals[e.args.0 as usize..(e.args.0 + e.args.1) as usize]
    }
    pub fn list(&self, v: &V) -> &[V] {
        match v {
            V::List(o, n) => &self.vals[*o as usize..(*o + *n) as usize],
            V::Typed(_, _, i) => core::slice::from_ref(&self.vals[*i as usize]),
            _ => &[],
        }
    }
    /// Arguments of the part named `nm` in a complex instance (or of a simple one).
    pub fn part(&self, e: &Ent, nm: &[u8]) -> Option<&[V]> {
        if e.name.1 > 0 {
            return if self.name(e) == nm { Some(self.args(e)) } else { None };
        }
        for v in self.args(e) {
            if let V::Typed(o, n, i) = v {
                if self.span((*o, *n)) == nm {
                    return Some(self.list(&self.vals[*i as usize]));
                }
            }
        }
        None
    }
    pub fn is(&self, e: &Ent, nm: &[u8]) -> bool {
        self.part(e, nm).is_some()
    }
    pub fn num(&self, v: &V) -> f64 {
        match v {
            V::Num(x) => *x,
            V::Typed(_, _, i) => self.num(&self.vals[*i as usize]),
            _ => f64::NAN,
        }
    }
    pub fn rf(&self, v: &V) -> u32 {
        if let V::Ref(r) = v { *r } else { NONE }
    }
    pub fn enm(&self, v: &V) -> &'a [u8] {
        if let V::Enum(o, n) = v { self.span((*o, *n)) } else { b"" }
    }
    pub fn flag(&self, v: &V) -> bool {
        self.enm(v) == b"T"
    }
    pub fn text(&self, v: &V) -> &'a [u8] {
        if let V::Str(o, n) = v { self.span((*o, *n)) } else { b"" }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every number is written, those next to powers of ten as well, and read back the same or
    /// the next one to it.
    #[test]
    fn numbers_by_powers_of_ten() {
        for k in -40..40 {
            let p: f64 = std::format!("1e{k}").parse().unwrap();
            for d in -40i64..40 {
                let x = f64::from_bits((p.to_bits() as i64 + d) as u64);
                let mut out = Vec::new();
                fmt_num(x, &mut out);
                let y: f64 = std::str::from_utf8(&out).unwrap().replace(".E", ".0E").parse().unwrap();
                assert!((y.to_bits() as i64 - x.to_bits() as i64).abs() <= 2, "{x:e} {y:e}");
            }
        }
    }
    #[test]
    fn numbers_round_trip() {
        for s in ["1.", "-0.5", "1.E-05", "12345.678901234", "6.02214076E+23", "2.2250738585072014E-308", "0.1", "3.141592653589793"] {
            let (v, n) = parse_num(s.as_bytes()).unwrap();
            assert_eq!(n, s.len());
            let want: f64 = s.parse().unwrap();
            assert!((v - want).abs() <= want.abs() * 2.3e-16, "{} -> {} vs {}", s, v, want);
        }
        let mut worst: f64 = 0.0;
        let mut x = 1.234567e-9f64;
        for _ in 0..2000 {
            for v in [x, -x * 3.7, 1.0 / x] {
                let mut o = Vec::new();
                fmt_num(v, &mut o);
                let back = parse_num(&o).unwrap().0;
                worst = worst.max(((back - v) / v).abs());
                assert!(o.contains(&b'.'));
            }
            x *= 1.0173;
        }
        std::println!("worst relative round-trip error {:e}", worst);
        assert!(worst < 5e-16);
        let mut o = Vec::new();
        fmt_num(0.1, &mut o);
        assert_eq!(&o, b"0.1");
        o.clear();
        fmt_num(-25.0, &mut o);
        assert_eq!(&o, b"-25.");
        o.clear();
        fmt_num(1e-7, &mut o);
        assert_eq!(&o, b"1.E-7");
    }
    #[test]
    fn parses_simple_and_complex() {
        let src = b"ISO-10303-21;\nHEADER;FILE_NAME('a');ENDSEC;\nDATA;\n#1=CARTESIAN_POINT('',(0.,1.5,-2.E-3));\n/* comment */ #2 = DIRECTION('it''s',(0.,0.,1.));\n#3=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n#4=B_SPLINE_CURVE_WITH_KNOTS('',3,(#1,#1,#1,#1),.UNSPECIFIED.,.F.,.F.,(4,4),(0.,1.),.UNSPECIFIED.);\n#5=MEASURE_REPRESENTATION_ITEM('',LENGTH_MEASURE(2.5),#3);\nENDSEC;END-ISO-10303-21;";
        let p = P21::parse(src).unwrap();
        assert_eq!(p.ents.len(), 5);
        let e = p.get(1).unwrap();
        assert_eq!(p.name(e), b"CARTESIAN_POINT");
        let c: Vec<f64> = p.list(&p.args(e)[1]).iter().map(|v| p.num(v)).collect();
        assert_eq!(c, [0.0, 1.5, -2e-3]);
        assert_eq!(p.text(&p.args(p.get(2).unwrap())[0]), b"it''s");
        let u = p.get(3).unwrap();
        assert!(p.is(u, b"LENGTH_UNIT"));
        assert_eq!(p.enm(&p.part(u, b"SI_UNIT").unwrap()[0]), b"MILLI");
        let b = p.get(4).unwrap();
        assert_eq!(p.num(&p.args(b)[1]), 3.0);
        assert_eq!(p.list(&p.args(b)[2]).len(), 4);
        assert_eq!(p.num(&p.args(p.get(5).unwrap())[1]), 2.5);
        assert!(P21::parse(b"DATA;#1=X(1,;ENDSEC;").is_err());
    }
}
