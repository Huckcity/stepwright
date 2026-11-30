//! ISO 10303-21 ("STEP Part 21") exchange-file parser.
//!
//! Produces an entity table: instance id -> (type name(s), parameter values). Complex
//! (multi-type) instances keep their partial records. Type names are interned.

use std::collections::HashMap;
use std::fmt;

#[derive(Clone, Debug, PartialEq)]
pub enum Value {
    Null,
    Derived,
    Int(i64),
    Real(f64),
    Str(String),
    Enum(String),
    Ref(u64),
    List(Vec<Value>),
    Typed(u32, Vec<Value>),
    Binary(String),
}

impl Value {
    pub fn as_f64(&self) -> Option<f64> {
        match self {
            Value::Real(r) => Some(*r),
            Value::Int(i) => Some(*i as f64),
            Value::Typed(_, v) if v.len() == 1 => v[0].as_f64(),
            _ => None,
        }
    }
    pub fn as_i64(&self) -> Option<i64> {
        match self {
            Value::Int(i) => Some(*i),
            Value::Real(r) if r.fract() == 0.0 => Some(*r as i64),
            Value::Typed(_, v) if v.len() == 1 => v[0].as_i64(),
            _ => None,
        }
    }
    pub fn as_ref(&self) -> Option<u64> {
        match self {
            Value::Ref(r) => Some(*r),
            _ => None,
        }
    }
    pub fn as_list(&self) -> Option<&[Value]> {
        match self {
            Value::List(l) => Some(l),
            _ => None,
        }
    }
    pub fn as_str(&self) -> Option<&str> {
        match self {
            Value::Str(s) => Some(s),
            _ => None,
        }
    }
    pub fn as_enum(&self) -> Option<&str> {
        match self {
            Value::Enum(s) => Some(s),
            _ => None,
        }
    }
    /// STEP logical/boolean: .T. / .F. / .U.
    pub fn as_bool(&self) -> Option<bool> {
        match self.as_enum()? {
            "T" => Some(true),
            "F" => Some(false),
            _ => None,
        }
    }
}

#[derive(Clone, Debug)]
pub struct Record {
    pub ty: u32,
    pub args: Vec<Value>,
}

#[derive(Clone, Debug)]
pub enum Entity {
    Simple(Record),
    Complex(Vec<Record>),
}

#[derive(Debug)]
pub struct ParseError {
    pub msg: String,
    pub line: usize,
}

impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "line {}: {}", self.line, self.msg)
    }
}
impl std::error::Error for ParseError {}

#[derive(Default, Debug, Clone)]
pub struct Header {
    pub description: Vec<String>,
    pub file_name: String,
    pub time_stamp: String,
    pub author: Vec<String>,
    pub organization: Vec<String>,
    pub preprocessor: String,
    pub originating_system: String,
    pub schema: Vec<String>,
}

/// The parsed exchange file.
pub struct StepFile {
    pub header: Header,
    pub names: Vec<String>,
    name_ids: HashMap<String, u32>,
    pub ids: Vec<u64>,
    pub entities: Vec<Entity>,
    index: HashMap<u64, u32>,
}

impl StepFile {
    pub fn type_id(&self, name: &str) -> Option<u32> {
        self.name_ids.get(name).copied()
    }
    pub fn type_name(&self, ty: u32) -> &str {
        &self.names[ty as usize]
    }
    pub fn get(&self, id: u64) -> Option<&Entity> {
        self.index.get(&id).map(|&i| &self.entities[i as usize])
    }
    pub fn len(&self) -> usize {
        self.entities.len()
    }
    pub fn is_empty(&self) -> bool {
        self.entities.is_empty()
    }
    /// Main type name of an entity (for complex instances, the first record that is not a
    /// generic supertype).
    pub fn entity_type(&self, e: &Entity) -> &str {
        match e {
            Entity::Simple(r) => self.type_name(r.ty),
            Entity::Complex(rs) => rs.first().map(|r| self.type_name(r.ty)).unwrap_or(""),
        }
    }
    /// Iterate (id, entity).
    pub fn iter(&self) -> impl Iterator<Item = (u64, &Entity)> {
        self.ids.iter().copied().zip(self.entities.iter())
    }
}

struct Lexer<'a> {
    s: &'a [u8],
    i: usize,
    line: usize,
}

impl<'a> Lexer<'a> {
    fn err<T>(&self, msg: impl Into<String>) -> Result<T, ParseError> {
        Err(ParseError {
            msg: msg.into(),
            line: self.line,
        })
    }
    #[inline]
    fn skip_ws(&mut self) {
        loop {
            while self.i < self.s.len() {
                let c = self.s[self.i];
                if c == b'\n' {
                    self.line += 1;
                    self.i += 1;
                } else if c.is_ascii_whitespace() {
                    self.i += 1;
                } else {
                    break;
                }
            }
            if self.i + 1 < self.s.len() && self.s[self.i] == b'/' && self.s[self.i + 1] == b'*' {
                self.i += 2;
                while self.i + 1 < self.s.len()
                    && !(self.s[self.i] == b'*' && self.s[self.i + 1] == b'/')
                {
                    if self.s[self.i] == b'\n' {
                        self.line += 1;
                    }
                    self.i += 1;
                }
                self.i = (self.i + 2).min(self.s.len());
                continue;
            }
            break;
        }
    }
    #[inline]
    fn peek(&mut self) -> Option<u8> {
        self.skip_ws();
        self.s.get(self.i).copied()
    }
    fn expect(&mut self, c: u8) -> Result<(), ParseError> {
        if self.peek() == Some(c) {
            self.i += 1;
            Ok(())
        } else {
            let got = self.s.get(self.i).map(|&b| b as char).unwrap_or('∅');
            self.err(format!("expected '{}', found '{}'", c as char, got))
        }
    }
    fn keyword(&mut self) -> &'a str {
        self.skip_ws();
        let st = self.i;
        while self.i < self.s.len() {
            let c = self.s[self.i];
            if c.is_ascii_alphanumeric() || c == b'_' || c == b'-' {
                self.i += 1;
            } else {
                break;
            }
        }
        std::str::from_utf8(&self.s[st..self.i]).unwrap_or("")
    }
    fn number(&mut self) -> Result<Value, ParseError> {
        let st = self.i;
        let mut is_real = false;
        if matches!(self.s.get(self.i), Some(b'+') | Some(b'-')) {
            self.i += 1;
        }
        while self.i < self.s.len() {
            let c = self.s[self.i];
            if c.is_ascii_digit() {
                self.i += 1;
            } else if c == b'.' || c == b'E' || c == b'e' {
                is_real = true;
                self.i += 1;
                if (c == b'E' || c == b'e') && matches!(self.s.get(self.i), Some(b'+') | Some(b'-'))
                {
                    self.i += 1;
                }
            } else {
                break;
            }
        }
        let t = std::str::from_utf8(&self.s[st..self.i]).unwrap_or("");
        if is_real {
            // Rust's parser rejects "1." and "1.E5"; normalise.
            match fast_real(t) {
                Some(r) => Ok(Value::Real(r)),
                None => self.err(format!("bad real '{t}'")),
            }
        } else {
            match t.parse::<i64>() {
                Ok(v) => Ok(Value::Int(v)),
                Err(_) => match t.parse::<f64>() {
                    Ok(r) => Ok(Value::Real(r)),
                    Err(_) => self.err(format!("bad integer '{t}'")),
                },
            }
        }
    }
    fn string(&mut self) -> Result<String, ParseError> {
        // at opening quote
        self.i += 1;
        let mut raw = Vec::new();
        loop {
            match self.s.get(self.i) {
                None => return self.err("unterminated string"),
                Some(b'\'') => {
                    if self.s.get(self.i + 1) == Some(&b'\'') {
                        raw.push(b'\'');
                        self.i += 2;
                    } else {
                        self.i += 1;
                        break;
                    }
                }
                Some(&c) => {
                    if c == b'\n' {
                        self.line += 1;
                    } else if c != b'\r' {
                        raw.push(c);
                    }
                    self.i += 1;
                }
            }
        }
        Ok(decode_string(&raw))
    }
    fn value(&mut self, p: &mut Interner) -> Result<Value, ParseError> {
        let c = match self.peek() {
            Some(c) => c,
            None => return self.err("unexpected end of file"),
        };
        match c {
            b'$' => {
                self.i += 1;
                Ok(Value::Null)
            }
            b'*' => {
                self.i += 1;
                Ok(Value::Derived)
            }
            b'#' => {
                self.i += 1;
                let st = self.i;
                while self.i < self.s.len() && self.s[self.i].is_ascii_digit() {
                    self.i += 1;
                }
                let t = std::str::from_utf8(&self.s[st..self.i]).unwrap_or("");
                match t.parse::<u64>() {
                    Ok(v) => Ok(Value::Ref(v)),
                    Err(_) => self.err("bad reference"),
                }
            }
            b'\'' => Ok(Value::Str(self.string()?)),
            b'"' => {
                self.i += 1;
                let st = self.i;
                while self.i < self.s.len() && self.s[self.i] != b'"' {
                    self.i += 1;
                }
                let t = String::from_utf8_lossy(&self.s[st..self.i]).into_owned();
                self.i += 1;
                Ok(Value::Binary(t))
            }
            b'.' => {
                // enumeration .XYZ.  (or a real like .5, tolerated)
                if self
                    .s
                    .get(self.i + 1)
                    .map(|c| c.is_ascii_digit())
                    .unwrap_or(false)
                {
                    return self.number();
                }
                self.i += 1;
                let st = self.i;
                while self.i < self.s.len() && self.s[self.i] != b'.' {
                    self.i += 1;
                }
                let t = std::str::from_utf8(&self.s[st..self.i])
                    .unwrap_or("")
                    .trim()
                    .to_ascii_uppercase();
                self.i += 1;
                Ok(Value::Enum(t))
            }
            b'(' => {
                self.i += 1;
                let mut items = Vec::new();
                if self.peek() == Some(b')') {
                    self.i += 1;
                    return Ok(Value::List(items));
                }
                loop {
                    items.push(self.value(p)?);
                    match self.peek() {
                        Some(b',') => self.i += 1,
                        Some(b')') => {
                            self.i += 1;
                            break;
                        }
                        _ => return self.err("expected ',' or ')' in list"),
                    }
                }
                Ok(Value::List(items))
            }
            b'+' | b'-' | b'0'..=b'9' => self.number(),
            c if c.is_ascii_alphabetic() => {
                let kw = self.keyword();
                let ty = p.intern(kw);
                let args = self.args(p)?;
                Ok(Value::Typed(ty, args))
            }
            _ => self.err(format!("unexpected character '{}'", c as char)),
        }
    }
    fn args(&mut self, p: &mut Interner) -> Result<Vec<Value>, ParseError> {
        self.expect(b'(')?;
        let mut items = Vec::new();
        if self.peek() == Some(b')') {
            self.i += 1;
            return Ok(items);
        }
        loop {
            items.push(self.value(p)?);
            match self.peek() {
                Some(b',') => self.i += 1,
                Some(b')') => {
                    self.i += 1;
                    break;
                }
                _ => return self.err("expected ',' or ')' in parameter list"),
            }
        }
        Ok(items)
    }
}

fn fast_real(t: &str) -> Option<f64> {
    if let Ok(v) = t.parse::<f64>() {
        return Some(v);
    }
    // "1." / "1.E-3" / "-2.e+5"
    let mut s = String::with_capacity(t.len() + 1);
    let b = t.as_bytes();
    for (k, &c) in b.iter().enumerate() {
        s.push(c as char);
        if c == b'.' && (k + 1 == b.len() || matches!(b[k + 1], b'E' | b'e')) {
            s.push('0');
        }
    }
    s.parse::<f64>().ok()
}

/// Decode ISO 10303-21 string escapes (\X\hh, \X2\...\X0\, \X4\...\X0\, \S\c, \P?\, \\).
pub fn decode_string(raw: &[u8]) -> String {
    let mut out = String::with_capacity(raw.len());
    let mut i = 0;
    while i < raw.len() {
        let c = raw[i];
        if c == b'\\' && i + 1 < raw.len() {
            let rest = &raw[i..];
            if rest.starts_with(b"\\\\") {
                out.push('\\');
                i += 2;
                continue;
            }
            if rest.starts_with(b"\\X2\\") || rest.starts_with(b"\\X4\\") {
                let w = if rest[2] == b'2' { 4 } else { 8 };
                let mut j = i + 4;
                while j + w <= raw.len() && raw[j] != b'\\' {
                    let h = std::str::from_utf8(&raw[j..j + w])
                        .ok()
                        .and_then(|h| u32::from_str_radix(h, 16).ok());
                    if let Some(ch) = h.and_then(char::from_u32) {
                        out.push(ch);
                    }
                    j += w;
                }
                // skip \X0\
                if raw[j..].starts_with(b"\\X0\\") {
                    j += 4;
                }
                i = j;
                continue;
            }
            if rest.starts_with(b"\\X\\") && i + 5 <= raw.len() {
                if let Some(v) = std::str::from_utf8(&raw[i + 3..i + 5])
                    .ok()
                    .and_then(|h| u8::from_str_radix(h, 16).ok())
                {
                    out.push(v as char);
                }
                i += 5;
                continue;
            }
            if rest.starts_with(b"\\S\\") && i + 3 < raw.len() {
                out.push(((raw[i + 3] as u32) + 128) as u8 as char);
                i += 4;
                continue;
            }
            if rest.len() >= 4 && rest[1] == b'P' && rest[3] == b'\\' {
                i += 4;
                continue;
            }
        }
        // treat raw bytes as UTF-8 where possible (many writers emit UTF-8 directly)
        if c < 0x80 {
            out.push(c as char);
            i += 1;
        } else {
            let end = (i + 4).min(raw.len());
            let mut done = false;
            for e in (i + 2..=end).rev() {
                if let Ok(s) = std::str::from_utf8(&raw[i..e]) {
                    out.push_str(s);
                    i = e;
                    done = true;
                    break;
                }
            }
            if !done {
                out.push(c as char);
                i += 1;
            }
        }
    }
    out
}

#[derive(Default)]
struct Interner {
    names: Vec<String>,
    ids: HashMap<String, u32>,
}
impl Interner {
    fn intern(&mut self, s: &str) -> u32 {
        if let Some(&i) = self.ids.get(s) {
            return i;
        }
        let up = s.to_ascii_uppercase();
        if let Some(&i) = self.ids.get(&up) {
            self.ids.insert(s.to_string(), i);
            return i;
        }
        let i = self.names.len() as u32;
        self.names.push(up.clone());
        self.ids.insert(up, i);
        if s != self.names[i as usize] {
            self.ids.insert(s.to_string(), i);
        }
        i
    }
}

fn str_list(v: &Value) -> Vec<String> {
    match v {
        Value::List(l) => l
            .iter()
            .filter_map(|x| x.as_str().map(|s| s.to_string()))
            .collect(),
        Value::Str(s) => vec![s.clone()],
        _ => vec![],
    }
}

/// Parse a complete exchange file.
pub fn parse(data: &[u8]) -> Result<StepFile, ParseError> {
    let mut lx = Lexer {
        s: data,
        i: 0,
        line: 1,
    };
    // Skip a UTF-8 BOM.
    if data.starts_with(&[0xEF, 0xBB, 0xBF]) {
        lx.i = 3;
    }
    let mut it = Interner::default();
    let magic = lx.keyword();
    if !magic.eq_ignore_ascii_case("ISO-10303-21") {
        return lx.err("not an ISO 10303-21 file (missing ISO-10303-21 header)");
    }
    lx.expect(b';')?;
    let mut header = Header::default();
    let mut ids = Vec::new();
    let mut entities = Vec::new();
    let mut index = HashMap::new();
    loop {
        let kw = lx.keyword().to_ascii_uppercase();
        match kw.as_str() {
            "HEADER" => {
                lx.expect(b';')?;
                loop {
                    let name = lx.keyword().to_ascii_uppercase();
                    if name == "ENDSEC" {
                        lx.expect(b';')?;
                        break;
                    }
                    if name.is_empty() {
                        return lx.err("bad header section");
                    }
                    let args = lx.args(&mut it)?;
                    lx.expect(b';')?;
                    match name.as_str() {
                        "FILE_DESCRIPTION" => {
                            header.description = args.first().map(str_list).unwrap_or_default()
                        }
                        "FILE_NAME" => {
                            let s = |k: usize| {
                                args.get(k)
                                    .and_then(|v| v.as_str())
                                    .unwrap_or("")
                                    .to_string()
                            };
                            header.file_name = s(0);
                            header.time_stamp = s(1);
                            header.author = args.get(2).map(str_list).unwrap_or_default();
                            header.organization = args.get(3).map(str_list).unwrap_or_default();
                            header.preprocessor = s(4);
                            header.originating_system = s(5);
                        }
                        "FILE_SCHEMA" => {
                            header.schema = args.first().map(str_list).unwrap_or_default()
                        }
                        _ => {}
                    }
                }
            }
            "DATA" => {
                // optional DATA(name, (schema)) parameter list in edition 3
                if lx.peek() == Some(b'(') {
                    lx.args(&mut it)?;
                }
                lx.expect(b';')?;
                loop {
                    match lx.peek() {
                        Some(b'#') => {}
                        Some(_) => {
                            let k = lx.keyword().to_ascii_uppercase();
                            if k == "ENDSEC" {
                                lx.expect(b';')?;
                                break;
                            }
                            return lx.err(format!("unexpected '{k}' in DATA section"));
                        }
                        None => return lx.err("unexpected end of file in DATA section"),
                    }
                    lx.i += 1;
                    let st = lx.i;
                    while lx.i < data.len() && data[lx.i].is_ascii_digit() {
                        lx.i += 1;
                    }
                    let id: u64 = match std::str::from_utf8(&data[st..lx.i])
                        .ok()
                        .and_then(|t| t.parse().ok())
                    {
                        Some(v) => v,
                        None => return lx.err("bad entity id"),
                    };
                    lx.expect(b'=')?;
                    let ent = if lx.peek() == Some(b'(') {
                        lx.i += 1;
                        let mut recs = Vec::new();
                        loop {
                            if lx.peek() == Some(b')') {
                                lx.i += 1;
                                break;
                            }
                            let name = lx.keyword();
                            if name.is_empty() {
                                return lx.err("bad complex entity");
                            }
                            let ty = it.intern(name);
                            let args = lx.args(&mut it)?;
                            recs.push(Record { ty, args });
                        }
                        Entity::Complex(recs)
                    } else {
                        let name = lx.keyword();
                        if name.is_empty() {
                            return lx.err("missing entity type name");
                        }
                        let ty = it.intern(name);
                        let args = lx.args(&mut it)?;
                        Entity::Simple(Record { ty, args })
                    };
                    lx.expect(b';')?;
                    index.insert(id, entities.len() as u32);
                    ids.push(id);
                    entities.push(ent);
                }
            }
            "END-ISO-10303-21" => break,
            "" if lx.peek().is_none() => break,
            "ANCHOR" | "REFERENCE" | "SIGNATURE" => {
                // edition 3 sections we don't use: skip to ENDSEC
                loop {
                    let k = lx.keyword().to_ascii_uppercase();
                    if k == "ENDSEC" {
                        lx.expect(b';')?;
                        break;
                    }
                    if lx.peek().is_none() {
                        break;
                    }
                    lx.i += 1;
                }
            }
            other => return lx.err(format!("unexpected section keyword '{other}'")),
        }
    }
    Ok(StepFile {
        header,
        names: it.names,
        name_ids: it.ids,
        ids,
        entities,
        index,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn parses_simple_and_complex() {
        let src = b"ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('x'),'2;1');\nFILE_NAME('a.stp','2020',('me'),(''),'pp','sys','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n#1=CARTESIAN_POINT('',(0.,1.E-3,-2.5));\n/* c */ #2 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n#3=MEASURE_REPRESENTATION_ITEM('it''s \\X2\\00E9\\X0\\',LENGTH_MEASURE(5.),#2);\nENDSEC;\nEND-ISO-10303-21;\n";
        let f = parse(src).unwrap();
        assert_eq!(f.len(), 3);
        assert_eq!(f.header.originating_system, "sys");
        match f.get(1).unwrap() {
            Entity::Simple(r) => {
                assert_eq!(f.type_name(r.ty), "CARTESIAN_POINT");
                let l = r.args[1].as_list().unwrap();
                assert_eq!(l[1].as_f64(), Some(1e-3));
            }
            _ => panic!(),
        }
        match f.get(2).unwrap() {
            Entity::Complex(rs) => assert_eq!(rs.len(), 3),
            _ => panic!(),
        }
        match f.get(3).unwrap() {
            Entity::Simple(r) => {
                assert_eq!(r.args[0].as_str(), Some("it's é"));
                assert_eq!(r.args[1].as_f64(), Some(5.0));
            }
            _ => panic!(),
        }
    }
}
