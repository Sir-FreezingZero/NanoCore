//! Structured errors. Every fallible kernel call returns either a valid result or an
//! `Error` carrying a stable numeric code, the offending entity (a shape reference or
//! geometry index, or NONE) and one numeric detail (a gap size, an index, a parameter).
//! Human-readable messages live in the JS glue (`js/nano.js`, ERRORS table) to keep
//! strings out of the wasm binary. Codes are part of the stable API: never renumber.

use core::num::NonZeroU64;

#[repr(u16)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Code {
    Ok = 0,
    /// An argument is out of range, NaN, or otherwise malformed. info = argument index.
    InvalidArg = 1,
    /// A handle does not refer to a live entity. entity = the handle.
    InvalidHandle = 2,
    /// A handle refers to the wrong kind of entity (e.g. a face where an edge is needed).
    WrongKind = 3,
    /// Geometry is degenerate (zero length/area/radius). info = the measured size.
    Degenerate = 4,
    /// A wire or shell that must be closed is open. info = gap size where known.
    NotClosed = 5,
    /// Topology is non-manifold where a manifold is required. entity = the edge.
    NotManifold = 6,
    /// Self-intersection detected. entity = one of the entities involved.
    SelfIntersect = 7,
    /// Operands do not intersect where an intersection is required.
    NoIntersection = 8,
    /// A tolerance rule is violated. info = the offending distance.
    Tolerance = 9,
    /// The memory cap would be exceeded. info = bytes requested.
    OutOfMemory = 10,
    /// Valid input that this kernel does not handle yet. info = sub-reason.
    Unsupported = 11,
    /// An iterative algorithm did not converge within its bounds.
    NotConverged = 12,
    /// Parse error in an imported file. info = byte offset or line.
    Parse = 13,
    /// Topology is inconsistent (bad references, disconnected wire, ...). entity = where.
    Topology = 14,
    /// Geometry is inconsistent (e.g. vertex not on its curve). info = distance.
    Geometry = 15,
    /// Orientation is inconsistent. entity = the edge where it was detected.
    Orientation = 16,
    /// Internal invariant failed; a bug. info = site id.
    Internal = 17,
    /// A work bound (recursion depth or iteration budget) was reached.
    Limit = 18,
}

const CODES: [Code; 19] = [Code::Ok, Code::InvalidArg, Code::InvalidHandle, Code::WrongKind, Code::Degenerate, Code::NotClosed, Code::NotManifold, Code::SelfIntersect, Code::NoIntersection, Code::Tolerance, Code::OutOfMemory, Code::Unsupported, Code::NotConverged, Code::Parse, Code::Topology, Code::Geometry, Code::Orientation, Code::Internal, Code::Limit];

pub const NONE: u32 = u32::MAX;

/// An error packed in one non-zero word, so that results stay small and passing one on is
/// one load and one store: from the top, the detail as an f32 less its 5 lowest bits (five
/// digits; whole numbers exact to 262,144), the code (5 bits), the entity (32 bits).
#[derive(Clone, Copy, PartialEq, Eq)]
pub struct Error(NonZeroU64);

impl Error {
    #[inline(never)]
    pub fn new(code: Code, entity: u32, info: f64) -> Error {
        let w = (((info as f32).to_bits() >> 5) as u64) << 37 | (code as u64) << 32 | entity as u64;
        Error(NonZeroU64::new(w).unwrap_or(NonZeroU64::MIN))
    }
    pub fn code(self) -> Code {
        CODES[(self.0.get() >> 32) as usize % 32 % CODES.len()]
    }
    pub fn entity(self) -> u32 {
        self.0.get() as u32
    }
    pub fn info(self) -> f64 {
        f32::from_bits((self.0.get() >> 37) as u32 * 32) as f64
    }
}
impl core::fmt::Debug for Error {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(f, "Error {{ code: {:?}, entity: {}, info: {} }}", self.code(), self.entity(), self.info())
    }
}

/// Short constructor: `fail(Code::X, entity, info)`.
#[inline]
#[cfg_attr(feature = "debug", track_caller)]
pub fn fail<T>(code: Code, entity: u32, info: f64) -> Result<T, Error> {
    #[cfg(feature = "debug")]
    unsafe {
        let l = core::panic::Location::caller();
        LOC = (l.line(), l.file().len() as u32 * 1000 + l.file().as_bytes()[4] as u32);
    }
    Err(Error::new(code, entity, info))
}

/// Where the last `fail` was called (diagnostics, feature "debug" only).
#[cfg(feature = "debug")]
pub static mut LOC: (u32, u32) = (0, 0);

pub type R<T> = Result<T, Error>;

/// Not for this method: the caller goes on to a more general one, so the error itself is
/// never shown.
#[inline]
#[cfg_attr(feature = "debug", track_caller)]
pub fn decline<T>() -> R<T> {
    #[cfg(feature = "debug")]
    return fail(Code::Unsupported, NONE, 0.0);
    #[cfg(not(feature = "debug"))]
    Err(DECLINED)
}

#[cfg(not(feature = "debug"))]
const DECLINED: Error = match NonZeroU64::new((Code::Unsupported as u64) << 32 | NONE as u64) {
    Some(w) => Error(w),
    None => unreachable!(),
};

/// The value, or `decline`.
#[inline]
#[cfg_attr(feature = "debug", track_caller)]
pub fn or_decline<T>(x: Option<T>) -> R<T> {
    match x {
        Some(x) => Ok(x),
        None => decline(),
    }
}
