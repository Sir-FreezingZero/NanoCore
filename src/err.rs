//! Structured errors. Every fallible kernel call returns either a valid result or an
//! `Error` carrying a stable numeric code, the offending entity (a shape reference or
//! geometry index, or NONE) and one numeric detail (a gap size, an index, a parameter).
//! Human-readable messages live in the JS glue (`js/nano.js`, ERRORS table) to keep
//! strings out of the wasm binary. Codes are part of the stable API: never renumber.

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

pub const NONE: u32 = u32::MAX;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Error {
    pub code: Code,
    pub entity: u32,
    pub info: f64,
}

impl Error {
    #[inline]
    pub fn new(code: Code, entity: u32, info: f64) -> Error {
        Error { code, entity, info }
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
    Err(Error { code, entity, info })
}

/// Where the last `fail` was called (diagnostics, feature "debug" only).
#[cfg(feature = "debug")]
pub static mut LOC: (u32, u32) = (0, 0);

pub type R<T> = Result<T, Error>;
