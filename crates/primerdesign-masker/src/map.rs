//! The single `unsafe` wrapper of the workspace: a read-only memory map.

use std::fs::File;
use std::io;

use memmap2::Mmap;

/// Maps `file` read-only.
///
/// The map is only sound while nobody truncates or rewrites the file in place:
/// that is a property of the filesystem which no process can enforce portably.
/// [`crate::write_list`] therefore never rewrites a list in place, it renames a
/// complete new file over the old one.
pub(crate) fn map(file: &File) -> io::Result<Mmap> {
    // SAFETY: the mapping is read-only and only ever read as plain bytes, for
    // which every bit pattern is valid. Concurrent modification of the file by
    // another process is the documented precondition above.
    unsafe { Mmap::map(file) }
}
