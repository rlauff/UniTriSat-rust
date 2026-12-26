//! `--print-triangulations`: one JSON line per completed polytope,
//!
//! ```text
//! {"index":1,"status":"ok","points":[[0,0],[1,0],[0,1],[1,1]],"triangulations":[[[0,1,2],[1,2,3]],[[0,1,3],[0,2,3]]]}
//! ```
//!
//! `index` is the one-based input index (lines follow completion order with
//! `--parallel`), `status` the row status, `points` the lattice points in the
//! input coordinates, and each triangulation a list of simplices given by
//! zero-based indices into `points`. A job's targets are collected while it
//! runs, in memory up to a bound and then in an anonymous temporary file, and
//! its line is written when it completes, so lines of concurrent jobs never
//! interleave and an interrupted job writes nothing.

use crate::{
    cli::CliError,
    job::{Status, Target},
};
use std::{
    fs::{self, File, OpenOptions},
    io::{self, BufWriter, Read as _, Seek as _, SeekFrom, Write},
    mem,
    path::{Component, Path, PathBuf},
    sync::{Mutex, PoisonError},
};
use unitrisat::Matrix;

/// `path` made absolute and lexically normalized: `.` components dropped and
/// `..` applied to the preceding component, without consulting the file
/// system, so that it works for files that do not exist yet.
fn lexical_absolute(path: &Path) -> io::Result<PathBuf> {
    let mut normal = PathBuf::new();
    for component in std::path::absolute(path)?.components() {
        match component {
            Component::CurDir => {}
            Component::ParentDir => {
                normal.pop();
            }
            other => normal.push(other),
        }
    }
    Ok(normal)
}

/// `path` as [`lexical_absolute`], with its parent directory resolved
/// through symbolic links if it exists (macOS's `/var` is a link to
/// `/private/var`, for one), so that two names of a file that does not
/// exist yet compare equal.
fn comparable(path: &Path) -> io::Result<PathBuf> {
    let name = lexical_absolute(path)?;
    if let (Some(parent), Some(file)) = (name.parent(), name.file_name())
        && let Ok(parent) = fs::canonicalize(parent)
    {
        return Ok(parent.join(file));
    }
    Ok(name)
}

/// Collected bytes kept in memory before spilling to a temporary file.
const MEMORY_LIMIT: usize = 1 << 20;

/// The destination of the triangulation lines.
pub(crate) struct Printer {
    /// The `--out` file; standard output if none.
    file: Option<(BufWriter<File>, PathBuf)>,
}

impl Printer {
    /// Standard output.
    pub(crate) fn stdout() -> Self {
        Self { file: None }
    }

    /// The file at `path`: truncated for a new run, appended to when
    /// `resume` (after dropping a torn last line). It must not be any of
    /// `protected` (input, snapshot and checkpoint).
    pub(crate) fn open(path: &Path, resume: bool, protected: &[&Path]) -> Result<Self, CliError> {
        let invalid =
            |message: String| CliError::Resume(crate::resume::ResumeError::Invalid(message));
        let failed = |source| CliError::OutFile {
            path: path.to_owned(),
            source,
        };
        let shown = crate::message::shown(path);
        if path.is_dir() {
            return Err(invalid(format!(
                "--out must name a file, but {shown} is a directory"
            )));
        }
        let refused = |other: &Path| {
            let what = if protected.first() == Some(&other) {
                "input"
            } else {
                "input or checkpoint"
            };
            invalid(format!(
                "--out must not be the {what} file {}",
                crate::message::shown(other)
            ))
        };
        // By name first: the checkpoint, for one, exists only after an
        // interrupt, and would then replace the lines written so far.
        let name = comparable(path)?;
        for other in protected {
            if comparable(other)? == name {
                return Err(refused(other));
            }
        }
        // Then links and other names of the same file.
        if path.exists() {
            for other in protected {
                if other.exists() && same_file::is_same_file(path, other)? {
                    return Err(refused(other));
                }
            }
        }
        let file = if resume {
            // Not in append mode: Windows refuses to shorten such a file.
            let mut file = OpenOptions::new()
                .read(true)
                .write(true)
                .create(true)
                .truncate(false)
                .open(path)
                .map_err(failed)?;
            drop_torn_line(&mut file).map_err(failed)?;
            file.seek(SeekFrom::End(0)).map_err(failed)?;
            file
        } else {
            File::create(path).map_err(failed)?
        };
        Ok(Self {
            file: Some((BufWriter::new(file), path.to_owned())),
        })
    }

    /// Whether lines go to standard output.
    pub(crate) fn is_stdout(&self) -> bool {
        self.file.is_none()
    }

    /// Writes and flushes the line of polytope `index` to the file, or to
    /// `stdout` if there is none.
    pub(crate) fn write(
        &mut self,
        stdout: &mut dyn Write,
        index: u64,
        status: Status,
        points: &Matrix,
        triangulations: Collected,
    ) -> Result<(), CliError> {
        match &mut self.file {
            Some((file, path)) => {
                write_line(file, index, status, points, triangulations).map_err(|source| {
                    CliError::OutFile {
                        path: path.clone(),
                        source,
                    }
                })
            }
            None => Ok(write_line(stdout, index, status, points, triangulations)?),
        }
    }
}

fn write_line(
    out: &mut dyn Write,
    index: u64,
    status: Status,
    points: &Matrix,
    triangulations: Collected,
) -> io::Result<()> {
    write!(
        out,
        "{{\"index\":{index},\"status\":\"{}\",\"points\":",
        status.as_str()
    )?;
    // The nested-array line of the input files, without its LF.
    let mut nested = Vec::new();
    points.write_nested(&mut nested)?;
    out.write_all(nested.trim_ascii_end())?;
    out.write_all(b",\"triangulations\":[")?;
    match triangulations {
        Collected::Memory(bytes) => out.write_all(&bytes)?,
        Collected::File(mut file) => {
            io::copy(&mut file, out)?;
        }
    }
    out.write_all(b"]}\n")?;
    out.flush()
}

/// Truncates `file` after its last LF: a line torn by an earlier failed write
/// would otherwise corrupt the next line appended.
fn drop_torn_line(file: &mut File) -> io::Result<()> {
    let mut end = file.metadata()?.len();
    let mut block = [0_u8; 64 * 1024];
    while end > 0 {
        let size = end.min(block.len() as u64);
        let start = end.saturating_sub(size);
        file.seek(SeekFrom::Start(start))?;
        let chunk = block
            .get_mut(..usize::try_from(size).unwrap_or(0))
            .ok_or_else(|| io::Error::other("invalid read size"))?;
        file.read_exact(chunk)?;
        if let Some(last) = chunk.iter().rposition(|&byte| byte == b'\n') {
            end = start.saturating_add(last as u64).saturating_add(1);
            break;
        }
        end = start;
    }
    if end != file.metadata()?.len() {
        file.set_len(end)?;
    }
    Ok(())
}

/// The comma-separated JSON triangulations of one job.
pub(crate) enum Collected {
    /// Small enough to stay in memory.
    Memory(Vec<u8>),
    /// Spilled to an anonymous temporary file, positioned at its start.
    File(File),
}

/// Collects the targets of one job from [`crate::job::run_streaming`].
pub(crate) struct Collector {
    state: Mutex<Buffer>,
}

#[derive(Default)]
struct Buffer {
    memory: Vec<u8>,
    spill: Option<BufWriter<File>>,
    count: u64,
    error: Option<io::Error>,
}

impl Buffer {
    fn append(&mut self, bytes: &[u8]) -> io::Result<()> {
        if self.spill.is_none() && self.memory.len().saturating_add(bytes.len()) > MEMORY_LIMIT {
            let mut spill = BufWriter::new(tempfile::tempfile()?);
            spill.write_all(&mem::take(&mut self.memory))?;
            self.spill = Some(spill);
        }
        match &mut self.spill {
            Some(spill) => spill.write_all(bytes),
            None => {
                self.memory.extend_from_slice(bytes);
                Ok(())
            }
        }
    }
}

impl Collector {
    pub(crate) fn new() -> Self {
        Self {
            state: Mutex::default(),
        }
    }

    /// Appends `target`; `false` (stop the search) after a write error.
    pub(crate) fn push(&self, target: Target<'_>) -> bool {
        let mut json = Vec::with_capacity(64);
        json.push(b'[');
        for (k, simplex) in target.point_indices().enumerate() {
            if k > 0 {
                json.push(b',');
            }
            json.push(b'[');
            for (i, point) in simplex.iter().enumerate() {
                if i > 0 {
                    json.push(b',');
                }
                json.extend_from_slice(point.to_string().as_bytes());
            }
            json.push(b']');
        }
        json.push(b']');
        let mut state = self.state.lock().unwrap_or_else(PoisonError::into_inner);
        if state.error.is_some() {
            return false;
        }
        let separator: &[u8] = if state.count > 0 { b"," } else { b"" };
        let written = state.append(separator).and_then(|()| state.append(&json));
        match written {
            Ok(()) => {
                state.count = state.count.saturating_add(1);
                true
            }
            Err(error) => {
                state.error = Some(error);
                false
            }
        }
    }

    /// The write error that stopped the search, if any.
    pub(crate) fn take_error(&self) -> Option<io::Error> {
        self.state
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .error
            .take()
    }

    /// The collected triangulations, or the first write error.
    pub(crate) fn finish(self) -> io::Result<Collected> {
        let state = self
            .state
            .into_inner()
            .unwrap_or_else(PoisonError::into_inner);
        if let Some(error) = state.error {
            return Err(error);
        }
        match state.spill {
            None => Ok(Collected::Memory(state.memory)),
            Some(spill) => {
                let mut file = spill.into_inner().map_err(io::IntoInnerError::into_error)?;
                file.seek(SeekFrom::Start(0))?;
                Ok(Collected::File(file))
            }
        }
    }
}

#[cfg(test)]
mod tests;
