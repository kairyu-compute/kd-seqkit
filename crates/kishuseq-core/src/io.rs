use std::fs::{self, File};
use std::hash::{BuildHasher, Hasher};
use std::io::{self, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::Path;
use std::sync::mpsc::{self, Receiver, SyncSender};
use std::thread::{self, JoinHandle};

use flate2::bufread::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use libdeflater::Decompressor;
use rayon::prelude::*;

pub const CHUNK_SIZE: usize = 256 * 1024;
pub const PLAIN_CHUNK_SIZE: usize = 512 * 1024;
pub const OUT_BUF_SIZE: usize = 512 * 1024;

#[derive(Debug)]
pub enum FastpathError {
    Fallback,
    Runtime(String),
}

impl From<io::Error> for FastpathError {
    fn from(e: io::Error) -> Self {
        FastpathError::Runtime(e.to_string())
    }
}

/// Identity hasher for pre-hashed u128/u64 keys (avoids double hashing in hashbrown).
#[derive(Default)]
pub struct IdentityHasher(u64);

impl Hasher for IdentityHasher {
    #[inline]
    fn finish(&self) -> u64 {
        self.0
    }
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        if bytes.len() >= 8 {
            self.0 = u64::from_ne_bytes(bytes[0..8].try_into().unwrap());
        } else {
            let mut v = 0u64;
            for &b in bytes {
                v = (v << 8) | (b as u64);
            }
            self.0 = v;
        }
    }
    #[inline]
    fn write_u64(&mut self, i: u64) {
        self.0 = i;
    }
    #[inline]
    fn write_u128(&mut self, i: u128) {
        self.0 = (i as u64) ^ ((i >> 64) as u64);
    }
}

#[derive(Clone, Default)]
pub struct IdentityBuildHasher;

impl BuildHasher for IdentityBuildHasher {
    type Hasher = IdentityHasher;
    #[inline]
    fn build_hasher(&self) -> Self::Hasher {
        IdentityHasher(0)
    }
}

pub fn check_same_file(in_path: &str, out_path: &str) -> Result<bool, FastpathError> {
    if in_path == "-" || out_path == "-" {
        return Ok(false);
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        let m1 = match fs::metadata(in_path) {
            Ok(m) => m,
            Err(_) => return Ok(in_path == out_path),
        };
        let m2 = match fs::metadata(out_path) {
            Ok(m) => m,
            Err(_) => return Ok(in_path == out_path),
        };
        Ok(m1.dev() == m2.dev() && m1.ino() == m2.ino())
    }
    #[cfg(not(unix))]
    {
        Ok(in_path == out_path)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DetectedFormat {
    Plain,
    Gzip,
    Bgzf,
    UnsupportedCompressed,
}

fn parse_bgzf_block_size(header: &[u8]) -> Option<usize> {
    if header.len() < 18 {
        return None;
    }
    if header[0] != 0x1f || header[1] != 0x8b || header[2] != 0x08 || (header[3] & 0x04) == 0 {
        return None;
    }
    let xlen = u16::from_le_bytes([header[10], header[11]]) as usize;
    let extra_end = 12 + xlen;
    if header.len() < extra_end {
        return None;
    }
    let mut pos = 12usize;
    while pos + 4 <= extra_end {
        let si1 = header[pos];
        let si2 = header[pos + 1];
        let slen = u16::from_le_bytes([header[pos + 2], header[pos + 3]]) as usize;
        if pos + 4 + slen > extra_end {
            return None;
        }
        if si1 == b'B' && si2 == b'C' && slen == 2 {
            let bsize = u16::from_le_bytes([header[pos + 4], header[pos + 5]]) as usize;
            return Some(bsize + 1);
        }
        pos += 4 + slen;
    }
    None
}

pub fn detect_input_format(path: &str) -> Result<DetectedFormat, FastpathError> {
    if path == "-" {
        return Err(FastpathError::Fallback);
    }
    let lower = path.to_ascii_lowercase();
    if lower.ends_with(".xz")
        || lower.ends_with(".zst")
        || lower.ends_with(".bz2")
        || lower.ends_with(".lz4")
    {
        return Err(FastpathError::Fallback);
    }
    let mut f = File::open(path).map_err(|_| FastpathError::Fallback)?;
    let mut hdr = [0u8; 64];
    let n = f.read(&mut hdr)?;
    if n == 0 {
        return Ok(DetectedFormat::Plain);
    }
    if n >= 2 && hdr[0] == 0x1f && hdr[1] == 0x8b {
        if parse_bgzf_block_size(&hdr[..n]).is_some() {
            return Ok(DetectedFormat::Bgzf);
        }
        return Ok(DetectedFormat::Gzip);
    }
    if n >= 6 && &hdr[0..6] == b"\xfd7zXZ\x00" {
        return Ok(DetectedFormat::UnsupportedCompressed);
    }
    if n >= 4 && hdr[0..4] == [0x28, 0xb5, 0x2f, 0xfd] {
        return Ok(DetectedFormat::UnsupportedCompressed);
    }
    if n >= 3 && &hdr[0..3] == b"BZh" {
        return Ok(DetectedFormat::UnsupportedCompressed);
    }
    if n >= 4 && hdr[0..4] == [0x04, 0x22, 0x4d, 0x18] {
        return Ok(DetectedFormat::UnsupportedCompressed);
    }
    Ok(DetectedFormat::Plain)
}

/// Chunked reader yielding raw uncompressed byte slices.
pub enum FastInput {
    Plain {
        file: File,
        buf: Vec<u8>,
    },
    DirectGzip {
        decoder: MultiGzDecoder<BufReader<File>>,
        buf: Vec<u8>,
    },
    PipelinedGzip {
        rx: Option<Receiver<Result<Vec<u8>, String>>>,
        recycle_tx: Option<SyncSender<Vec<u8>>>,
        current: Option<Vec<u8>>,
        handle: Option<JoinHandle<()>>,
    },
    ParallelBgzf {
        file: File,
        batch_out: Vec<u8>,
        batch_pos: usize,
        eof: bool,
        fallback_gz: Option<MultiGzDecoder<BufReader<File>>>,
        fallback_buf: Vec<u8>,
    },
}

impl FastInput {
    pub fn open(path: &str, allow_pipeline: bool) -> Result<Self, FastpathError> {
        let fmt = detect_input_format(path)?;
        match fmt {
            DetectedFormat::UnsupportedCompressed => Err(FastpathError::Fallback),
            DetectedFormat::Plain => {
                let file = File::open(path).map_err(|_| FastpathError::Fallback)?;
                Ok(FastInput::Plain {
                    file,
                    buf: vec![0u8; PLAIN_CHUNK_SIZE],
                })
            }
            DetectedFormat::Bgzf => {
                let file = File::open(path).map_err(|_| FastpathError::Fallback)?;
                Ok(FastInput::ParallelBgzf {
                    file,
                    batch_out: Vec::new(),
                    batch_pos: 0,
                    eof: false,
                    fallback_gz: None,
                    fallback_buf: Vec::new(),
                })
            }
            DetectedFormat::Gzip => {
                let file = File::open(path).map_err(|_| FastpathError::Fallback)?;
                if !allow_pipeline {
                    let br = BufReader::with_capacity(CHUNK_SIZE, file);
                    Ok(FastInput::DirectGzip {
                        decoder: MultiGzDecoder::new(br),
                        buf: vec![0u8; CHUNK_SIZE],
                    })
                } else {
                    const RING_SLOTS: usize = 4;
                    let (data_tx, data_rx) = mpsc::sync_channel::<Result<Vec<u8>, String>>(RING_SLOTS);
                    let (recycle_tx, recycle_rx) = mpsc::sync_channel::<Vec<u8>>(RING_SLOTS);
                    for _ in 0..RING_SLOTS {
                        let _ = recycle_tx.send(vec![0u8; CHUNK_SIZE]);
                    }
                    let handle = thread::spawn(move || {
                        let br = BufReader::with_capacity(CHUNK_SIZE, file);
                        let mut dec = MultiGzDecoder::new(br);
                        loop {
                            let mut buf = match recycle_rx.recv() {
                                Ok(b) => b,
                                Err(_) => break,
                            };
                            if buf.len() < CHUNK_SIZE {
                                buf.resize(CHUNK_SIZE, 0);
                            }
                            let mut filled = 0usize;
                            let mut hit_eof = false;
                            let mut err_msg: Option<String> = None;
                            while filled < buf.len() {
                                match dec.read(&mut buf[filled..]) {
                                    Ok(0) => {
                                        hit_eof = true;
                                        break;
                                    }
                                    Ok(n) => {
                                        filled += n;
                                        // Yield promptly once we have a solid chunk so consumer never stalls
                                        if filled >= 64 * 1024 {
                                            break;
                                        }
                                    }
                                    Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                                    Err(e) => {
                                        err_msg = Some(e.to_string());
                                        break;
                                    }
                                }
                            }
                            if let Some(msg) = err_msg {
                                let _ = data_tx.send(Err(msg));
                                break;
                            }
                            if filled > 0 {
                                buf.truncate(filled);
                                if data_tx.send(Ok(buf)).is_err() {
                                    break;
                                }
                            }
                            if hit_eof {
                                break;
                            }
                        }
                    });
                    Ok(FastInput::PipelinedGzip {
                        rx: Some(data_rx),
                        recycle_tx: Some(recycle_tx),
                        current: None,
                        handle: Some(handle),
                    })
                }
            }
        }
    }

    /// Returns the next non-empty uncompressed chunk, or `Ok(None)` at EOF.
    pub fn next_chunk(&mut self) -> Result<Option<&[u8]>, FastpathError> {
        match self {
            FastInput::Plain { file, buf } => loop {
                match file.read(buf) {
                    Ok(0) => return Ok(None),
                    Ok(n) => return Ok(Some(&buf[..n])),
                    Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                    Err(e) => return Err(FastpathError::Runtime(e.to_string())),
                }
            },
            FastInput::DirectGzip { decoder, buf } => {
                let mut filled = 0usize;
                while filled < buf.len() {
                    match decoder.read(&mut buf[filled..]) {
                        Ok(0) => break,
                        Ok(n) => {
                            filled += n;
                            if filled >= 64 * 1024 {
                                break;
                            }
                        }
                        Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                        Err(e) => return Err(FastpathError::Runtime(e.to_string())),
                    }
                }
                if filled == 0 {
                    Ok(None)
                } else {
                    Ok(Some(&buf[..filled]))
                }
            }
            FastInput::PipelinedGzip {
                rx,
                recycle_tx,
                current,
                ..
            } => {
                if let Some(prev) = current.take() {
                    if let Some(tx) = recycle_tx.as_ref() {
                        let _ = tx.try_send(prev);
                    }
                }
                let Some(rx_ref) = rx.as_ref() else {
                    return Ok(None);
                };
                match rx_ref.recv() {
                    Ok(Ok(buf)) => {
                        *current = Some(buf);
                        Ok(current.as_deref())
                    }
                    Ok(Err(msg)) => Err(FastpathError::Runtime(msg)),
                    Err(_) => Ok(None),
                }
            }
            FastInput::ParallelBgzf {
                file,
                batch_out,
                batch_pos,
                eof,
                fallback_gz,
                fallback_buf,
            } => {
                if let Some(dec) = fallback_gz.as_mut() {
                    if fallback_buf.is_empty() {
                        fallback_buf.resize(CHUNK_SIZE, 0);
                    }
                    loop {
                        match dec.read(fallback_buf) {
                            Ok(0) => return Ok(None),
                            Ok(n) => return Ok(Some(&fallback_buf[..n])),
                            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                            Err(e) => return Err(FastpathError::Runtime(e.to_string())),
                        }
                    }
                }

                if *batch_pos < batch_out.len() {
                    let slice = &batch_out[*batch_pos..];
                    *batch_pos = batch_out.len();
                    return Ok(Some(slice));
                }
                if *eof {
                    return Ok(None);
                }

                // Read up to 24 BGZF blocks (max ~1.5 MiB uncompressed) and inflate in parallel
                const BATCH_BLOCKS: usize = 24;
                let mut blocks: Vec<(Vec<u8>, usize)> = Vec::with_capacity(BATCH_BLOCKS);
                let mut hit_non_bgzf_offset: Option<u64> = None;

                for _ in 0..BATCH_BLOCKS {
                    let start_off = file.stream_position()?;
                    let mut hdr = [0u8; 18];
                    let mut got = 0usize;
                    while got < 18 {
                        match file.read(&mut hdr[got..]) {
                            Ok(0) => break,
                            Ok(n) => got += n,
                            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                            Err(e) => return Err(FastpathError::Runtime(e.to_string())),
                        }
                    }
                    if got == 0 {
                        *eof = true;
                        break;
                    }
                    if got < 18 {
                        hit_non_bgzf_offset = Some(start_off);
                        break;
                    }
                    let bsize = match parse_bgzf_block_size(&hdr) {
                        Some(s) if s >= 28 && s <= 65536 => s,
                        _ => {
                            hit_non_bgzf_offset = Some(start_off);
                            break;
                        }
                    };
                    let mut blk = vec![0u8; bsize];
                    blk[..18].copy_from_slice(&hdr);
                    if let Err(_) = file.read_exact(&mut blk[18..]) {
                        hit_non_bgzf_offset = Some(start_off);
                        break;
                    }
                    let isize_val =
                        u32::from_le_bytes([blk[bsize - 4], blk[bsize - 3], blk[bsize - 2], blk[bsize - 1]])
                            as usize;
                    if isize_val > 65536 {
                        hit_non_bgzf_offset = Some(start_off);
                        break;
                    }
                    if isize_val > 0 {
                        blocks.push((blk, isize_val));
                    }
                }

                if let Some(off) = hit_non_bgzf_offset {
                    file.seek(SeekFrom::Start(off))?;
                    let cloned = file.try_clone()?;
                    *fallback_gz = Some(MultiGzDecoder::new(BufReader::with_capacity(CHUNK_SIZE, cloned)));
                }

                if blocks.is_empty() {
                    if let Some(dec) = fallback_gz.as_mut() {
                        if fallback_buf.is_empty() {
                            fallback_buf.resize(CHUNK_SIZE, 0);
                        }
                        loop {
                            match dec.read(fallback_buf) {
                                Ok(0) => return Ok(None),
                                Ok(n) => return Ok(Some(&fallback_buf[..n])),
                                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                                Err(e) => return Err(FastpathError::Runtime(e.to_string())),
                            }
                        }
                    }
                    return Ok(None);
                }

                let results: Result<Vec<Vec<u8>>, String> = if blocks.len() >= 4 {
                    blocks
                        .into_par_iter()
                        .map(|(blk, isize_val)| {
                            let mut dec = Decompressor::new();
                            let mut out = vec![0u8; isize_val];
                            let n = dec
                                .gzip_decompress(&blk, &mut out)
                                .map_err(|e| format!("bgzf decompress error: {:?}", e))?;
                            out.truncate(n);
                            Ok(out)
                        })
                        .collect()
                } else {
                    let mut dec = Decompressor::new();
                    blocks
                        .into_iter()
                        .map(|(blk, isize_val)| {
                            let mut out = vec![0u8; isize_val];
                            let n = dec
                                .gzip_decompress(&blk, &mut out)
                                .map_err(|e| format!("bgzf decompress error: {:?}", e))?;
                            out.truncate(n);
                            Ok(out)
                        })
                        .collect()
                };

                let parts = results.map_err(FastpathError::Runtime)?;
                let total: usize = parts.iter().map(|p| p.len()).sum();
                batch_out.clear();
                batch_out.reserve(total);
                for p in parts {
                    batch_out.extend_from_slice(&p);
                }
                *batch_pos = batch_out.len();
                Ok(Some(&batch_out[..]))
            }
        }
    }
}

impl Drop for FastInput {
    fn drop(&mut self) {
        if let FastInput::PipelinedGzip {
            rx,
            recycle_tx,
            current,
            handle,
        } = self
        {
            current.take();
            rx.take();
            recycle_tx.take();
            if let Some(h) = handle.take() {
                let _ = h.join();
            }
        }
    }
}

pub enum OutputWriter {
    Stdout(BufWriter<io::Stdout>),
    Plain(BufWriter<File>),
    Gzip(BufWriter<GzEncoder<File>>),
}

impl OutputWriter {
    pub fn open(out_file: &str, compress_level: i32) -> Result<Self, FastpathError> {
        if out_file == "-" {
            return Ok(OutputWriter::Stdout(BufWriter::with_capacity(
                OUT_BUF_SIZE,
                io::stdout(),
            )));
        }
        let lower = out_file.to_ascii_lowercase();
        if lower.ends_with(".xz")
            || lower.ends_with(".zst")
            || lower.ends_with(".bz2")
            || lower.ends_with(".lz4")
        {
            return Err(FastpathError::Fallback);
        }
        let p = Path::new(out_file);
        if let Some(parent) = p.parent() {
            if !parent.as_os_str().is_empty() && !parent.exists() {
                fs::create_dir_all(parent)?;
            }
        }
        let file = File::create(p)?;
        if lower.ends_with(".gz") {
            let lvl = if compress_level == -1 { 5 } else { compress_level };
            if !(1..=9).contains(&lvl) {
                return Err(FastpathError::Fallback);
            }
            let enc = GzEncoder::new(file, Compression::new(lvl as u32));
            Ok(OutputWriter::Gzip(BufWriter::with_capacity(OUT_BUF_SIZE, enc)))
        } else {
            Ok(OutputWriter::Plain(BufWriter::with_capacity(
                OUT_BUF_SIZE,
                file,
            )))
        }
    }

    pub fn finish(self) -> Result<(), FastpathError> {
        match self {
            OutputWriter::Stdout(mut w) => {
                w.flush()?;
                Ok(())
            }
            OutputWriter::Plain(mut w) => {
                w.flush()?;
                Ok(())
            }
            OutputWriter::Gzip(mut w) => {
                w.flush()?;
                let enc = w.into_inner().map_err(|e| FastpathError::Runtime(e.to_string()))?;
                enc.finish()?;
                Ok(())
            }
        }
    }
}

impl Write for OutputWriter {
    #[inline]
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            OutputWriter::Stdout(w) => w.write(buf),
            OutputWriter::Plain(w) => w.write(buf),
            OutputWriter::Gzip(w) => w.write(buf),
        }
    }

    #[inline]
    fn write_all(&mut self, buf: &[u8]) -> io::Result<()> {
        match self {
            OutputWriter::Stdout(w) => w.write_all(buf),
            OutputWriter::Plain(w) => w.write_all(buf),
            OutputWriter::Gzip(w) => w.write_all(buf),
        }
    }

    #[inline]
    fn flush(&mut self) -> io::Result<()> {
        match self {
            OutputWriter::Stdout(w) => w.flush(),
            OutputWriter::Plain(w) => w.flush(),
            OutputWriter::Gzip(w) => w.flush(),
        }
    }
}
