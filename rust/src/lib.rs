//! genomebrowser_rs: compiled hot paths of GenomeBrowser. The Python code keeps its
//! own implementation of everything here and uses this module when it is built.

mod bam;
mod bgzf;
mod index;
mod pack;
mod paint;

use std::sync::{Arc, Mutex};

use numpy::{IntoPyArray, PyArray1, PyArray2, PyArrayMethods, PyReadonlyArray1,
            PyReadwriteArray1};
use pyo3::exceptions::{PyKeyError, PyOSError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyList, PyString, PyTuple};

use bam::{Aux, Header, Rec};

fn io_err(e: std::io::Error) -> PyErr {
    PyOSError::new_err(e.to_string())
}

/// Run file work without the GIL. A panic (a damaged file the checks did not catch)
/// comes back as an ordinary OSError, so GenomeBrowser reads the file with pysam instead.
fn off_gil<T: Send>(py: Python<'_>, reader: &Mutex<bam::Reader>,
                    f: impl FnOnce(&mut bam::Reader) -> std::io::Result<T> + Send)
                    -> PyResult<T> {
    py.detach(|| {
        let mut r = reader.lock().unwrap_or_else(|p| p.into_inner());
        match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| f(&mut r))) {
            Ok(v) => v,
            Err(_) => Err(std::io::Error::new(std::io::ErrorKind::InvalidData,
                                              "the BAM file could not be read")),
        }
    }).map_err(io_err)
}

/// One BAM record with the part of pysam's ``AlignedSegment`` that GenomeBrowser reads.
#[pyclass(frozen, module = "genomebrowser_rs")]
pub struct Record {
    data: Box<[u8]>,
    header: Arc<Header>,
}

impl Record {
    #[inline]
    fn rec(&self) -> Rec<'_> {
        Rec(&self.data)
    }
}

fn aux_to_py<'py>(py: Python<'py>, v: &Aux) -> PyResult<Bound<'py, PyAny>> {
    Ok(match v {
        Aux::Char(c) => PyString::new(py, &(*c as char).to_string()).into_any(),
        Aux::Int(i) => i.into_pyobject(py)?.into_any(),
        Aux::Float(f) => (*f as f64).into_pyobject(py)?.into_any(),
        Aux::Str(s) | Aux::Hex(s) => PyString::new(py, &String::from_utf8_lossy(s)).into_any(),
        Aux::B(sub, raw) => {
            // as pysam: an array.array of the values
            let code = match sub {
                b'c' => "b",
                b'C' => "B",
                b's' => "h",
                b'S' => "H",
                b'i' => "i",
                b'I' => "I",
                _ => "f",
            };
            let arr = py.import("array")?.getattr("array")?.call1((code,))?;
            arr.call_method1("frombytes", (PyBytes::new(py, raw),))?;
            if cfg!(target_endian = "big") {
                arr.call_method0("byteswap")?;
            }
            arr
        }
    })
}

#[pymethods]
impl Record {
    #[getter]
    fn reference_start(&self) -> i64 { self.rec().pos() }
    #[getter]
    fn reference_end(&self) -> Option<i64> {
        let r = self.rec();
        if r.flag() & 4 != 0 || r.n_cigar() == 0 { None } else { Some(r.pos() + r.ref_len()) }
    }
    #[getter]
    fn reference_id(&self) -> i32 { self.rec().tid() }
    #[getter]
    fn reference_name(&self) -> Option<String> {
        let t = self.rec().tid();
        if t < 0 { None } else { self.header.names.get(t as usize).cloned() }
    }
    #[getter]
    fn flag(&self) -> u16 { self.rec().flag() }
    #[getter]
    fn mapping_quality(&self) -> u8 { self.rec().mapq() }
    #[getter]
    fn query_name(&self) -> String { String::from_utf8_lossy(self.rec().name()).into_owned() }
    #[getter]
    fn query_length(&self) -> usize { self.rec().l_seq() }
    #[getter]
    fn is_reverse(&self) -> bool { self.rec().flag() & 0x10 != 0 }
    #[getter]
    fn is_unmapped(&self) -> bool { self.rec().flag() & 0x4 != 0 }
    #[getter]
    fn is_paired(&self) -> bool { self.rec().flag() & 0x1 != 0 }
    #[getter]
    fn is_proper_pair(&self) -> bool { self.rec().flag() & 0x2 != 0 }
    #[getter]
    fn is_secondary(&self) -> bool { self.rec().flag() & 0x100 != 0 }
    #[getter]
    fn is_supplementary(&self) -> bool { self.rec().flag() & 0x800 != 0 }
    #[getter]
    fn is_duplicate(&self) -> bool { self.rec().flag() & 0x400 != 0 }
    #[getter]
    fn is_qcfail(&self) -> bool { self.rec().flag() & 0x200 != 0 }
    #[getter]
    fn is_read1(&self) -> bool { self.rec().flag() & 0x40 != 0 }
    #[getter]
    fn is_read2(&self) -> bool { self.rec().flag() & 0x80 != 0 }
    #[getter]
    fn mate_is_reverse(&self) -> bool { self.rec().flag() & 0x20 != 0 }
    #[getter]
    fn mate_is_unmapped(&self) -> bool { self.rec().flag() & 0x8 != 0 }
    #[getter]
    fn next_reference_id(&self) -> i32 { self.rec().next_tid() }
    #[getter]
    fn next_reference_start(&self) -> i64 { self.rec().next_pos() }
    #[getter]
    fn next_reference_name(&self) -> Option<String> {
        let t = self.rec().next_tid();
        if t < 0 { None } else { self.header.names.get(t as usize).cloned() }
    }
    #[getter]
    fn template_length(&self) -> i64 { self.rec().tlen() }
    #[getter]
    fn cigartuples(&self) -> Option<Vec<(u8, u32)>> {
        let c = self.rec().cigar();
        if c.is_empty() { None } else { Some(c) }
    }
    #[getter]
    fn cigarstring(&self) -> Option<String> {
        let c = self.rec().cigar();
        if c.is_empty() {
            return None;
        }
        let mut s = String::new();
        for (op, n) in c {
            s.push_str(&n.to_string());
            s.push(*b"MIDNSHP=XB".get(op as usize).unwrap_or(&b'?') as char);
        }
        Some(s)
    }
    fn get_blocks(&self) -> Vec<(i64, i64)> {
        let mut out = Vec::new();
        self.rec().blocks(&mut out);
        out
    }
    #[getter]
    fn query_sequence(&self) -> Option<String> {
        let r = self.rec();
        if r.l_seq() == 0 {
            return None;
        }
        Some(unsafe { String::from_utf8_unchecked(r.seq_bytes()) })
    }
    /// Base qualities (phred), indexable by query offset, or None.
    #[getter]
    fn query_qualities<'py>(&self, py: Python<'py>) -> Option<Bound<'py, PyBytes>> {
        self.rec().qual().map(|q| PyBytes::new(py, q))
    }
    fn has_tag(&self, tag: &str) -> bool {
        let t = tag.as_bytes();
        t.len() == 2 && self.rec().aux_find(&[t[0], t[1]]).is_some()
    }
    fn get_tag<'py>(&self, py: Python<'py>, tag: &str) -> PyResult<Bound<'py, PyAny>> {
        let t = tag.as_bytes();
        if t.len() == 2 {
            if let Some(v) = self.rec().aux_find(&[t[0], t[1]]) {
                return aux_to_py(py, &v);
            }
        }
        Err(PyKeyError::new_err(format!("tag '{tag}' not present")))
    }
    fn get_tags<'py>(&self, py: Python<'py>) -> PyResult<Vec<(String, Bound<'py, PyAny>)>> {
        let mut out = Vec::new();
        for (t, v) in self.rec().aux() {
            out.push((String::from_utf8_lossy(&t).into_owned(), aux_to_py(py, &v)?));
        }
        Ok(out)
    }
}

/// An indexed BAM file. One handle is used by one thread at a time.
#[pyclass(module = "genomebrowser_rs")]
pub struct BamFile {
    inner: Mutex<bam::Reader>,
    header: Arc<Header>,
}

#[pymethods]
impl BamFile {
    #[new]
    fn new(path: &str, index_path: &str) -> PyResult<Self> {
        let r = std::panic::catch_unwind(|| bam::Reader::open(path, index_path))
            .unwrap_or_else(|_| Err(std::io::Error::new(std::io::ErrorKind::InvalidData,
                                                        "the BAM file could not be opened")))
            .map_err(io_err)?;
        let header = r.header.clone();
        Ok(BamFile { inner: Mutex::new(r), header })
    }
    #[getter]
    fn references(&self) -> Vec<String> { self.header.names.clone() }
    #[getter]
    fn lengths(&self) -> Vec<i64> { self.header.lengths.clone() }

    fn tid(&self, name: &str) -> PyResult<usize> {
        self.header.names.iter().position(|n| n == name)
            .ok_or_else(|| PyValueError::new_err(format!("unknown sequence {name}")))
    }

    /// (records, starts, ends, flags, mapqs (int64 arrays), reads scanned, truncated) of the reads
    /// starting in [s, e). The file is read and sampled without holding the GIL.
    #[pyo3(signature = (name, s, e, step, cap, limit))]
    fn decode_tile<'py>(&self, py: Python<'py>, name: &str, s: i64, e: i64, step: i64,
                        cap: u32, limit: usize) -> PyResult<Bound<'py, PyTuple>> {
        let tid = self.tid(name)?;
        let tile = off_gil(py, &self.inner,
                           |r| r.decode_tile(tid, s, e, step.max(1), cap, limit))?;
        let n = tile.kept.len();
        let mut starts = Vec::with_capacity(n);
        let mut ends = Vec::with_capacity(n);
        let mut flags = Vec::with_capacity(n);
        let mut mapqs = Vec::with_capacity(n);
        let recs = PyList::empty(py);
        for k in tile.kept {
            starts.push(k.start);
            ends.push(k.end);
            flags.push(k.flag as i64);
            mapqs.push(k.mapq as i64);
            recs.append(Py::new(py, Record { data: k.data, header: self.header.clone() })?)?;
        }
        PyTuple::new(py, [
            recs.into_any(),
            starts.into_pyarray(py).into_any(),
            ends.into_pyarray(py).into_any(),
            flags.into_pyarray(py).into_any(),
            mapqs.into_pyarray(py).into_any(),
            tile.scanned.into_pyobject(py)?.into_any(),
            pyo3::types::PyBool::new(py, tile.truncated).to_owned().into_any(),
        ])
    }

    /// (reads counted, first start or -1, last start) of the reads starting in [s, e),
    /// stopping after `stop` reads.
    fn probe(&self, py: Python<'_>, name: &str, s: i64, e: i64, stop: u64)
             -> PyResult<(u64, i64, i64)> {
        let tid = self.tid(name)?;
        off_gil(py, &self.inner, |r| r.probe(tid, s, e, stop))
    }

    /// (depth sums per bin, junction rows (start, end, +, -, ?)) of [start, end).
    fn coverage_scan<'py>(&self, py: Python<'py>, name: &str, length: i64, start: i64,
                          end: i64, bin_size: i64, skip_flags: u16)
                          -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray2<i64>>)> {
        let tid = self.tid(name)?;
        let scan = off_gil(py, &self.inner, |r| {
            r.coverage_scan(tid, length, start, end, bin_size.max(1), skip_flags)
        })?;
        let rows = scan.junctions.len();
        let flat: Vec<i64> = scan.junctions.into_iter().flatten().collect();
        let j = flat.into_pyarray(py).reshape([rows, 5])?;
        Ok((scan.sums.into_pyarray(py), j))
    }
}

#[pyfunction]
#[pyo3(signature = (starts, ends, gap = 2))]
fn pack_rows(starts: PyReadonlyArray1<i64>, ends: PyReadonlyArray1<i64>, gap: i64)
             -> PyResult<(Vec<i64>, i64)> {
    Ok(pack::pack_rows(starts.as_slice()?, ends.as_slice()?, gap))
}

/// Rows for reads right of the rows in use: (rows, last_end, first_start).
#[pyfunction]
#[pyo3(signature = (starts, ends, last_end, first_start, gap = 2))]
fn pack_right(starts: PyReadonlyArray1<i64>, ends: PyReadonlyArray1<i64>,
              mut last_end: Vec<i64>, mut first_start: Vec<i64>, gap: i64)
              -> PyResult<(Vec<i64>, Vec<i64>, Vec<i64>)> {
    let rows = pack::pack_right(starts.as_slice()?, ends.as_slice()?, &mut last_end,
                                &mut first_start, gap);
    Ok((rows, last_end, first_start))
}

#[pyfunction]
#[pyo3(signature = (starts, ends, last_end, first_start, gap = 2))]
fn pack_left(starts: PyReadonlyArray1<i64>, ends: PyReadonlyArray1<i64>,
             mut last_end: Vec<i64>, mut first_start: Vec<i64>, gap: i64)
             -> PyResult<(Vec<i64>, Vec<i64>, Vec<i64>)> {
    let rows = pack::pack_left(starts.as_slice()?, ends.as_slice()?, &mut last_end,
                               &mut first_start, gap);
    Ok((rows, last_end, first_start))
}

/// Differences from the reference of each record: a list of
/// ([(position, base, query offset), ...] sorted, [positions]) per record.
/// `reference` is the upper-case reference as bytes (uint8 array).
#[pyfunction]
fn mismatches<'py>(py: Python<'py>, records: Vec<PyRef<'py, Record>>,
                   reference: PyReadonlyArray1<u8>) -> PyResult<Bound<'py, PyList>> {
    let refb = reference.as_slice()?;
    let n_ref = refb.len() as i64;
    let bases: Vec<Bound<'py, PyString>> =
        (0..=255u8).map(|c| PyString::intern(py, &(c as char).to_string())).collect();
    let out = PyList::empty(py);
    let mut hits: Vec<(i64, u8, i64)> = Vec::new();
    for r in &records {
        let rec = r.rec();
        hits.clear();
        let n_q = rec.l_seq() as i64;
        if n_q > 0 {
            // blocks as cigar_layout: runs of M/=/X on the reference with query offsets
            let (mut rp, mut q) = (rec.pos(), 0i64);
            for (op, l) in rec.cigar() {
                let l = l as i64;
                match op {
                    0 | 7 | 8 => {
                        let n = ((rp + l).min(n_ref) - rp).min(n_q - q);
                        for j in 0..n.max(0) {
                            let qb = rec.base((q + j) as usize).to_ascii_uppercase();
                            let rb = refb[(rp + j) as usize];
                            if qb != rb && qb != b'N' && rb != b'N' {
                                hits.push((rp + j, qb, q + j));
                            }
                        }
                        rp += l;
                        q += l;
                    }
                    1 | 4 => q += l,
                    2 | 3 => rp += l,
                    _ => {}
                }
            }
            hits.sort_unstable();
        }
        let full = PyList::empty(py);
        let pos = PyList::empty(py);
        for &(p, b, k) in &hits {
            full.append((p, &bases[b as usize], k))?;
            pos.append(p)?;
        }
        out.append((full, pos))?;
    }
    Ok(out)
}

/// Block starts and ends (int64 arrays) of the records, in order: the arrays
/// ``ChromIndex.block_arrays`` builds from ``ref_blocks``.
#[pyfunction]
fn block_arrays<'py>(py: Python<'py>, records: Vec<PyRef<'py, Record>>)
                     -> (Bound<'py, PyArray1<i64>>, Bound<'py, PyArray1<i64>>) {
    let mut bs = Vec::with_capacity(records.len());
    let mut be = Vec::with_capacity(records.len());
    let mut tmp = Vec::new();
    for r in &records {
        let rec = r.rec();
        tmp.clear();
        rec.blocks(&mut tmp);
        if tmp.is_empty() {
            bs.push(rec.pos());
            be.push(rec.end());
        } else {
            for &(s, e) in &tmp {
                bs.push(s);
                be.push(e);
            }
        }
    }
    (bs.into_pyarray(py), be.into_pyarray(py))
}

/// Fill rectangles into a layer (premultiplied ARGB32 pixels as uint32, ``stride``
/// pixels per row, top left at device pixel ``ox``, ``oy``) as Qt's aliased painter
/// would on a device whose drawable part is ``clip`` (left, top, right, bottom,
/// inclusive) under the transform ``sx``, ``sy``, ``dx``, ``dy``; see paint.rs.
/// Colours are unpremultiplied 0xAARRGGBB, one per rectangle.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn fill_rects(py: Python<'_>, mut buf: PyReadwriteArray1<u32>, width: usize, height: usize,
              stride: usize, ox: i64, oy: i64, clip: (i64, i64, i64, i64),
              sx: f64, sy: f64, dx: f64, dy: f64,
              x: PyReadonlyArray1<f64>, y: PyReadonlyArray1<f64>,
              w: PyReadonlyArray1<f64>, h: PyReadonlyArray1<f64>,
              color: PyReadonlyArray1<u32>) -> PyResult<()> {
    let b = buf.as_slice_mut()?;
    if stride < width || b.len() < stride * height {
        return Err(PyValueError::new_err("image buffer smaller than its size"));
    }
    let (x, y, w, h, c) = (x.as_slice()?, y.as_slice()?, w.as_slice()?, h.as_slice()?,
                           color.as_slice()?);
    py.detach(|| paint::fill_rects(b, width, height, stride, ox, oy, clip, sx, sy, dx, dy,
                                   x, y, w, h, c));
    Ok(())
}

/// Which insertion marks to keep (sorted by row, then x); see paint.rs.
#[pyfunction]
#[pyo3(signature = (x, y, lengths, widths, pad = 1.0))]
fn collapse_ins<'py>(py: Python<'py>, x: PyReadonlyArray1<f64>, y: PyReadonlyArray1<f64>,
                     lengths: PyReadonlyArray1<i64>, widths: PyReadonlyArray1<f64>, pad: f64)
                     -> PyResult<Bound<'py, PyArray1<bool>>> {
    let keep = paint::collapse_ins(x.as_slice()?, y.as_slice()?, lengths.as_slice()?,
                                   widths.as_slice()?, pad);
    Ok(keep.into_pyarray(py))
}

#[pymodule]
fn genomebrowser_rs(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add("API", 2)?;
    m.add_class::<BamFile>()?;
    m.add_class::<Record>()?;
    m.add_function(wrap_pyfunction!(pack_rows, m)?)?;
    m.add_function(wrap_pyfunction!(pack_right, m)?)?;
    m.add_function(wrap_pyfunction!(pack_left, m)?)?;
    m.add_function(wrap_pyfunction!(mismatches, m)?)?;
    m.add_function(wrap_pyfunction!(block_arrays, m)?)?;
    m.add_function(wrap_pyfunction!(fill_rects, m)?)?;
    m.add_function(wrap_pyfunction!(collapse_ins, m)?)?;
    Ok(())
}
