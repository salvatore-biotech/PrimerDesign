//! The `primerdesign` Python module. Every computation releases the GIL.

use std::sync::atomic::{AtomicBool, Ordering};
use std::time::Duration;

use primerdesign_core::{Chemistry, MonovalentSalt, PrimerError};
use pyo3::exceptions::{PyOSError, PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyDict;

use crate::api::{Limits, Session};

fn to_py(error: PrimerError) -> PyErr {
    let text = error.to_string();
    match error {
        PrimerError::Io { .. } => PyOSError::new_err(text),
        PrimerError::NonFinite { .. } | PrimerError::Cancelled => PyRuntimeError::new_err(text),
        _ => PyValueError::new_err(text),
    }
}

/// Immutable reaction conditions, safe to share between threads.
#[pyclass(name = "ThermoSession", frozen, module = "primerdesign")]
struct PySession(Session);

#[allow(clippy::too_many_arguments)] // Python keyword arguments
fn chemistry(
    na_mm: Option<f64>,
    k_mm: Option<f64>,
    mg_mm: Option<f64>,
    dntp_mm: Option<f64>,
    dna_nm: Option<f64>,
    dmso_pct: Option<f64>,
    dmso_factor: Option<f64>,
    formamide_pct: Option<f64>,
    monovalent_salt: Option<&str>,
) -> PyResult<Chemistry> {
    let base = Chemistry::default();
    let monovalent_salt = match monovalent_salt {
        None => base.monovalent_salt,
        Some("santalucia") => MonovalentSalt::SantaLucia,
        Some("owczarzy") => MonovalentSalt::Owczarzy,
        Some(other) => {
            return Err(PyValueError::new_err(format!(
                "monovalent_salt must be \"santalucia\" or \"owczarzy\", not {other:?}"
            )));
        }
    };
    Ok(Chemistry {
        monovalent_salt,
        na_mm: na_mm.unwrap_or(base.na_mm),
        k_mm: k_mm.unwrap_or(base.k_mm),
        mg_mm: mg_mm.unwrap_or(base.mg_mm),
        dntp_mm: dntp_mm.unwrap_or(base.dntp_mm),
        dna_nm: dna_nm.unwrap_or(base.dna_nm),
        dmso_pct: dmso_pct.unwrap_or(base.dmso_pct),
        dmso_factor: dmso_factor.unwrap_or(base.dmso_factor),
        formamide_pct: formamide_pct.unwrap_or(base.formamide_pct),
        ..base
    })
}

#[pymethods]
impl PySession {
    #[new]
    #[pyo3(signature = (*, na_mm=None, k_mm=None, mg_mm=None, dntp_mm=None, dna_nm=None,
                        dmso_pct=None, dmso_factor=None, formamide_pct=None, monovalent_salt=None))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        na_mm: Option<f64>,
        k_mm: Option<f64>,
        mg_mm: Option<f64>,
        dntp_mm: Option<f64>,
        dna_nm: Option<f64>,
        dmso_pct: Option<f64>,
        dmso_factor: Option<f64>,
        formamide_pct: Option<f64>,
        monovalent_salt: Option<&str>,
    ) -> PyResult<Self> {
        Session::new(chemistry(
            na_mm,
            k_mm,
            mg_mm,
            dntp_mm,
            dna_nm,
            dmso_pct,
            dmso_factor,
            formamide_pct,
            monovalent_salt,
        )?)
        .map(Self)
        .map_err(to_py)
    }

    /// Melting temperature in °C.
    fn calc_tm(&self, py: Python<'_>, sequence: &str) -> PyResult<f64> {
        py.detach(|| self.0.calc_tm(sequence)).map_err(to_py)
    }

    /// ΔG of the most stable hairpin in kcal/mol, or None. Scored at 37 °C in
    /// 1 M Na+, ignoring the session's chemistry, unless reaction_temp (°C) is
    /// given.
    #[pyo3(signature = (sequence, *, reaction_temp=None))]
    fn calc_hairpin(
        &self,
        py: Python<'_>,
        sequence: &str,
        reaction_temp: Option<f64>,
    ) -> PyResult<Option<f64>> {
        py.detach(|| self.0.hairpin(sequence, reaction_temp))
            .map(|s| s.map(|s| s.dg))
            .map_err(to_py)
    }

    /// ΔG of the most stable duplex in kcal/mol, or None; conditions as for
    /// calc_hairpin.
    #[pyo3(signature = (a, b=None, *, reaction_temp=None))]
    fn calc_dimer(
        &self,
        py: Python<'_>,
        a: &str,
        b: Option<&str>,
        reaction_temp: Option<f64>,
    ) -> PyResult<Option<f64>> {
        py.detach(|| self.0.dimer(a, b.unwrap_or(a), reaction_temp))
            .map(|s| s.map(|s| s.dg))
            .map_err(to_py)
    }

    /// A dict with `pairs` (a list of dicts), `warnings` and
    /// `selection_optimal`. Ctrl-C stops the run.
    #[pyo3(signature = (sequence, *, product_size=(100, 300), num_return=5, probe=false,
                        opt_gc=None, gc_clamp=None, max_poly_x=None))]
    #[allow(clippy::too_many_arguments)] // Python keyword arguments
    fn design<'py>(
        &self,
        py: Python<'py>,
        sequence: &str,
        product_size: (usize, usize),
        num_return: usize,
        probe: bool,
        opt_gc: Option<f64>,
        gc_clamp: Option<usize>,
        max_poly_x: Option<usize>,
    ) -> PyResult<Bound<'py, PyDict>> {
        let limits = Limits {
            opt_gc,
            gc_clamp,
            max_poly_x,
        };
        let cancel = AtomicBool::new(false);
        let waiting = std::thread::current();
        let mut interrupt = None;
        // The work runs beside this thread, which alone can see signals.
        let outcome = std::thread::scope(|scope| {
            let worker = scope.spawn(|| {
                let out = self.0.design(
                    sequence,
                    product_size,
                    num_return,
                    probe,
                    limits,
                    Some(&cancel),
                );
                waiting.unpark();
                out
            });
            while !worker.is_finished() {
                py.detach(|| std::thread::park_timeout(Duration::from_millis(20)));
                if let Err(error) = py.check_signals() {
                    cancel.store(true, Ordering::Relaxed);
                    interrupt = Some(error);
                    break;
                }
            }
            py.detach(|| worker.join())
        });
        if let Some(error) = interrupt {
            return Err(error);
        }
        let design = outcome
            .map_err(|_| PyRuntimeError::new_err("design thread failed"))?
            .map_err(to_py)?;
        let pairs = design
            .pairs
            .into_iter()
            .map(|p| {
                let d = PyDict::new(py);
                d.set_item("left", p.left)?;
                d.set_item("right", p.right)?;
                d.set_item("left_start", p.left_start)?;
                d.set_item("right_start", p.right_start)?;
                d.set_item("left_tm", p.left_tm)?;
                d.set_item("right_tm", p.right_tm)?;
                d.set_item("product_size", p.product_size)?;
                d.set_item("ta_c", p.ta_c)?;
                d.set_item("penalty", p.penalty)?;
                if let Some(q) = p.probe {
                    let probe = PyDict::new(py);
                    probe.set_item("sequence", q.sequence)?;
                    probe.set_item("start", q.start)?;
                    probe.set_item("reverse", q.reverse)?;
                    probe.set_item("tm", q.tm)?;
                    d.set_item("probe", probe)?;
                }
                Ok(d)
            })
            .collect::<PyResult<Vec<_>>>()?;
        let out = PyDict::new(py);
        out.set_item("pairs", pairs)?;
        out.set_item("warnings", design.warnings)?;
        out.set_item("selection_optimal", design.selection_optimal)?;
        Ok(out)
    }
}

/// Melting temperature in °C under the given conditions.
#[pyfunction]
#[pyo3(signature = (sequence, *, na_mm=None, k_mm=None, mg_mm=None, dntp_mm=None, dna_nm=None,
                    dmso_pct=None, dmso_factor=None, formamide_pct=None, monovalent_salt=None))]
#[allow(clippy::too_many_arguments)]
fn calc_tm(
    py: Python<'_>,
    sequence: &str,
    na_mm: Option<f64>,
    k_mm: Option<f64>,
    mg_mm: Option<f64>,
    dntp_mm: Option<f64>,
    dna_nm: Option<f64>,
    dmso_pct: Option<f64>,
    dmso_factor: Option<f64>,
    formamide_pct: Option<f64>,
    monovalent_salt: Option<&str>,
) -> PyResult<f64> {
    let session = PySession::new(
        na_mm,
        k_mm,
        mg_mm,
        dntp_mm,
        dna_nm,
        dmso_pct,
        dmso_factor,
        formamide_pct,
        monovalent_salt,
    )?;
    session.calc_tm(py, sequence)
}

#[pymodule]
fn primerdesign(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<PySession>()?;
    module.add_function(wrap_pyfunction!(calc_tm, module)?)
}
