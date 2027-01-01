//! JavaScript interface. Errors are thrown as `Error` objects.

use primerdesign_core::Chemistry;
use wasm_bindgen::prelude::*;

use crate::api::{Limits, Session};

fn text(error: impl std::fmt::Display) -> JsError {
    JsError::new(&error.to_string())
}

/// Immutable reaction conditions.
#[wasm_bindgen]
pub struct ThermoSession(Session);

#[wasm_bindgen]
impl ThermoSession {
    /// Concentrations in mM (salts, dNTP), nM (primer) and percent (DMSO,
    /// formamide). Omitted values take the defaults.
    #[wasm_bindgen(constructor)]
    #[allow(clippy::too_many_arguments)] // optional JavaScript arguments
    pub fn new(
        k_mm: Option<f64>,
        mg_mm: Option<f64>,
        dntp_mm: Option<f64>,
        dna_nm: Option<f64>,
        dmso_pct: Option<f64>,
        na_mm: Option<f64>,
        dmso_factor: Option<f64>,
        formamide_pct: Option<f64>,
    ) -> Result<ThermoSession, JsError> {
        let base = Chemistry::default();
        Session::new(Chemistry {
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
        .map(Self)
        .map_err(text)
    }

    /// Melting temperature in °C.
    #[wasm_bindgen(js_name = calcTm)]
    pub fn calc_tm(&self, sequence: &str) -> Result<f64, JsError> {
        self.0.calc_tm(sequence).map_err(text)
    }

    /// ΔG of the most stable hairpin, or `undefined`. At 37 °C in 1 M Na+
    /// unless a reaction temperature is given.
    #[wasm_bindgen(js_name = calcHairpin)]
    pub fn calc_hairpin(
        &self,
        sequence: &str,
        reaction_temp: Option<f64>,
    ) -> Result<Option<f64>, JsError> {
        let found = self.0.hairpin(sequence, reaction_temp).map_err(text)?;
        Ok(found.map(|s| s.dg))
    }

    /// ΔG of the most stable duplex of two strands, or `undefined`.
    #[wasm_bindgen(js_name = calcDimer)]
    pub fn calc_dimer(
        &self,
        a: &str,
        b: &str,
        reaction_temp: Option<f64>,
    ) -> Result<Option<f64>, JsError> {
        let found = self.0.dimer(a, b, reaction_temp).map_err(text)?;
        Ok(found.map(|s| s.dg))
    }

    /// `{pairs, warnings, selection_optimal}` as JSON. Omitted limits take the
    /// defaults.
    #[allow(clippy::too_many_arguments)] // optional JavaScript arguments
    pub fn design(
        &self,
        sequence: &str,
        product_min: usize,
        product_max: usize,
        num_return: usize,
        probe: Option<bool>,
        opt_gc: Option<f64>,
        gc_clamp: Option<usize>,
        max_poly_x: Option<usize>,
    ) -> Result<String, JsError> {
        let design = self
            .0
            .design(
                sequence,
                (product_min, product_max),
                num_return,
                probe.unwrap_or(false),
                Limits {
                    opt_gc,
                    gc_clamp,
                    max_poly_x,
                },
                None,
            )
            .map_err(text)?;
        serde_json::to_string(&design).map_err(text)
    }
}
