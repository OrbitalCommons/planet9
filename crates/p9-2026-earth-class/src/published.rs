//! Published numbers from Lykawka, Bernardinelli & Horner (2026),
//! arXiv:2611.39197. Each constant cites its location in the paper.

/// One row of Table 2 ("Key system properties at 4.5 Gyr for each
/// investigated model"; median values over the selected runs, objects with
/// a > 50 au and q > 25 au).
#[derive(Debug, Clone, Copy)]
pub struct Table2Row {
    pub label: &'static str,
    /// Planet X2: mass (M⊕), a (au), q (au), i (deg). `None` for the control.
    pub planet: Option<(f64, f64, f64, f64)>,
    /// r_sca/det, ratio of scattered to detached objects.
    pub r_sca_det: f64,
    /// F_hi, fraction with i > 45° (as a fraction, not per cent).
    pub f_hi: f64,
    /// A_i25, median semimajor axis (au) of detached objects with i < 25°.
    pub a_i25: Option<f64>,
    /// F_Si30, fraction of Sednoids (a = 200-1500 au, q > 60 au) with i < 30°.
    pub f_s_i30: Option<f64>,
    /// F_ext, fraction of extreme objects.
    pub f_ext: f64,
}

/// Table 2, row "Control-GM" (the paper's grainy-migration control).
pub const CONTROL_GM: Table2Row = Table2Row {
    label: "Control-GM",
    planet: None,
    r_sca_det: 3.7,
    f_hi: 0.030,
    a_i25: Some(124.4),
    f_s_i30: None,
    f_ext: 0.005,
};

/// Table 2, row "Control-L7": r_sca/det. Lykawka & Ito (2023)'s control,
/// the four giant planets on their current orbits and a primordial
/// scattered disk from the CFEPS-L7 model, i.e. the set-up of this crate's
/// N-body control (Table 2 gives no F_ext, F_Si30 or A_i25 for it).
pub const CONTROL_L7_R_SCA_DET: f64 = 4.2;

/// Table 2, row "Control-L7": F_hi (1.2%).
pub const CONTROL_L7_F_HI: f64 = 0.012;

/// Table 2, row "PX2 #5": 1 M⊕, a = 350 au, q = 200 au, i = 1°.
pub const PX2_5: Table2Row = Table2Row {
    label: "PX2 #5",
    planet: Some((1.0, 350.0, 200.0, 1.0)),
    r_sca_det: 0.78,
    f_hi: 0.023,
    a_i25: Some(357.2),
    f_s_i30: Some(0.884),
    f_ext: 0.333,
};

/// Table 2, row "PX2 #7": 2 M⊕, a = 350 au, q = 200 au, i = 1° (one of the
/// preferred models, Section 3.2.5; Figure 6).
pub const PX2_7: Table2Row = Table2Row {
    label: "PX2 #7",
    planet: Some((2.0, 350.0, 200.0, 1.0)),
    r_sca_det: 0.32,
    f_hi: 0.072,
    a_i25: Some(433.0),
    f_s_i30: Some(0.747),
    f_ext: 0.593,
};

/// Table 2, row "PX2 #8": 2 M⊕, a = 350 au, q = 200 au, i = 30° (Figure 8).
pub const PX2_8: Table2Row = Table2Row {
    label: "PX2 #8",
    planet: Some((2.0, 350.0, 200.0, 30.0)),
    r_sca_det: 0.27,
    f_hi: 0.385,
    a_i25: Some(309.5),
    f_s_i30: Some(0.207),
    f_ext: 0.644,
};

/// Table 2, row "PX2 #11": 2 M⊕, a = 500 au, q = 200 au, i = 1° (Figure 9).
pub const PX2_11: Table2Row = Table2Row {
    label: "PX2 #11",
    planet: Some((2.0, 500.0, 200.0, 1.0)),
    r_sca_det: 0.48,
    f_hi: 0.164,
    a_i25: Some(447.1),
    f_s_i30: Some(0.568),
    f_ext: 0.496,
};

/// The rows reproduced, in print order.
pub const ROWS: [Table2Row; 5] = [CONTROL_GM, PX2_5, PX2_7, PX2_8, PX2_11];

/// Observational benchmark for r_sca/det (Section 1 and Table 2 "Intrinsic
/// values": ≲ 1.0).
pub const R_SCA_DET_INTRINSIC_MAX: f64 = 1.0;

/// Hu et al. (2025) constraint adopted in Section 3.2.4 and Table 2: more
/// than 50% of Sednoids have i < 30°.
pub const F_S_I30_INTRINSIC_MIN: f64 = 0.5;
