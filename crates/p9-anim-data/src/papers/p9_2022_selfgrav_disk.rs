//! Film data from p9-2022-selfgrav-disk; see its module documentation and headline tests.

use crate::comparison::Comparison;
use p9_2022_selfgrav_disk::published::{MD_FIDUCIAL_EARTH, Q_AFTER_AU, Q_BEFORE_AU};
use p9_2022_selfgrav_disk::resonance::{
    DT_MYR, ResonanceConfig, T_END_MYR, integrate, scan_phases,
};
use p9_2022_selfgrav_disk::setup::massive_planetesimal_mass;
use serde_json::{Value, json};
pub fn export() -> Value {
    // Same explicit reduced geometry/phase scan as the crate executable.
    let m = massive_planetesimal_mass(MD_FIDUCIAL_EARTH);
    let cfg = ResonanceConfig::co_precessing(m, 250.0, 50.0, Q_BEFORE_AU, 0.0);
    let s = scan_phases(&cfg, 16);
    let run = integrate(
        &ResonanceConfig {
            dvarpi0: s.dvarpi0,
            ..cfg
        },
        T_END_MYR,
        DT_MYR,
    );
    json!({"time_myr":run.t_myr,"perihelion_au":run.q,"q_max_au":s.q_max,"published":Q_AFTER_AU,"q_initial_au":Q_BEFORE_AU,"a_resonance_au":cfg.a,"perturber_mass_earth":m,"rise_myr":s.t_rise_myr,"librates":s.librates,"comparison":Comparison::ContextOnly.evaluate(s.q_max,"one perturber, not the paper's disk ensemble"),"scope":"reduced co-precessing model, 16 initial phases; no full disk integration"})
}
