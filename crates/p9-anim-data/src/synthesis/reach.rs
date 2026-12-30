use p9_2021_ztf::detection_efficiency::detection_probability_for_orbit as ztf_probability;
use p9_2021_ztf::survey_model::ZtfSurvey;
use p9_2022_des::color_models::fiducial;
use p9_2022_des::survey_model::DesSurvey;
use p9_2024_panstarrs::detection_pipeline::detection_probability_for_orbit as ps1_probability;
use p9_2024_panstarrs::survey_model::Ps1Survey;
use p9_core::constants::GM_SUN;
use p9_core::data::reference_population::generate_reference_population;
use p9_core::types::{OrbitalElements, P9Params, elements_to_cartesian};
use p9_viability::build_dataset;
use rand::{SeedableRng, rngs::StdRng};
use serde_json::{Value, json};
pub fn export() -> Value {
    let v = serde_json::to_value(build_dataset()).unwrap();
    let mass = P9Params::mcmc_2021().mass_earth;
    let index = v["mass_earth"]
        .as_array()
        .unwrap()
        .iter()
        .position(|x| (x.as_f64().unwrap() - mass).abs() < 1e-8)
        .unwrap();
    let surveys: Vec<Value> = v["surveys"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| {
            json!({
        "name": s["name"], "status": s["status"], "kind": s["kind"],
        "reach_au": s["reach"][index], "sky_fraction": s["sky_fraction"]})
        })
        .collect();
    let mut rng = StdRng::seed_from_u64(2024);
    let population = generate_reference_population(10000, &mut rng);
    let ztf = ZtfSurvey::default();
    let des = DesSurvey::default();
    let ps1 = Ps1Survey::default();
    let colours = fiducial();
    let mut excluded = [0.0; 3];
    for o in &population {
        let elements = OrbitalElements {
            a: o.a,
            e: o.e,
            i: o.i,
            omega: o.omega,
            omega_big: o.omega_big,
            mean_anomaly: o.mean_anomaly,
        };
        let distance = elements_to_cartesian(&elements, GM_SUN).pos.norm();
        excluded[0] += ztf_probability(&ztf, &elements, o.v_magnitude);
        excluded[1] += des.detection_probability_for_orbit(
            &elements,
            &colours.band_magnitudes_with_albedo(o.mass, distance, o.albedo),
        );
        excluded[2] += ps1_probability(&ps1, &elements, o.v_magnitude);
    }
    for fraction in &mut excluded {
        *fraction /= population.len() as f64;
    }
    let mut distances: Vec<f64> = population
        .iter()
        .map(|o| {
            elements_to_cartesian(
                &OrbitalElements {
                    a: o.a,
                    e: o.e,
                    i: o.i,
                    omega: o.omega,
                    omega_big: o.omega_big,
                    mean_anomaly: o.mean_anomaly,
                },
                GM_SUN,
            )
            .pos
            .norm()
        })
        .collect();
    distances.sort_by(f64::total_cmp);
    json!({"mass_earth": mass, "surveys": surveys,
        "distance_quantiles_au": [distances[500],distances[5000],distances[9500]],
        "quantile_percent": [5,50,95], "plot_max_au": 2400,
        "distance_ticks_au": [0,500,1000,1500,2000],
        "exclusions": {"ZTF":excluded[0],"DES":excluded[1],"Pan-STARRS1 3pi":excluded[2]}})
}
