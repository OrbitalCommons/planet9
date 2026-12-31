//! Film data from p9-2022-gomes-tracking; see its module documentation and headline tests.

use p9_2022_gomes_tracking::bodies::SolarSystem;
use p9_2022_gomes_tracking::fisher::{Forecast, ForecastConfig, SKY_POINTS, Scenario};
use p9_2022_gomes_tracking::kuiper::{Reading, kuiper_covariance, l7_model, paper_samples};
use p9_2022_gomes_tracking::published::TABLE_4;
use serde_json::{Value, json};
pub fn export() -> Value {
    let system = SolarSystem::archived();
    let covariance = kuiper_covariance(&system, &l7_model(), Reading::ADOPTED, paper_samples());
    let forecast = Forecast::build(&system, ForecastConfig::PAPER);
    let s = forecast
        .tidal(&Scenario::nominal())
        .with_added_covariance(&covariance)
        .summary(SKY_POINTS);
    json!({"maximum_mass_sigma":s.max,"published":TABLE_4[0].1[2],"minimum_mass_sigma":s.min,"median_mass_sigma":s.median,"p90_mass_sigma":s.p90,"fraction_400au":s.f400,"fraction_800au":s.f800,"published_sigma":TABLE_4[0].1,"published_fractions_percent":TABLE_4[0].2,"n_parameters":forecast.n_parameters(),"scope":"full non-Trojan Fisher forecast, adopted Kuiper covariance; maxima still miss"})
}
