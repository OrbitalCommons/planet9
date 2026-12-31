//! Film data from p9-2021-close-encounters; see its module documentation and headline tests.

use p9_2021_close_encounters::data::TABLE_B1;
use p9_2021_close_encounters::{PUBLISHED_APHELION_COUNTS, PUBLISHED_HILL, pericentre_hill_radius};
use serde_json::{Value, json};
pub fn export() -> Value {
    let counts:Vec<Value>=PUBLISHED_APHELION_COUNTS.iter().map(|&(q,n)|json!({"aphelion_cut_au":q,"count":TABLE_B1.iter().filter(|o|o.aphelion()<q).count(),"published":n})).collect();
    let hills:Vec<Value>=PUBLISHED_HILL.iter().map(|&(m,a,e,p)|json!({"mass_earth":m,"a_au":a,"e":e,"hill_au":pericentre_hill_radius(m,a,e),"published_au":p})).collect();
    let mut aphelia: Vec<f64> = TABLE_B1.iter().map(|o| o.aphelion()).collect();
    aphelia.sort_by(f64::total_cmp);
    let mut cumulative = vec![json!({"aphelion_au":0.0,"count":0})];
    for (i, a) in aphelia.iter().enumerate() {
        cumulative.push(json!({"aphelion_au":a,"count":i}));
        cumulative.push(json!({"aphelion_au":a,"count":i+1}));
    }
    json!({"cumulative":cumulative,"count_below_300":counts[0]["count"],"published":counts[0]["published"],"census":counts,"hill_radii":hills,"scope":"Table B1 census and Hill geometry; no random-search ensemble in this export"})
}
