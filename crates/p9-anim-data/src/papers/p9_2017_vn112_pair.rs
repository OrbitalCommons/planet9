//! Film data from p9-2017-vn112-pair; see its module documentation and headline tests.
//!
//! The graded separations use both orbits at epoch 2457800.5 JD, heliocentric:
//! 2013 RF98 from Section 3.3 of the paper, 474640 from Table 1 of the authors'
//! follow-up (arXiv:1709.06813). `mixed_epoch_separations_deg` is what the
//! paper's own printed 474640 elements (200 days earlier) give.

use p9_2017_binary_stripping::pair::{RF98_BARYCENTRIC, VN112_BARYCENTRIC, VN112_HELIOCENTRIC};
use p9_2017_vn112_pair::{PUBLISHED_NEW, PUBLISHED_NEW_SIGMA, RF98_NEW, VN112, separations};
use serde_json::{Value, json};

pub fn export() -> Value {
    let common = separations(&VN112_HELIOCENTRIC.into(), &RF98_NEW);
    let barycentric = separations(&VN112_BARYCENTRIC.into(), &RF98_BARYCENTRIC.into());
    let mixed = separations(&VN112, &RF98_NEW);
    json!({
        "pole_deg": common[1],
        "perihelion_deg": common[0],
        "published": PUBLISHED_NEW[1],
        "published_sigma_deg": PUBLISHED_NEW_SIGMA[1],
        "separations_deg": common,
        "published_separations_deg": PUBLISHED_NEW,
        "barycentric_separations_deg": barycentric,
        "mixed_epoch_separations_deg": mixed,
        "mixed_epoch_pole_deg": mixed[1],
        "scope": "orbital elements of both objects at epoch 2457800.5 JD (474640 from the \
                  authors' follow-up, arXiv:1709.06813 Table 1); no spectrum refit, chance-pair \
                  probability or backward integration",
    })
}
