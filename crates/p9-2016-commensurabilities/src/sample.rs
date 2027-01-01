//! The six integrated objects in de la Fuente Marcos et al. (2016).
//!
//! Source: https://arxiv.org/html/1604.06241v1, Table 1, JPL elements
//! at JD 2457400.5 (retrieved 2016-02-27). These are not Brown 2017's ten.
//! H is ancillary workspace reference photometry, unused by this crate.
//! Mean anomaly remains zero in Etno::elements(): the film integration is
//! a reduced diagnostic, not the paper's phase-matched initial conditions.
use p9_core::data::etno::{Etno, BROWN_2017_SAMPLE};

pub const INTEGRATED_SIX: [Etno; 6] = [
    Etno {
        name: "Sedna",
        a: 507.5603,
        e: 0.8501824,
        i_deg: 11.92872,
        omega_big_deg: 144.5463,
        omega_deg: 311.4614,
        h_mag: BROWN_2017_SAMPLE[0].h_mag,
    },
    Etno {
        name: "2004 VN112",
        a: 321.0199,
        e: 0.8525664,
        i_deg: 25.56295,
        omega_big_deg: 66.0107,
        omega_deg: 327.1707,
        h_mag: BROWN_2017_SAMPLE[3].h_mag,
    },
    Etno {
        name: "2007 TG422",
        a: 492.7277,
        e: 0.9277916,
        i_deg: 18.58697,
        omega_big_deg: 112.9515,
        omega_deg: 285.7968,
        h_mag: BROWN_2017_SAMPLE[5].h_mag,
    },
    Etno {
        name: "2010 GB174",
        a: 371.1183,
        e: 0.868709,
        i_deg: 21.53812,
        omega_big_deg: 130.6119,
        omega_deg: 347.8124,
        h_mag: BROWN_2017_SAMPLE[4].h_mag,
    },
    Etno {
        name: "2012 VP113",
        a: 259.3002,
        e: 0.6896024,
        i_deg: 24.0468,
        omega_big_deg: 90.8179,
        omega_deg: 293.7168,
        h_mag: BROWN_2017_SAMPLE[1].h_mag,
    },
    Etno {
        name: "2013 RF98",
        a: 309.0738,
        e: 0.8826022,
        i_deg: 29.61402,
        omega_big_deg: 67.5205,
        omega_deg: 316.4991,
        h_mag: BROWN_2017_SAMPLE[2].h_mag,
    },
];
