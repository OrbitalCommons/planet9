//! Becker et al. (2017), https://arxiv.org/html/1706.06609v1, Table 1.
//! Eight best-fit objects; the paper draws uncertainty clones, this reduced
//! aphelion test uses these rounded nominal elements only. Ancillary H is
//! retained from the workspace reference and is unused by the classifier.
use p9_core::data::etno::{Etno, BROWN_2017_SAMPLE};
pub const BECKER_2017_EIGHT: [Etno; 8] = [
    Etno {
        name: "Sedna",
        a: 499.0,
        e: 0.85,
        i_deg: 11.92,
        omega_deg: 311.5,
        omega_big_deg: 144.5,
        h_mag: BROWN_2017_SAMPLE[0].h_mag,
    },
    Etno {
        name: "2004 VN112",
        a: 318.0,
        e: 0.85,
        i_deg: 25.56,
        omega_deg: 327.1,
        omega_big_deg: 66.0,
        h_mag: BROWN_2017_SAMPLE[3].h_mag,
    },
    Etno {
        name: "2007 TG422",
        a: 482.0,
        e: 0.93,
        i_deg: 18.59,
        omega_deg: 285.8,
        omega_big_deg: 113.0,
        h_mag: BROWN_2017_SAMPLE[5].h_mag,
    },
    Etno {
        name: "2010 GB174",
        a: 371.0,
        e: 0.87,
        i_deg: 21.54,
        omega_deg: 347.8,
        omega_big_deg: 130.6,
        h_mag: BROWN_2017_SAMPLE[4].h_mag,
    },
    Etno {
        name: "2012 VP113",
        a: 261.0,
        e: 0.69,
        i_deg: 24.06,
        omega_deg: 292.8,
        omega_big_deg: 90.8,
        h_mag: BROWN_2017_SAMPLE[1].h_mag,
    },
    Etno {
        name: "2013 RF98",
        a: 325.0,
        e: 0.88,
        i_deg: 29.61,
        omega_deg: 316.5,
        omega_big_deg: 67.6,
        h_mag: BROWN_2017_SAMPLE[2].h_mag,
    },
    Etno {
        name: "2013 FT28",
        a: 310.0,
        e: 0.86,
        i_deg: 17.3,
        omega_deg: 40.2,
        omega_big_deg: 217.8,
        h_mag: BROWN_2017_SAMPLE[6].h_mag,
    },
    Etno {
        name: "2014 SR349",
        a: 288.0,
        e: 0.84,
        i_deg: 18.0,
        omega_deg: 341.3,
        omega_big_deg: 34.8,
        h_mag: BROWN_2017_SAMPLE[7].h_mag,
    },
];
