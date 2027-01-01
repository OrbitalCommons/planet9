//! Clement & Kaib (2020), https://arxiv.org/html/2005.05326v1,
//! Section II.1 / Table 3: eight nominal observed-object clone parents.
//! These are distinct from both the synthetic ensembles in Table 2 and the
//! 17-object observational comparison. Unprinted angles are not invented.
#[derive(Debug, Clone, Copy)]
pub struct CloneParent {
    pub name: &'static str,
    pub a_au: f64,
    pub q_au: f64,
    pub i_deg: f64,
}
pub const CLONE_PARENTS: [CloneParent; 8] = [
    CloneParent {
        name: "2012 VP113",
        a_au: 266.0,
        q_au: 80.3,
        i_deg: 24.1,
    },
    CloneParent {
        name: "Sedna",
        a_au: 507.0,
        q_au: 76.0,
        i_deg: 11.9,
    },
    CloneParent {
        name: "2015 TG387",
        a_au: 1200.0,
        q_au: 65.0,
        i_deg: 11.7,
    },
    CloneParent {
        name: "2013 SY99",
        a_au: 730.0,
        q_au: 49.9,
        i_deg: 4.2,
    },
    CloneParent {
        name: "2010 GB174",
        a_au: 351.0,
        q_au: 48.8,
        i_deg: 21.5,
    },
    CloneParent {
        name: "2014 SR349",
        a_au: 299.0,
        q_au: 47.6,
        i_deg: 18.0,
    },
    CloneParent {
        name: "2004 VN112",
        a_au: 327.0,
        q_au: 47.3,
        i_deg: 25.6,
    },
    CloneParent {
        name: "2015 RX245",
        a_au: 430.0,
        q_au: 45.5,
        i_deg: 12.2,
    },
];
