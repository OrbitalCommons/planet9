//! Sheppard & Trujillo (2016), Table 3 (MPC, July 2016).
//! https://arxiv.org/html/1608.08772v1, Section 4.3.1 recommends q>35 AU.
//! Store printed q directly: deriving it from the rounded e can change
//! membership. Photometry and unprinted orbital elements are not invented.
#[derive(Debug, Clone, Copy)]
pub struct PublishedTno {
    pub name: &'static str,
    pub q_au: f64,
    pub a_au: f64,
    pub omega_deg: f64,
    pub node_deg: f64,
}
pub const TABLE3: [PublishedTno; 19] = [
    PublishedTno {
        name: "2012 VP113",
        q_au: 80.27,
        a_au: 261.0,
        omega_deg: 292.8,
        node_deg: 90.8,
    },
    PublishedTno {
        name: "Sedna",
        q_au: 76.04,
        a_au: 499.0,
        omega_deg: 311.5,
        node_deg: 144.5,
    },
    PublishedTno {
        name: "2010 GB174",
        q_au: 48.76,
        a_au: 370.0,
        omega_deg: 347.8,
        node_deg: 130.6,
    },
    PublishedTno {
        name: "2014 SR349",
        q_au: 47.6,
        a_au: 288.0,
        omega_deg: 341.3,
        node_deg: 34.8,
    },
    PublishedTno {
        name: "2004 VN112",
        q_au: 47.32,
        a_au: 318.0,
        omega_deg: 327.1,
        node_deg: 66.0,
    },
    PublishedTno {
        name: "2000 CR105",
        q_au: 44.29,
        a_au: 226.0,
        omega_deg: 317.2,
        node_deg: 128.3,
    },
    PublishedTno {
        name: "2013 FT28",
        q_au: 43.6,
        a_au: 310.0,
        omega_deg: 40.2,
        node_deg: 217.8,
    },
    PublishedTno {
        name: "2013 GP136",
        q_au: 41.11,
        a_au: 153.0,
        omega_deg: 42.2,
        node_deg: 210.7,
    },
    PublishedTno {
        name: "2005 RH52",
        q_au: 38.98,
        a_au: 151.0,
        omega_deg: 32.3,
        node_deg: 306.1,
    },
    PublishedTno {
        name: "2003 HB57",
        q_au: 38.1,
        a_au: 165.0,
        omega_deg: 10.9,
        node_deg: 197.8,
    },
    PublishedTno {
        name: "2013 RF98",
        q_au: 36.0,
        a_au: 325.0,
        omega_deg: 316.5,
        node_deg: 67.6,
    },
    PublishedTno {
        name: "2007 TG422",
        q_au: 35.57,
        a_au: 482.0,
        omega_deg: 285.8,
        node_deg: 112.9,
    },
    PublishedTno {
        name: "2002 GB32",
        q_au: 35.35,
        a_au: 218.0,
        omega_deg: 37.0,
        node_deg: 177.0,
    },
    PublishedTno {
        name: "2007 VJ305",
        q_au: 35.18,
        a_au: 188.0,
        omega_deg: 338.3,
        node_deg: 24.4,
    },
    PublishedTno {
        name: "2013 UH15",
        q_au: 35.0,
        a_au: 174.0,
        omega_deg: 282.9,
        node_deg: 176.5,
    },
    PublishedTno {
        name: "2010 VZ98",
        q_au: 34.32,
        a_au: 152.0,
        omega_deg: 313.9,
        node_deg: 117.4,
    },
    PublishedTno {
        name: "2001 FP185",
        q_au: 34.26,
        a_au: 227.0,
        omega_deg: 7.0,
        node_deg: 179.3,
    },
    PublishedTno {
        name: "2013 FS28",
        q_au: 34.1,
        a_au: 199.0,
        omega_deg: 102.0,
        node_deg: 204.6,
    },
    PublishedTno {
        name: "2015 SO20",
        q_au: 33.16,
        a_au: 162.0,
        omega_deg: 354.9,
        node_deg: 33.6,
    },
];
/// The explicit Section 4.3.1 q>35 AU cut on Table 3, each object once.
pub fn clustering_sample() -> Vec<PublishedTno> {
    TABLE3
        .iter()
        .copied()
        .filter(|o| o.a_au > 150.0 && o.q_au > 35.0)
        .collect()
}
