//! The paper's own sample: Brown & Batygin (2021) Table 1.
//!
//! All multi-opposition KBOs with 150 < a < 1000 AU and q > 42 AU reported
//! as of 20 August 2021. Table 1 prints a, e, i, Omega and varpi; the
//! argument of perihelion stored here is varpi - Omega (mod 360). Table 1
//! has no absolute magnitudes, so `h_mag` is the MPC value of the TNO list
//! as archived on 2021-08-28 (`data/mpc_kbo_discoveries.psv`), the H the
//! authors would have used; the bias of each object depends on it.
//!
//! The sample differs from the vetted Brown (2017) table in
//! `p9_core::data::etno` (which the crate used before): it drops 2007 TG422,
//! 2013 RF98 and 2015 GT50 (q < 42 AU) and 2014 FE72 (a > 1000 AU), and adds
//! 2000 CR105, 2013 FT28, 2013 RA109, 2013 UT15 and 2015 RX245.

use p9_core::data::etno::Etno;

/// Number of objects in the paper's sample.
pub const BB21_N: usize = 11;

/// Brown & Batygin (2021) Table 1, in table order.
pub const BB21_SAMPLE: [Etno; BB21_N] = [
    Etno {
        name: "2000 CR105",
        a: 218.0,
        e: 0.80,
        i_deg: 22.8,
        omega_deg: 316.7,
        omega_big_deg: 128.3,
        h_mag: 6.30,
    },
    Etno {
        name: "2003 VB12",
        a: 479.0,
        e: 0.84,
        i_deg: 11.9,
        omega_deg: 311.5,
        omega_big_deg: 144.3,
        h_mag: 1.57,
    },
    Etno {
        name: "2004 VN112",
        a: 319.0,
        e: 0.85,
        i_deg: 25.6,
        omega_deg: 326.8,
        omega_big_deg: 66.0,
        h_mag: 6.50,
    },
    Etno {
        name: "2010 GB174",
        a: 351.0,
        e: 0.86,
        i_deg: 21.6,
        omega_deg: 347.4,
        omega_big_deg: 130.8,
        h_mag: 6.74,
    },
    Etno {
        name: "2012 VP113",
        a: 258.0,
        e: 0.69,
        i_deg: 24.1,
        omega_deg: 293.5,
        omega_big_deg: 90.7,
        h_mag: 4.00,
    },
    Etno {
        name: "2013 FT28",
        a: 312.0,
        e: 0.86,
        i_deg: 17.3,
        omega_deg: 40.5,
        omega_big_deg: 217.8,
        h_mag: 7.20,
    },
    Etno {
        name: "2013 RA109",
        a: 458.0,
        e: 0.90,
        i_deg: 12.4,
        omega_deg: 262.8,
        omega_big_deg: 104.7,
        h_mag: 6.15,
    },
    Etno {
        name: "2013 SY99",
        a: 694.0,
        e: 0.93,
        i_deg: 4.2,
        omega_deg: 32.1,
        omega_big_deg: 29.5,
        h_mag: 6.70,
    },
    Etno {
        name: "2013 UT15",
        a: 197.0,
        e: 0.78,
        i_deg: 10.7,
        omega_deg: 252.1,
        omega_big_deg: 192.0,
        h_mag: 6.20,
    },
    Etno {
        name: "2014 SR349",
        a: 302.0,
        e: 0.84,
        i_deg: 18.0,
        omega_deg: 340.9,
        omega_big_deg: 34.8,
        h_mag: 6.70,
    },
    Etno {
        name: "2015 RX245",
        a: 412.0,
        e: 0.89,
        i_deg: 12.1,
        omega_deg: 65.1,
        omega_big_deg: 8.6,
        h_mag: 6.20,
    },
];

/// Table 1 longitudes of perihelion (degrees), as printed.
pub const BB21_VARPI_DEG: [f64; BB21_N] = [
    85.0, 95.8, 32.8, 118.2, 24.2, 258.3, 7.5, 61.6, 84.1, 15.7, 73.7,
];

#[cfg(test)]
mod tests {
    use super::*;
    use p9_core::constants::RAD2DEG;

    #[test]
    fn varpi_reconstructs_table_1() {
        for (o, &v) in BB21_SAMPLE.iter().zip(BB21_VARPI_DEG.iter()) {
            let got = o.longitude_of_perihelion() * RAD2DEG;
            assert!((got - v).abs() < 1e-9, "{}: {got} vs {v}", o.name);
        }
    }

    #[test]
    fn sample_obeys_the_paper_cuts() {
        for o in &BB21_SAMPLE {
            assert!(o.a > 150.0 && o.a < 1000.0, "{}", o.name);
            assert!(o.perihelion() > 42.0, "{} q = {}", o.name, o.perihelion());
        }
        // 11 of 12 with a > 150 AU and q > 42 AU lie in 7 < varpi < 118 deg;
        // the twelfth (a > 1000 AU) is excluded, so 10 of these 11 do.
        let clustered = BB21_VARPI_DEG
            .iter()
            .filter(|&&v| (7.0..=118.5).contains(&v))
            .count();
        assert_eq!(clustered, 10);
    }
}
