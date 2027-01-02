//! Comet aphelia as printed in Tables 3 and 4 of the paper, in table order.
//!
//! Ecliptic longitudes are for equinox 1950. The printed `lambda` of C/1946 C1,
//! 322.0, disagrees with its galactic direction, which gives 332.

use nalgebra::Vector3;

/// One row: perihelion `q` (au), `1/a` (1e-6 per au), and the direction of
/// aphelion in galactic `(b, l)` and ecliptic `(beta, lambda)` degrees.
#[derive(Debug, Clone, Copy)]
pub struct Comet {
    pub name: &'static str,
    pub q: f64,
    pub inv_a: f64,
    pub b: f64,
    pub l: f64,
    pub beta: f64,
    pub lambda: f64,
}

impl Comet {
    pub fn galactic(&self) -> Vector3<f64> {
        direction(self.l, self.b)
    }

    pub fn ecliptic(&self) -> Vector3<f64> {
        direction(self.lambda, self.beta)
    }

    /// Aphelion distance in au, for a bound orbit.
    pub fn aphelion(&self) -> f64 {
        2.0e6 / self.inv_a - self.q
    }
}

fn direction(lon_deg: f64, lat_deg: f64) -> Vector3<f64> {
    let (sin_lon, cos_lon) = lon_deg.to_radians().sin_cos();
    let (sin_lat, cos_lat) = lat_deg.to_radians().sin_cos();
    Vector3::new(cos_lat * cos_lon, cos_lat * sin_lon, sin_lat)
}

const fn comet(
    name: &'static str,
    q: f64,
    inv_a: f64,
    b: f64,
    l: f64,
    beta: f64,
    lambda: f64,
) -> Comet {
    Comet {
        name,
        q,
        inv_a,
        b,
        l,
        beta,
        lambda,
    }
}

/// Number of leading [`MURRAY`] rows that are Murray's own class 1A comets.
pub const MURRAY_ORIGINAL: usize = 12;

/// The two class 1A comets the 1999 catalogue added (Table 3 caption).
pub const MURRAY_ADDED_1A: [&str; 2] = ["C/1997 J2", "C/1993 F1"];

/// Table 3: 1A and 1B comets with aphelia between 30000 and 50000 au.
pub const MURRAY: [Comet; 21] = [
    comet("C/1925 G1", 1.109477, 40.0, 10.9, 238.8, -35.5, 131.9),
    comet("C/1946 P1", 1.136113, 44.0, -19.7, 127.2, 32.3, 34.1),
    comet("C/1989 Y1", 1.569172, 49.0, -6.6, 329.2, -35.3, 255.2),
    comet("C/1888 R1", 1.814916, 48.0, 59.2, 314.9, 4.5, 198.0),
    comet("C/1932 M2", 2.313581, 45.0, -14.1, 146.9, 24.4, 54.6),
    comet("C/1973 A1", 2.511124, 49.0, -50.6, 107.3, 9.0, 6.3),
    comet("C/1983 O1", 3.317899, 48.0, 54.7, 325.3, 4.4, 205.2),
    comet("C/1987 F1", 3.624588, 59.0, -26.2, 130.4, 25.2, 33.0),
    comet("C/1954 O2", 3.869934, 42.0, -18.9, 336.6, -34.7, 272.6),
    comet("C/1979 M3", 4.686916, 42.0, 14.6, 207.4, -10.1, 112.7),
    comet("C/1987 H1", 5.457548, 46.0, -17.0, 191.2, -12.5, 76.7),
    comet("C/1976 D2", 6.880674, 59.0, -44.2, 121.8, 12.4, 17.7),
    comet("C/1886 T1", 0.663317, 46.0, -24.5, 288.7, -77.8, 246.6),
    comet("C/1912 R1", 0.716079, 45.0, 13.0, 225.9, -25.2, 123.1),
    comet("C/1900 B1", 1.331529, 57.0, 42.1, 305.5, -13.2, 201.1),
    comet("C/1937 C1", 1.733791, 62.0, -38.7, 214.7, -39.2, 61.7),
    comet("C/1990 M1", 2.682238, 40.0, -48.4, 172.0, -13.2, 40.6),
    comet("C/1997 J2", 3.051136, 40.0, -0.4, 261.4, -57.3, 150.8),
    comet("C/1960 M1", 4.266927, 40.0, -12.3, 221.2, -36.2, 95.9),
    comet("C/1999 F2", 4.718792, 57.0, -45.7, 136.2, 6.3, 26.1),
    comet("C/1993 F1", 5.900474, 59.0, -45.5, 330.2, -45.5, 305.4),
];

/// Table 4: 1A and 1B comets in the band `120 <= l <= 150` or
/// `300 <= l <= 330`. The first 30 are Matese et al.'s.
pub const MATESE: [Comet; 48] = [
    comet("C/1958 R1", 1.628, 76.0, -18.8, 307.7, -59.5, 255.3),
    comet("C/1959 X1", 1.253, 69.0, -78.5, 124.3, -19.5, 5.0),
    comet("C/1898 L1", 1.702, 68.0, 28.8, 143.9, 48.8, 100.1),
    comet("C/1987 F1", 3.625, 59.0, -26.2, 130.4, 25.2, 33.0),
    comet("C/1976 D2", 6.881, 59.0, -44.2, 121.8, 12.4, 17.7),
    comet("C/1900 B1", 1.332, 57.0, 42.1, 305.5, -13.2, 201.1),
    comet("C/1989 Y1", 1.569, 49.0, -6.6, 329.2, -35.3, 255.2),
    comet("C/1983 O1", 3.318, 48.0, 54.7, 325.3, 4.4, 205.2),
    comet("C/1888 R1", 1.815, 48.0, 59.2, 314.9, 4.5, 198.0),
    comet("C/1932 M2", 2.314, 45.0, -14.1, 146.9, 24.4, 54.6),
    comet("C/1946 P1", 1.136, 44.0, -19.7, 127.2, 32.3, 34.1),
    comet("C/1954 Y1", 4.077, 39.0, -23.9, 314.2, -55.8, 268.6),
    comet("C/1950 K1", 2.572, 37.0, -43.4, 138.5, 7.3, 28.7),
    comet("C/1976 U1", 5.857, 37.0, -30.8, 310.0, -61.0, 279.9),
    comet("C/1974 F1", 3.011, 36.0, 22.1, 140.5, 49.9, 88.9),
    comet("C/1948 T1", 3.261, 34.0, 17.4, 324.5, -23.8, 230.2),
    comet("C/1903 M1", 0.33, 33.0, -34.5, 320.7, -52.5, 288.4),
    comet("C/1978 A1", 5.606, 33.0, -31.0, 142.9, 14.9, 39.4),
    comet("C/1993 K1", 4.839, 33.0, 2.6, 131.2, 47.2, 56.5),
    comet("C/1989 X1", 0.35, 32.0, -41.4, 325.6, -48.9, 299.5),
    comet("C/1992 J1", 3.007, 28.0, -44.2, 316.8, -55.1, 304.9),
    comet("C/1978 H1", 1.136, 24.0, -20.4, 124.9, 32.7, 31.5),
    comet("C/1925 W1", 1.566, 24.0, -21.6, 323.9, -46.7, 269.9),
    comet("C/1944 K2", 2.226, 18.0, -31.5, 125.0, 22.9, 25.6),
    comet("C/1988 B1", 5.031, 13.0, -48.0, 316.1, -54.7, 311.6),
    comet("C/1974 V1", 6.019, 11.0, 27.6, 309.5, -24.4, 211.4),
    comet("C/1946 C1", 1.724, -13.0, -60.7, 312.6, -50.9, 322.0),
    comet("C/1983 O2", 2.255, -18.0, -27.6, 134.2, 22.1, 35.3),
    comet("C/1978 G2", 6.282, -23.0, -33.9, 126.9, 20.1, 25.9),
    comet("C/1899 E1", 0.327, -109.0, 50.5, 308.5, -4.8, 199.1),
    comet("C/1997 BA6", 3.436, 29.0, 28.0, 123.0, 66.7, 91.5),
    comet("C/1999 F2", 4.719, 57.0, -45.7, 136.2, 6.3, 26.1),
    comet("C/1996 E1", 1.359, -42.0, -22.9, 304.4, -64.1, 260.5),
    comet("C/1988 A1", 0.841, 4881.0, -6.7, 306.1, -53.8, 235.7),
    comet("C/1992 U1", 2.313, 423.0, -19.3, 321.0, -48.3, 265.3),
    comet("C/1969 O1-A", 1.719, 555.0, -39.1, 316.0, -56.4, 296.2),
    comet("C/1983 N1", 2.418, 448.0, 17.9, 148.8, 41.0, 87.7),
    comet("C/1997 G2", 3.085, 2514.0, 22.2, 135.4, 54.3, 86.5),
    comet("C/1892 F1", 1.971, 846.0, -14.2, 315.6, -50.7, 254.6),
    comet("C/1988 L1", 2.474, 137.0, 32.6, 141.6, 51.5, 105.5),
    comet("C/1973 D1", 1.382, 1541.0, -31.2, 316.8, -55.3, 282.1),
    comet("C/1981 H1", 2.458, 703.0, -53.7, 123.4, 3.2, 15.0),
    comet("C/1957 P1", 0.355, 2001.0, -2.7, 320.5, -40.2, 245.0),
    comet("C/1995 Q1", 0.436, 4458.0, -39.7, 126.6, 15.1, 22.9),
    comet("C/1975 N1", 0.426, 817.0, -30.4, 309.3, -61.6, 278.9),
    comet("C/1994 T1", 1.845, 663.0, -9.5, 329.8, -36.3, 258.7),
    comet("C/1998 U5", 1.236, 10054.0, 19.7, 300.1, -35.5, 207.1),
    comet("C/1989 T1", 1.047, 9529.0, -5.9, 320.7, -41.9, 248.5),
];

/// Ecliptic aphelion directions of the 14 class 1A comets in Table 3.
pub fn murray_1a() -> Vec<Vector3<f64>> {
    MURRAY
        .iter()
        .enumerate()
        .filter(|(i, c)| *i < MURRAY_ORIGINAL || MURRAY_ADDED_1A.contains(&c.name))
        .map(|(_, c)| c.ecliptic())
        .collect()
}
