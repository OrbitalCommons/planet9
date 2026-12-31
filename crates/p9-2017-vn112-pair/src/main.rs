use p9_2017_binary_stripping::pair::{RF98_BARYCENTRIC, VN112_BARYCENTRIC, VN112_HELIOCENTRIC};
use p9_2017_vn112_pair::{
    aphelion, mean_and_sd, published_follow_up, separations, PUBLISHED_2016_AUG, PUBLISHED_NEW,
    PUBLISHED_Q, PUBLISHED_SLOPE_RF98, PUBLISHED_SLOPE_VN112, RF98_2016_AUG, RF98_NEW, SLOPES_RF98,
    SLOPES_VN112, VN112,
};

fn main() {
    println!("de León et al. (2017), arXiv:1701.02534: 474640 (2004 VN112) – 2013 RF98");
    let labels = [
        "perihelion directions",
        "orbital poles",
        "velocity at perihelion",
    ];
    for (title, vn112, rf98, published) in [
        (
            "New 2013 RF98 orbit (§3.3), both at epoch 2457800.5, heliocentric",
            VN112_HELIOCENTRIC.into(),
            RF98_NEW,
            PUBLISHED_NEW,
        ),
        (
            "Same epoch, barycentric (against the follow-up, arXiv:1709.06813)",
            VN112_BARYCENTRIC.into(),
            RF98_BARYCENTRIC.into(),
            published_follow_up(),
        ),
        (
            "New 2013 RF98 orbit with 474640 at epoch 2457600.5 (footnote 1)",
            VN112,
            RF98_NEW,
            PUBLISHED_NEW,
        ),
        (
            "2016 August orbits (§1)",
            VN112,
            RF98_2016_AUG,
            PUBLISHED_2016_AUG,
        ),
    ] {
        println!("\n{title}");
        let ours = separations(&vn112, &rf98);
        for k in 0..3 {
            println!(
                "  {:<24} ours {:>7.3}°  published {:>6}°  ratio {:.3}",
                labels[k],
                ours[k],
                published[k],
                ours[k] / published[k]
            );
        }
    }
    println!("\nAphelion distance Q (2016 August orbits, §1)");
    println!(
        "  474640    ours {:.1} au  published {} au",
        aphelion(&VN112),
        PUBLISHED_Q[0]
    );
    println!(
        "  2013 RF98 ours {:.1} au  published {} au",
        aphelion(&RF98_2016_AUG),
        PUBLISHED_Q[1]
    );
    println!("\nMean spectral slope, %/0.1 µm (Table 1)");
    for (name, slopes, (pm, ps)) in [
        ("474640", &SLOPES_VN112[..], PUBLISHED_SLOPE_VN112),
        ("2013 RF98", &SLOPES_RF98[..], PUBLISHED_SLOPE_RF98),
    ] {
        let (m, s) = mean_and_sd(slopes);
        println!("  {name:<9} ours {m:.2} ± {s:.2}  published {pm} ± {ps}");
    }
}
