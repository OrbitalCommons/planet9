"""Authored text for the preface's key-learning cards.

Pure data (no manim import) so the assembler can read it cheaply. Keys are the
preface scene class names listed in ``manifest.yaml``; the assembler refuses a
key that names no scene, so a renamed scene cannot silently lose its card.

Each card has three parts:

- ``key``: one number or symbol shown large, the thing to remember;
- ``note``: a short line under it saying what that number is;
- ``text``: the learning itself, plain prose that matches its preface scene.

Numbers are never typed here. A placeholder such as
``{e_detection.reflected.v_600:.1f}`` names a value in ``anim.json -> preface``
by its dotted path (integer segments index lists, ``-1`` is the last item) and
a Python format spec. ``cards.present_learning`` fills them in, and fails
loudly when a path is missing. Keep each card to about 25 words in all: the
card is paced at reading speed and should run 6-10 s.
"""

PREFACE_LEARNING = {
    "P01Ellipse": {
        "key": "a, e",
        "note": "size and stretch",
        "text": "Gravity bends every bound path into an ellipse with the Sun at one focus. "
                "Its size is a, its stretch is e.",
    },
    "P02KeplerLaws": {
        "key": "{a_foundations.kepler3.p9.2.period_yr:,.0f} to "
               "{a_foundations.kepler3.p9.0.period_yr:,.0f} years",
        "note": "one lap of Planet Nine",
        "text": "Bodies race near the Sun and crawl far from it. P² = a³, "
                "so wide orbits are very slow.",
    },
    "P03Elements": {
        "key": "ϖ = Ω + ω",
        "note": "the longitude of perihelion",
        "text": "Six numbers place an orbit. ϖ says which way it points, "
                "and the clustering is about ϖ.",
    },
    "P04Geography": {
        "key": "{b_elements.geography.light_day_p9:.1f} light-days",
        "note": "sunlight's trip to Planet Nine",
        "text": "Past Neptune lie orbits hundreds of AU long. "
                "Many never come near Neptune, so something else shaped them.",
    },
    "P05Clustering": {
        "key": "{c_dynamics.clustering.mc_frac_beat:.1%}",
        "note": "of random skies are as aligned",
        "text": "The most distant orbits point the same way. "
                "Chance rarely does that, if surveys looked everywhere equally.",
    },
    "P06Precession": {
        "key": "{c_dynamics.precession.frac_time_above_observed:.1%}",
        "note": "of the time as aligned as today",
        "text": "The giant planets turn each distant orbit at its own rate. "
                "Left alone, alignment scrambles.",
    },
    "P07Resonance": {
        "key": "3 : 2",
        "note": "Pluto stays {c_dynamics.resonance.protected.min_dist_au:.0f} AU "
                "or more from Neptune",
        "text": "At a simple period ratio, tugs land in one place and add up. "
                "They can pump an orbit, or protect it.",
    },
    "P08Rings": {
        "key": "Δϖ",
        "note": "the angle between perihelia",
        "text": "Averaged, Planet Nine acts like a lopsided ring. "
                "How it turns and reshapes a belt orbit depends on Δϖ.",
    },
    "P08Island": {
        "key": "Δϖ ≈ 180°",
        "note": "the anti-aligned island",
        "text": "Orbits pointing opposite Planet Nine are trapped: they rock about "
                "anti-alignment, perihelia lifted clear of Neptune.",
    },
    "P08Herding": {
        "key": "R̄ = {d_mechanism.etno_r_bar:.2f}",
        "note": "clustering of the real objects",
        "text": "Over billions of years, the orbits that survive end up clustered "
                "opposite Planet Nine. The real objects are clustered too.",
    },
    "P09ReflectedLight": {
        "key": "V ≈ {e_detection.reflected.v_600:.1f}",
        "note": "Planet Nine at {e_detection.reflected.r_ref_au:.0f} AU",
        "text": "Reflected sunlight fades as 1/r⁴. "
                "A survey sees Planet Nine only until it fades below the survey's depth.",
    },
    "P10Thermal": {
        "key": "{e_detection.thermal.t_internal:.0f} K",
        "note": "its own glow, near {e_detection.thermal.peak_um.-1:.0f} µm",
        "text": "Planet Nine also glows with heat left from its formation. "
                "That glow fades only as 1/r².",
    },
    "P11Movers": {
        "key": "{e_detection.movers.anchors.2.days_per_moon_width:.0f} days",
        "note": "to crawl one full-Moon width",
        "text": "A distant planet gives itself away by moving against the stars. "
                "Its drift rate tells its distance.",
    },
    "P11SelectionBias": {
        "key": "R̄ = {e_detection.bias.wedges.0.r_bar:.2f}",
        "note": "found by one survey in a random sky",
        "text": "Surveys find distant objects near perihelion, where they look. "
                "Model that bias before trusting a cluster.",
    },
    "P12Ranging": {
        "key": "1/d³",
        "note": "how the tug on Saturn falls",
        "text": "Planet Nine pulls Saturn a little differently from the Sun. "
                "Cassini's ranging rules it out near perihelion.",
    },
    "P12Obliquity": {
        "key": "{f_indirect_map.obliquity.observed_deg:.0f}°",
        "note": "the tilt of the Sun's spin",
        "text": "An inclined Planet Nine would drag the planets' plane off the Sun's equator. "
                "The tilt may be its fingerprint.",
    },
    "P13Map": {
        "key": "{f_indirect_map.map.excluded_frac.-1:.0%}",
        "note": "of allowed Planet Nines ruled out",
        "text": "Surveys rule out the Planet Nines bright enough and in their sky. "
                "Nearly all the rest are bright enough for Rubin, but sky coverage still matters.",
    },
}
