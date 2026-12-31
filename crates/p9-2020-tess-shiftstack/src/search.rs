//! Integer shift-stacking, Rice & Laughlin (2020) §3.2.1 / Fig. 3.
//!
//! Input frames must already be baseline-subtracted. We sum, without wrapping
//! or interpolation, along each linear integer-endpoint trajectory and retain
//! each pixel's maximum positive sum across trajectories. Padding preserves
//! partial edge tracks; coverage is returned separately, never treated as a
//! detection significance. Polynomial/PCA subtraction and candidate vetting
//! are NOT reproduced here. The injection is a controlled algorithm test,
//! not TESS data or a validation of the published V=21 completeness.
use serde::Serialize;

/// Inclusive Sector 18 limits explicitly printed in §4.4. §3.2.1 uses strict
/// inequalities inconsistently but quotes the same 748 operations. Sector 19
/// also has conflicting endpoint descriptions; we do not silently choose one.
pub const SECTOR18_X: [i32; 2] = [4, 47];
pub const SECTOR18_Y: [i32; 2] = [-8, 8];
pub const PUBLISHED_SECTOR18_TRIALS: usize = 748;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
pub struct Track {
    pub dx: i32,
    pub dy: i32,
}

pub fn sector18_tracks() -> Vec<Track> {
    (SECTOR18_Y[0]..=SECTOR18_Y[1])
        .flat_map(|dy| (SECTOR18_X[0]..=SECTOR18_X[1]).map(move |dx| Track { dx, dy }))
        .collect()
}

pub struct Frames {
    pub width: usize,
    pub height: usize,
    /// Fraction of elapsed baseline, monotonically increasing, first 0 last 1.
    pub times: Vec<f64>,
    /// Frame-major, then row-major baseline-subtracted pixel flux.
    pub pixels: Vec<f64>,
}

#[derive(Serialize)]
pub struct SearchResult {
    pub trials_executed: usize,
    pub width: usize,
    pub height: usize,
    pub padding: usize,
    pub best_ever: Vec<f64>,
    pub coverage: Vec<usize>,
    pub best_track: Vec<Option<Track>>,
    /// Largest stacked pixel sum for each trial (same order as input tracks).
    pub trial_peaks: Vec<f64>,
}

/// Align all frames to their first epoch. Pixel round-to-nearest is an
/// explicit implementation convention; the paper does not print tie handling.
/// Zero-padding, rather than array rolling, prevents edge flux wrapping.
pub fn search(frames: &Frames, tracks: &[Track]) -> SearchResult {
    assert!(frames.width > 0 && frames.height > 0 && frames.times.len() >= 2);
    assert_eq!(
        frames.pixels.len(),
        frames.width * frames.height * frames.times.len()
    );
    assert_eq!(frames.times[0], 0.0);
    assert_eq!(*frames.times.last().unwrap(), 1.0);
    assert!(frames.times.windows(2).all(|t| t[0] <= t[1]));
    assert!(frames.pixels.iter().all(|v| v.is_finite()));
    let padding = tracks
        .iter()
        .map(|t| t.dx.unsigned_abs().max(t.dy.unsigned_abs()) as usize)
        .max()
        .unwrap_or(0);
    let width = frames.width + 2 * padding;
    let height = frames.height + 2 * padding;
    let size = width * height;
    let mut out = SearchResult {
        trials_executed: 0,
        width,
        height,
        padding,
        best_ever: vec![0.0; size],
        coverage: vec![0; size],
        best_track: vec![None; size],
        trial_peaks: Vec::new(),
    };
    let mut sums = vec![0.0; size];
    let mut counts = vec![0; size];
    for &track in tracks {
        sums.fill(0.0);
        counts.fill(0);
        for (frame, &time) in frames.times.iter().enumerate() {
            let sx = (time * track.dx as f64).round() as isize;
            let sy = (time * track.dy as f64).round() as isize;
            for y in 0..frames.height {
                for x in 0..frames.width {
                    let target = (y as isize + padding as isize - sy) as usize * width
                        + (x as isize + padding as isize - sx) as usize;
                    sums[target] += frames.pixels[(frame * frames.height + y) * frames.width + x];
                    counts[target] += 1;
                }
            }
        }
        let mut peak: f64 = 0.0;
        for i in 0..size {
            peak = peak.max(sums[i]);
            if sums[i] > out.best_ever[i] {
                out.best_ever[i] = sums[i];
                out.coverage[i] = counts[i];
                out.best_track[i] = Some(track);
            }
        }
        out.trial_peaks.push(peak);
        out.trials_executed += 1;
    }
    out
}

#[derive(Serialize)]
pub struct InjectionResult {
    pub label: &'static str,
    pub frame_count: usize,
    pub injected: Track,
    pub recovered: Track,
    pub origin_pixel: [usize; 2],
    pub recovered_origin_pixel: [usize; 2],
    pub peak_sum: f64,
    pub peak_coverage: usize,
    pub trials_executed: usize,
    pub trial_tracks: Vec<Track>,
    pub trial_peaks: Vec<f64>,
}

/// Noiseless, continuous-position Gaussian PSF (sigma 0.7 pixel), sampled on
/// a detector. Its motion is not pre-rounded to match the coadd routine.
/// The brightness and 32 epochs are chosen test inputs, not paper parameters.
pub fn injection_demo() -> InjectionResult {
    let (width, height, n) = (80, 40, 32);
    let injected = Track { dx: 29, dy: -3 };
    let origin_pixel = [20, 22];
    let times: Vec<f64> = (0..n).map(|i| i as f64 / (n - 1) as f64).collect();
    let mut pixels = Vec::with_capacity(width * height * n);
    for &t in &times {
        let cx = origin_pixel[0] as f64 + t * injected.dx as f64;
        let cy = origin_pixel[1] as f64 + t * injected.dy as f64;
        for y in 0..height {
            for x in 0..width {
                let r2 = (x as f64 - cx).powi(2) + (y as f64 - cy).powi(2);
                pixels.push((-r2 / (2.0 * 0.7_f64.powi(2))).exp());
            }
        }
    }
    let tracks = sector18_tracks();
    let result = search(
        &Frames {
            width,
            height,
            times,
            pixels,
        },
        &tracks,
    );
    let (index, &peak_sum) = result
        .best_ever
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.total_cmp(b.1))
        .unwrap();
    InjectionResult {
        label: "noiseless injected source; not TESS observations",
        frame_count: n,
        injected,
        recovered: result.best_track[index].unwrap(),
        origin_pixel,
        recovered_origin_pixel: [
            index % result.width - result.padding,
            index / result.width - result.padding,
        ],
        peak_sum,
        peak_coverage: result.coverage[index],
        trials_executed: result.trials_executed,
        trial_tracks: tracks,
        trial_peaks: result.trial_peaks,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn continuous_psf_recovered_by_executing_paper_grid() {
        let d = injection_demo();
        assert_eq!(d.trials_executed, PUBLISHED_SECTOR18_TRIALS);
        assert_eq!(d.injected, d.recovered);
        assert_eq!(d.origin_pixel, d.recovered_origin_pixel);
        assert_eq!(d.peak_coverage, d.frame_count);
        assert!(d.peak_sum > 0.8 * d.frame_count as f64);
    }
    #[test]
    fn integer_sum_and_edge_padding_are_not_periodic() {
        let f = Frames {
            width: 3,
            height: 1,
            times: vec![0.0, 1.0],
            pixels: vec![2.0, 0.0, 0.0, 0.0, 0.0, 3.0],
        };
        let r = search(&f, &[Track { dx: 2, dy: 0 }]);
        assert_eq!(r.best_ever[r.padding * r.width + r.padding], 5.0);
        let edge = search(&f, &[Track { dx: -1, dy: 0 }]);
        assert_eq!(edge.trial_peaks, vec![3.0]); // wrapping would falsely align to 5
    }
    #[test]
    fn best_ever_keeps_positive_maximum_not_sum_of_trials() {
        let f = Frames {
            width: 1,
            height: 1,
            times: vec![0.0, 1.0],
            pixels: vec![2.0, 3.0],
        };
        let r = search(&f, &[Track { dx: 0, dy: 0 }, Track { dx: 0, dy: 0 }]);
        assert_eq!(r.best_ever, vec![5.0]);
        let negative = Frames {
            pixels: vec![-2.0, -3.0],
            ..f
        };
        assert_eq!(
            search(&negative, &[Track { dx: 0, dy: 0 }]).best_ever,
            vec![0.0]
        );
    }
}
