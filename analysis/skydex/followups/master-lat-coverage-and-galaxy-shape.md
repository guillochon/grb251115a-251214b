---
parent: grb-251115a-251214b-lensed
id: master-lat-coverage-and-galaxy-shape
title: "Could anything have seen the other image? MASTER, Fermi-LAT, ZTF and X-ray coverage, and the shape of the claimed lens galaxy"
kind: follow-up
author: Joshua Wolk (@WoshuaJolk)
date: "2026-12-12"
summary: >-
  MASTER's frames 80–101 s after GRB 251115A end 4.4′ short of the later afterglow position, and Fermi-LAT
  had no view of GRB 251214B, so neither can test the lens claim. The claimed lens is a flattened galaxy
  (b/a 0.4–0.5) with the afterglow on its major axis.

reproduce:
  command: "uv run --with astropy --with numpy --with scipy --with matplotlib --with pillow python3 findings/followups/grb-251115a-251214b-lensed/code/master-lat-coverage-and-galaxy-shape/run_audit.py"
  files:
    - path: findings/followups/grb-251115a-251214b-lensed/code/master-lat-coverage-and-galaxy-shape/run_audit.py
      label: Runs both checks and draws the figure (about 15 minutes, 30 MB of downloads)
    - path: findings/followups/grb-251115a-251214b-lensed/code/master-lat-coverage-and-galaxy-shape/coverage_checks.py
      label: MASTER coverage-map edge trace, Fermi-LAT pointing and photons, ZTF frame list, HEASARC X-ray pointings
    - path: findings/followups/grb-251115a-251214b-lensed/code/master-lat-coverage-and-galaxy-shape/galaxy_shape.py
      label: PSF-convolved fits to Legacy Survey DR10 griz and VLT/FORS2 I pixels, with the blank-sky injection test
  data_inputs: >-
    MASTER-Net public alert page 3042754 and its two coverage maps; Fermi SSC LAT data server (>100 MeV, 15° radius,
    ±30 ks around each burst, with spacecraft file); IRSA ZTF science-frame metadata; HEASARC TAP (swiftmastr, xmmmaster,
    chanmaster, numaster, nicermastr, rosmaster, suzamaster, ascamaster); Legacy Survey DR10 griz coadd with inverse
    variance and the DR10 Tractor catalogue (legacysurvey.org); ESO raw VLT/FORS2 I_BESS frames FORS2.2026-04-23T08:37:56.039 and
    T08:40:10.234 (Prog 114.27PZ.016).

images:
  figure: findings/followups/grb-251115a-251214b-lensed/assets/master-lat-coverage-and-galaxy-shape/coverage_and_galaxy_shape.webp
  figure_caption: >-
    Top: the galaxy before either burst in Legacy Survey g (a, smoothed by one pixel) and z (b), and in VLT/FORS2 I
    four months after GRB 251214B (c). Ellipses are fitted half-light shapes; the dashed ellipse is the parent's
    b/a = 0.848. Bottom: (d) the g − z centroid shift against the same galaxy model injected at 400 blank-sky positions;
    (e) the footprint MASTER draws for its frames 80 s and 101 s after GRB 251115A, which ends 4.4′ north of the later
    afterglow position; (f) angle of the position from the Fermi-LAT axis after each burst.

evidence:
  - label: MASTER-OAFA, 80 s and 101 s after GRB 251115A
    value: "Frames (limits 18.6 and 19.0 mag) are centred 1.43° from the position. On MASTER's coverage map the drawn frame edge passes Dec −9.089° at the target's RA; the target is 5.5 map pixels = 0.074° = 4.4′ outside it. The next pointing (141–331 s) is 2.98° away"
  - label: Later MASTER frames on the position
    value: "37 frames centred within 1°, from 64.7 to 85.4 ks after the burst, limits no deeper than 20.0 mag"
  - label: Fermi-LAT, GRB 251115A
    value: "Position 74° off-axis at onset, inside 70° from 113 s. 8 photons above 100 MeV within 2° between 144 s and 2856 s, including 1.0 GeV at 275 s and 1.7 GeV at 487 s"
  - label: Fermi-LAT, GRB 251214B
    value: "Position 97° off-axis at onset, 121° at 600 s, 146° at 1500 s (zenith angle 164°); never inside 70° in the first 3000 s. 0 photons within 8°. No GeV comparison is possible"
  - label: ZTF
    value: "25 public science frames from late October to late December 2025; none between 2025-11-10 03:04 and 2025-12-04 02:13 UT"
  - label: Pointed X-ray observations within 12′
    value: "Only the four Swift pointings already used (15 Nov; 14–15 Dec 2025). Nearest XMM-Newton 43.8′, Chandra 24.2′, Suzaku 59.2′; none from NuSTAR, NICER, ROSAT or ASCA"
  - label: Galaxy shape
    value: "LS DR10 catalogue: exponential profile, b/a = 0.49, PA 47°. My fits: b/a = 0.44 ± 0.08, PA 47° (LS griz); b/a = 0.39 ± 0.09, PA 33° (FORS2 I, 0.81″ seeing). Imposing the parent's b/a = 0.848 worsens the fits by Δχ² = 18.6 and 12.3 for two parameters"
  - label: Afterglow position in the galaxy
    value: "0.50″ from the LS centre and 0.36″ from the FORS2 centre, within 4° and 1° of the major axis: 0.45–0.67 effective radii, 2.5–3.6 kpc at z = 0.70. Chance alignment with a galaxy this bright this close: 0.9% (Bloom et al. 2002)"
  - label: g-band offset, recalibrated
    value: "g centroid 0.48″ from the z centroid at PA 25°, on the side away from the afterglow. Against 400 blank-sky injections (rms 0.13″ and 0.12″) this is χ² = 13.5 for 2 dof, 3.2σ, not the 5.0σ of the earlier audit; 0 of 400 injections shift as far"
---

## Why these checks

The parent entry says GRB 251115A and GRB 251214B are one burst seen twice, 29.2 days apart, through a galaxy at z ≈ 0.70. The most direct test is a second look at the *other* image: an instrument that recorded one burst and also covered the same position at the matching moment of the other. The [spectral and light-curve audit](https://skydex.org/grb-251115a-251214b-lensed#followup-spectral-lightcurve-xray-audit) named MASTER's first frames as the decisive open case. I checked that and three other candidates, then fitted the galaxy itself.

## 1. Four tests that could have settled it

| Instrument | What lensing predicts | What the public record holds |
| :--- | :--- | :--- |
| MASTER-OAFA, 80 s and 101 s after GRB 251115A | A source of about 16 mag at the position: 2.64 times the 17.2 mag that Swift-UVOT measured 64–214 s after GRB 251214B (GCN 43105) | Frames reach 18.6 and 19.0 mag (GCN 42694), but the footprint MASTER draws ends 4.4′ north of the position |
| Fermi-LAT at GRB 251214B | The GeV emission LAT saw after GRB 251115A, at 1/2.64 of the flux | The position was behind the instrument; zero photons |
| ZTF | The afterglow of GRB 251115A on the following nights | No frames for 24 days around the burst |
| X-ray archives | XRT "Source 4" of 15 November absent before and after | No pointing other than the four already analysed |

**MASTER.** The alert page lists the two frames at (330.8975°, −7.9028°), 1.43° from the target. MASTER's coverage maps draw each frame as a filled outline. I measured the outline's shape from a pointing that is drawn alone (about 3.3° × 2.5°, tilted), placed it on the first pointing, and separately traced the faint edge line on the zoomed map. Both put the southern edge at Dec −9.089° where it crosses the target's RA. The target is at −9.163°, 4.4′ outside.

This is a near miss read from a drawn map at 75 pixels per degree, not a measurement of the detector edge. The outline may be schematic. The MASTER team can settle it by checking whether (330.2107°, −9.1628°) falls on either frame, and that remains the single most useful check available. Frames that certainly cover the position start 18 hours later, which the earlier audit found about 2.8 mag too shallow.

**Fermi-LAT.** I recover the published LAT detection of GRB 251115A (GCN 42696): 8 photons above 100 MeV within 2° of the position, the first at 144 s. A lensed copy at 1/2.64 of the flux would give about three photons for the same view. At GRB 251214B the position was 97° from the LAT axis at onset and moving away, and it stayed outside 70° for the first 3000 s. The absence of photons reflects absence of exposure and says nothing for or against lensing.

**ZTF and X-ray archives.** Neither has data at the times that matter. In particular, no archive can show whether XRT Source 4 is a fading afterglow or a steady source.

## 2. The galaxy looks like a host

The parent describes the lens as a passive red elliptical with axis ratio 0.848, and uses that in two consistency arguments (a Faber–Jackson velocity dispersion, and mass aligned with light). The pixels favour a flatter galaxy:

- The Legacy Survey catalogue classifies it as an exponential-profile source with b/a = 0.49.
- My PSF-convolved fit to the pre-burst griz pixels gives b/a = 0.44 ± 0.08.
- The FORS2 I-band frames of April 2026, taken after the afterglow had faded and in 0.81″ seeing, give b/a = 0.39 ± 0.09.
- Forcing b/a = 0.848 worsens the two fits by Δχ² = 18.6 and 12.3.

The afterglow sits on the major axis, about half an effective radius from the centre. That is where a burst inside this galaxy's disc would appear. The standard chance-alignment estimate for a galaxy this bright at this offset is 0.9%, well inside the range where a galaxy is normally accepted as a GRB host, and the observing teams called it the possible host (GCN 43095, 43131).

The [astrometry audit](https://skydex.org/grb-251115a-251214b-lensed#followup-vlt-uvot-astrometry-sie-audit) found the pre-burst g-band light displaced north of the red light at 5.0σ. I find the same displacement, but the blank-sky test gives a scatter larger than the formal errors and a significance of 3.2σ. A point source forced at the afterglow position takes a g flux of −0.09 ± 0.04 nmgy, so there is no sign of blue light under the afterglow. The data cannot say whether the offset blue light is a star-forming region of this galaxy or a lensed image of a background host.

## What this changes

- None of the direct second-look tests is available from public data. One of them, MASTER, could be resolved by the team that holds the frames.
- The imaging is explained as well by an ordinary host galaxy as by a lens. A flattened disc can still be a lens, so this does not refute the claim. It does weaken the two consistency arguments that rest on a round elliptical.
- The two readings differ in one measurable way. If the galaxy is the host, the afterglow is at z ≈ 0.70. If it is a lens, the burst lies behind it. No public spectrum gives the afterglow redshift.

## Limits

- The FORS2 frame is tied to the Legacy Survey with 12 stars (62 mas rms), and its fitted centre differs from the Legacy Survey centre by 0.17″. I quote the afterglow offset from both.
- Each shape comes from a single exponential component. Adding a free point source to the FORS2 fit improves it by only Δχ² = 9.8 for three parameters and does not make the galaxy rounder; I did not find a stable two-component split.
- Legacy Survey coadd pixels are correlated, so the Δχ² values there are indicative. The injection test does not depend on that.
- The LAT photons are counted in a fixed 2° circle with no background model.
