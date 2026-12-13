# ASKAP radio limits at the position and the radio-afterglow literature

Measurements: `analysis/askap_radio.py` → `analysis/output/askap_radio.txt` (cutouts from `analysis/fetch_askap.py`, CASDA login). Literature found with the Valency corpus and checked against each paper's arXiv source in `research/<key>/`.

## What ASKAP measured

Twelve Stokes I images (VAST 887.5 MHz, EMU 943.5 MHz, FLASH 855.5 MHz) from 2025 July 17 to 2026 October 25 show nothing at the position: the largest signal-to-noise ratio is 1.9, and no pixel within one beam exceeds 2.6σ. The 3σ limits are 0.73–0.93 mJy in VAST, 0.43 and 0.30 mJy in FLASH, and 0.12–0.13 mJy in the two EMU epochs. A 21 mJy source 150″ south measures 19.5–22.9 mJy in every epoch.

## As luminosities

At $z = 0.70$ (the galaxy; $d_L = 4.26$ Gpc for the paper's cosmology) the bands sample 1.45–1.60 GHz in the rest frame, close to the 1.4 GHz band of Chandra2012. With $L = 4\pi d_L^2 F/(1+z)$ the 3σ limits are

| Epoch | Rest-frame time after A / B (d) | 3σ limit (erg s⁻¹ Hz⁻¹) |
|---|---|---|
| VAST 2025 Nov 16 | 0.8 / before | 1.1e31 |
| VAST 2026 Jan 25 | 42 / 25 | 1.2e31 |
| VAST 2026 Apr 9 | 85 / 68 | 1.0e31 |
| EMU 2026 May 12, Jun 8 | 105–121 / 88–104 | 1.6e30 |
| FLASH 2026 Aug 13, Sep 16 | 160–180 / 142–162 | 5.6e30, 3.8e30 |
| VAST other epochs | 119–203 / 102–185 | 0.9–1.0e31 |

Chandra2012 multiply by a further $(1+z)^{-1/3}$ (their $\alpha = 0$, $\beta = 1/3$), which lowers these by 16 per cent at $z = 0.70$. If the burst lies behind the galaxy, as the lens interpretation requires, $d_L$ is larger and the limits are weaker. Lensing magnification $\mu$ of either image makes the limit on the unlensed luminosity tighter by $\mu$, but $\mu$ is not measured.

## The comparison

- **Chandra2012** (304 afterglows, 1997–2011), Section "1.4 GHz analysis": the mean 1.4 GHz luminosity of the 12 detected bursts is $2\times10^{30}$ erg s⁻¹ Hz⁻¹ and the mean 3σ limit of the non-detections is $10^{31}$; the authors say both likely overestimate a typical afterglow, because 1.4 GHz was observed mainly after a bright 8.5 GHz detection. The 1.4 GHz luminosity curve of the average burst lies between $10^{30}$ and $10^{31}$. At 8.5 GHz the median peak is $10^{31}$, at 3–6 d in the rest frame. They conclude that 1.4 GHz searches are severely sensitivity limited.
- **Leung2021** cross-matched 779 well-localized long GRBs with RACS and VAST-P1 (median rms 0.26–0.29 mJy beam⁻¹, 5σ threshold about 1.5 mJy) and found one afterglow, the local low-luminosity GRB 171205A at 511 d. Scaling Chandra2012 to 887.5 MHz, only GRB 980425 and GRB 030329 would have been detectable; the detection probability of their search was 3.7–7.2 per cent.
- **Rhodes2026** (AMI-LA, 15.7 GHz, 210 bursts): radio afterglow luminosities span nearly five orders of magnitude; the average light curve lies between $10^{31}$ and $10^{32}$ erg s⁻¹ Hz⁻¹ (at 15.7 GHz).
- **Hancock2013**: by visibility stacking, no more than 70 per cent of GRB afterglows are radio bright.
- **Rhodes2020** (GRB 190829A): MeerKAT 1.3 GHz follow-up from 1 to about 200 d; GRB 190829A has the lowest radio luminosity of their sample. Not used for a number here.

## Conclusion

The VAST limits ($\sim10^{31}$ erg s⁻¹ Hz⁻¹ at rest 1.5 GHz) equal the mean 1.4 GHz upper limit of Chandra2012 and lie five times above the mean of their detected afterglows, so they exclude only an unusually luminous radio afterglow; Leung2021 shows that surveys at this depth detect essentially only local bursts. The two EMU epochs reach $1.6\times10^{30}$, below the Chandra2012 detected mean and within the $10^{30}$–$10^{31}$ band of an average burst, at 88–121 d in the rest frame. Whether a typical afterglow is still near that level so late is not established here: the light-curve shapes at 1.4 GHz in Chandra2012 are in figures, not text. They do not rule out a radio-faint burst (at least 30 per cent of bursts, Hancock2013) or a source behind the galaxy at higher redshift. The radio data neither test nor contradict lensing: no radio afterglow was measured for either burst, so lensing makes no radio prediction to compare.
