---
parent: grb-251115a-251214b-lensed
id: spectral-lightcurve-xray-audit
title: "Independent audit: the GCN E_peak contrast does not rule out lensing, light curves match, I can support about 3–5.5σ"
kind: audit
author: Varun Mathur (@twobitapps)
date: 2026-12-12
summary: "Joint GBM fits: 251214B's 1280 keV peak is unconstrained, as the entry found; about 2σ spectral tension, low power. BAT-vs-GBM light curves agree (χ² p = 0.14); 0 of 160 GBM bursts match as well. Source 4 is fainter than predicted. I can support about 3–5.5σ, not 6.94σ."

plot:
  mode: timeseries
  x_label: Time since onset of GRB 251115A (s); GRB 251214B shifted by its delay
  y_label: Peak-normalised net counts (256 ms)
  series:
    - label: GRB 251115A, Fermi-GBM 8-300 keV (Nov 15)
      color: "#257de0"
      style: line
      points:
        - [-1.456, 0.0613]
        - [-1.200, 0.0508]
        - [-0.944, 0.0704]
        - [-0.688, 0.1308]
        - [-0.432, 0.1142]
        - [-0.176, 0.3511]
        - [0.080, 0.6997]
        - [0.336, 1.0000]
        - [0.592, 0.9080]
        - [0.848, 0.7903]
        - [1.104, 0.5897]
        - [1.360, 0.4373]
        - [1.616, 0.4328]
        - [1.872, 0.4916]
        - [2.128, 0.3845]
        - [2.384, 0.3574]
        - [2.640, 0.3151]
        - [2.896, 0.2186]
        - [3.152, 0.2140]
        - [3.408, 0.0601]
        - [3.664, 0.1084]
        - [3.920, 0.1492]
        - [4.176, 0.1386]
        - [4.432, 0.1823]
        - [4.688, 0.9549]
        - [4.944, 0.7708]
        - [5.200, 0.4584]
        - [5.456, 0.3558]
        - [5.712, 0.2909]
        - [5.968, 0.3166]
        - [6.224, 0.2019]
        - [6.480, 0.0826]
        - [6.736, 0.0947]
        - [6.992, 0.0675]
        - [7.248, 0.1912]
        - [7.504, 0.1384]
        - [7.760, 0.1112]
        - [8.016, 0.1821]
        - [8.272, 0.1081]
        - [8.528, 0.1503]
        - [8.784, 0.1472]
        - [9.040, 0.0642]
        - [9.296, 0.0536]
        - [9.552, 0.1169]
        - [9.808, 0.1667]
        - [10.064, 0.1802]
        - [10.320, 0.1032]
        - [10.576, 0.1590]
        - [10.832, 0.1423]
        - [11.088, 0.1045]
        - [11.344, 0.1512]
        - [11.600, 0.2025]
        - [11.856, 0.0576]
        - [12.112, 0.0153]
        - [12.368, 0.1102]
    - label: GRB 251214B, Swift-BAT 15-350 keV (Dec 14)
      color: "#00b894"
      style: line
      points:
        - [-1.456, 0.1006]
        - [-1.200, 0.0990]
        - [-0.944, 0.0346]
        - [-0.688, 0.0561]
        - [-0.432, 0.0707]
        - [-0.176, 0.3897]
        - [0.080, 0.6525]
        - [0.336, 1.0000]
        - [0.592, 0.8203]
        - [0.848, 0.6903]
        - [1.104, 0.5264]
        - [1.360, 0.4508]
        - [1.616, 0.4212]
        - [1.872, 0.6343]
        - [2.128, 0.4055]
        - [2.384, 0.1984]
        - [2.640, 0.2137]
        - [2.896, 0.1431]
        - [3.152, 0.1762]
        - [3.408, 0.0759]
        - [3.664, 0.1338]
        - [3.920, 0.0906]
        - [4.176, 0.1676]
        - [4.432, 0.1611]
        - [4.688, 0.7845]
        - [4.944, 0.8643]
        - [5.200, 0.5092]
        - [5.456, 0.4420]
        - [5.712, 0.2920]
        - [5.968, 0.2969]
        - [6.224, 0.1267]
        - [6.480, 0.1672]
        - [6.736, 0.0877]
        - [6.992, 0.1413]
        - [7.248, 0.0903]
        - [7.504, 0.1175]
        - [7.760, 0.1871]
        - [8.016, 0.0410]
        - [8.272, 0.1069]
        - [8.528, 0.1505]
        - [8.784, 0.0484]
        - [9.040, 0.1332]
        - [9.296, 0.1082]
        - [9.552, 0.1167]
        - [9.808, 0.1039]
        - [10.064, 0.2192]
        - [10.320, 0.0642]
        - [10.576, 0.1488]
        - [10.832, -0.0015]
        - [11.088, 0.0625]
        - [11.344, 0.1041]
        - [11.600, 0.1459]
        - [11.856, 0.0733]
        - [12.112, 0.1336]
        - [12.368, 0.0698]

images:
  figure: findings/followups/grb-251115a-251214b-lensed/assets/spectral-lightcurve-xray-audit/fig_lc_spec.webp
  figure_caption: "(a) Peak-normalised light curves: GBM 251115A versus BAT and GBM 251214B, shifted by the delay. (b) Profile likelihood of the CPL peak energy over the matched interval. In this fit 251214B's peak energy is unconstrained, so the GCN 43120 value of 1280 keV does not by itself contradict an achromatic lens."

evidence:
  - label: Data checked
    value: "Fermi-GBM TTE + RSP2 responses, both tabulated at RA, Dec = 330.2, −9.2 (NaI ×3 + BGO ×1 per burst); Swift-BAT 64-ms rates; Swift-XRT PC events (00021874001, 01423875000–002); 27 GCN circulars; 160 long GBM bursts (CTIME) as a null sample"
  - label: Pipeline validation
    value: "GBM-team fits reproduced. 251115A Band: E_peak 43 keV, α −0.86, β −2.19 (catalogue 44, −0.87, −2.21). 251214B CPL: E_peak 328 keV (catalogue 282)"
  - label: GCN 43120 E_peak (1280 keV)
    value: "Unconstrained in my fit, as the entry already reported: a power law fits only ΔPGSTAT = 0.3 worse than the cutoff model; 1σ range of E_peak 164 keV to more than 10 MeV"
  - label: Joint spectral fit (shape tied, normalisations free)
    value: "Full interval: D = 5.77 (2 dof), bootstrap p = 0.035 (200 simulations); seven analysis variants give D = 4.3–7.2 (p = 0.03–0.12). Pulse 1: p = 0.10. Pulse 2: p = 0.53. Tail: p = 0.62. Low power: even if the GCN spectra were exactly right, only 20% of 100 simulations would reject lensing at the 99% level"
  - label: Light-curve shape
    value: "BAT (Dec 14) vs GBM (Nov 15): r = 0.962, χ² = 71.9/60 (p = 0.14) at 256 ms; with whole-bin shifts p = 0.09 (64 ms), 0.13 (256 ms), 0.22 (1 s). GBM vs GBM at 64 ms: p = 0.25 (8–50 keV) and 0.63 (50–300 keV)"
  - label: Empirical light-curve null
    value: "0 of 160 GBM long GRBs (T90 6–25 s, fluence ≥ 2.5e-6 erg cm⁻²) correlate with 251115A as well as 251214B does (maximum r = 0.80, against 0.816 for 251214B in GBM and 0.962 in BAT); rank bound p < 0.0062"
  - label: X-ray Source 4 (GCN 42733)
    value: "10.4″ from 251214B; chance probability 4.5e-4. Fainter than lensing predicts: 4 counts observed (background 0.3) vs 7–12 expected, P(≤4) = 0.007–0.15. The expected range assumes off-axis vignetting of 0.65–0.85 and a magnification of 2.6–3.4; no exposure-map calculation was done. A steady host source at ≲1.5e-13 erg cm⁻² s⁻¹ is not excluded"
  - label: Early optical
    value: "MASTER-OAFA (T0 + 80–331 s, limits 18.6–19.8, GCN 42694) would have caught image 1 at about 16 mag, but its field coverage of the target cannot be determined from public material. Later frames that did cover the target are about 2.8 mag too shallow"
  - label: Not testable
    value: "Swift pointed 150° away at 251115A's T0. No Konus-Wind circular for either burst. GECAM-B detected 251214B (GCN 43113) but its data are not public"
  - label: Significance
    value: "Light curve (p < 0.0062) × X-ray position (4.5e-4 to 8e-3) × 1–5 trials: 3.7–4.7σ; adding the short-delay factor (p = 0.0087): 4.7–5.6σ. If light-curve shape or delay helped select the pair: 2.8–3.7σ (entry's global p = 0.569 × X-ray only). Entry's own tiers: 4.82σ, 5.50σ, 6.94σ"
  - label: Bayesian odds (indicative)
    value: "P(lensed) ≈ 0.1 (pessimistic) to ≥ 0.99 (central). Priors and likelihood ratios are order-of-magnitude choices"
---

## Findings

- **Credit.** Thanks to C. Buccellato for the search, the BAT–GBM match, and for two points this audit confirms: the single-matrix `.rsp` file of 251115A is tabulated 101° from the source (the RSP2 files are correct and are what I used), and the 1280 keV peak of GCN 43120 is unconstrained.
- **The spectral objection does not rule out lensing.**
  - The circulars give E_peak = 36 ± 6 keV for 251115A (GCN 42792) and 1280 ± 80 keV for 251214B (GCN 43120). Taken at face value, that contrast would exclude an achromatic lens.
  - In a forward-folded PGSTAT fit with the RSP2 responses, 251214B's peak energy is unconstrained: the 1σ range runs from 164 keV to more than 10 MeV. This agrees with the entry.
  - A joint fit with a tied spectral shape is not rejected at the 99% level: p = 0.035 for the full interval and 0.10–0.62 for the three sub-intervals.
  - A tension of about 2σ remains, driven by the low-energy index (α = −1.43 vs −1.89). This is less favourable than the entry's "virtually identical spectra", but it is not a refutation.
  - The test has little power at 251214B's signal-to-noise, so it neither refutes nor supports lensing.
- **The light-curve match holds up.**
  - The two bursts are aligned by cross-correlation (a 0.68 s offset between the two GBM trigger-time frames). After alignment, the BAT light curve of 251214B is statistically consistent with the GBM light curve of 251115A at 64 ms, 256 ms and 1 s.
  - None of 160 comparable GBM bursts matches 251115A as well. In GBM alone the margin is small (0.816 vs a maximum of 0.80); the BAT curve, with about 9,900 net counts, gives 0.962. This is consistent with the entry's 0/282. My sample uses the same catalogue cuts with fewer bursts, run through a separate pipeline.
- **X-rays fit only moderately.**
  - Source 4 lies at the right place, but in my extraction it is about 2–3× fainter at T0 + 36 ks than 251214B's own afterglow scaled by μ = 2.6–3.4. The entry finds 5 photons and a flux ratio consistent with lensing at 0.7σ; I have not resolved the difference, and my expected counts rest on an assumed vignetting.
  - A persistent source in the galaxy at the ~1e-13 erg cm⁻² s⁻¹ level, the level of 251214B's 85–100 ks flux, would explain the November counts about as well.
- **Galaxy and geometry.**
  - The galaxy 0.55″ from the afterglow is treated as the possible or likely host in GCNs 43095, 43103, 43123 and 43131. With no redshift for the source, its role as host or lens is undecided.
  - A simple isothermal-sphere lens at z = 0.70 with the reported 1.1″ separation gives delays of 31–95 days (source redshift 3 down to 1), the same order as the observed 29.2 days. I did not re-check the entry's SIE model, the UVOT image 1, or the VLT astrometry.
- **Significance.**
  - The entry gives three tiers: 4.82σ, 5.50σ and 6.94σ. My range overlaps the first two. I cannot support 6.94σ from what I tested: it includes a UVOT factor I have not re-checked, and a waveform null built from GBM–GBM pairs, which is not a like-for-like reference for a BAT–GBM correlation.
  - What I cannot tell from the public description is whether light-curve shape or delay entered the ranking that selected this pair. That decides between the tiers above.
  - The rank bound from 160 bursts cannot go below 0.0062, so the light-curve term is a limit, not a measurement.
- **Decisive next steps:**
  - MASTER-OAFA's coverage map for T0 + 80 s, which would detect image 1 or exclude it by more than 2 mag;
  - an absorption or emission redshift above z = 0.70 for the afterglow or the blue component;
  - HST imaging of the predicted counter-image.
- Status: still a candidate, and a better-supported one than I expected. Not confirmed.
- **Update (paper):** The full analysis is now a paper: Mathur 2026, "Candidate Lensed GRB Pair 251115A/251214B Survives Independent Tests at About 3–4σ", https://doi.org/10.5281/zenodo.25126070.
- **Revisions vs this note:** with Fisher's method and without the p_global factor, the significance is 2.7–4.1σ (up to 4.6σ with the delay factor), so "about 3–4σ" replaces "about 3–5.5σ". With the XRT team's corrected rate, Source 4 agrees with the entry's flux ratio and is only moderately fainter than ours. GRB 251115A prefers a Band spectrum, and the Band shared-shape fit shows no tension (p = 0.34).
- **Status unchanged:** a serious candidate, not confirmed. The decisive tests are MASTER's T0+80 s coverage, a redshift, and HST/JWST imaging of the counter-image. Credit for the candidate goes to C. Buccellato.
