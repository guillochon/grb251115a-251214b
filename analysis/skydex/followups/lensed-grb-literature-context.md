---
parent: grb-251115a-251214b-lensed
id: lensed-grb-literature-context
title: "What the literature has claimed about lensed GRBs: no confirmed case, and every earlier claim is a within-burst echo"
kind: follow-up
author: James Guillochon (@guillochon)
date: "2026-12-12"
summary: >-
  No lensed GRB has been confirmed. Earlier claims (GRB 950830, 200716C, 210812A, 090717A and others) are echoes
  seconds apart inside one burst, and re-tests rejected them. Searches for separate bursts days apart found nothing,
  so this pair would be the first.

reproduce:
  command: "python3 findings/followups/grb-251115a-251214b-lensed/code/lensed-grb-literature-context/verify_refs.py"
  files:
    - path: findings/followups/grb-251115a-251214b-lensed/code/lensed-grb-literature-context/verify_refs.py
      label: Pulls title, first author, year, DOI and journal reference from the arXiv API for every arXiv paper cited here
    - path: findings/followups/grb-251115a-251214b-lensed/code/lensed-grb-literature-context/refs.csv
      label: Output of verify_refs.py (22 papers)
  data_inputs: >-
    arXiv API (export.arxiv.org). The search itself used keyword and semantic searches of arXiv abstracts
    ("lensed gamma-ray burst", "gravitationally lensed GRB", "GRB lensing candidate", "lensed GRB millilensing",
    "lensed GRB echo time delay", "macrolensed gamma-ray burst", "lensed gamma-ray burst pair", and the names of
    each claimed burst), run on 2026-12-12; the three pre-arXiv papers were checked in SciX/ADS.

evidence:
  - label: Confirmed lensed GRBs
    value: "None. Levan et al. 2025 (arXiv:2503.19977) and Ryczanowski et al. 2026 (arXiv:2604.06311) both state that no lensed GRB has been confirmed"
  - label: Earlier claims (echoes inside one burst, delays of seconds)
    value: "GRB 950830, 200716C, 210812A, 090717A, 081126A, 081122A, 110517B, 201104A; lens masses about 10⁴–10⁷ M☉"
  - label: Re-tests of those claims
    value: "Zhao et al. 2025 (arXiv:2508.21413) reject all six bursts they retested; Mukherjee & Nemiroff 2021, 2023 find energy-ratio or light-curve mismatches, the latter at 3.0σ (950830), 8.3σ (090717A) and 8.3σ (200716C)"
  - label: Searches for separate bursts days to months apart (galaxy lenses)
    value: "BATSE (Li et al. 2014), early Fermi GBM (Veres et al. 2009) and 11 years of Fermi GBM, about 2,700 bursts (Ahlgren & Larsson 2020): no convincing candidate"
  - label: Expected rate and delay for galaxy lenses
    value: "Mao 1992: 0.05–0.4% of bursts, median delay about 1 month (h⁻¹); Grossman & Nowak 1994: median delay about 7 days"
  - label: Gamma-ray lensing delays actually measured
    value: "Only in blazars: PKS 1830−211 (27.5 ± 1.3 d at 3σ, Barnacka et al. 2011; Buson et al. 2025) and B0218+357 (Cheung et al. 2014)"
---

## Findings

This follow-up places the parent claim in the published record. It adds no new data. I searched arXiv abstracts by keyword and by meaning on 2026-12-12, read the abstracts of the 27 papers that bear on lensed GRBs, and checked the 22 cited arXiv papers against the arXiv API (`refs.csv`). No paper in the search mentions GRB 251115A or GRB 251214B.

### 1. Galaxy lensing of GRBs was predicted early, and the first claim was a magnetar
- Paczyński 1986 (ApJ 308, L43) proposed that GRBs are cosmological. He suggested that three bursts with identical spectra from B1900+14, 10 hours to 3 days apart, were one event imaged several times by a lens. B1900+14 is the source now known as the soft gamma repeater SGR 1900+14, a Galactic magnetar (Mereghetti 2008, arXiv:0804.0250). Paczyński 1987 (ApJ 317, L51) made the same proposal, with microlensing, for GB 790107, now SGR 1806−20 (Laros et al. 1987, ApJ 320, L111).
- Mao 1992 (ApJ 389, L41) found that 0.05–0.4% of cosmological bursts should be lensed by galaxies, with a median delay of about 1 month (h⁻¹). Grossman & Nowak 1994 (arXiv:astro-ph/9401047) predicted a median delay of about 7 days and warned that BATSE would catch both images inefficiently. Nowak & Grossman 1994 (arXiv:astro-ph/9401046) showed that faint, intrinsically similar bursts can be falsely identified as lensed pairs.
- The parent's 29.2-day delay sits in the range these papers predict for galaxy lenses.

### 2. Every claimed detection so far is an echo inside a single burst
These claims involve two pulses seconds apart in one trigger, explained by a compact lens of 10⁴–10⁷ M☉, not by a galaxy.

| Burst | Claim | Re-test |
|---|---|---|
| GRB 950830 (BATSE) | Paynter et al. 2021 (arXiv:2103.15414): (1+z_l) M_l = 5.5 (+1.7/−0.9) × 10⁴ M☉, read as an intermediate-mass black hole | Mukherjee & Nemiroff 2021 (arXiv:2105.05764): pulse ratio differs in one energy channel at >90% confidence; 2023 (arXiv:2301.09436): light curves differ at 3.0σ |
| GRB 200716C | Wang et al. 2021 (arXiv:2107.10796); Yang et al. 2021 (arXiv:2107.11050): delay about 1.92 s, false-alarm probability about 0.07% | Mukherjee & Nemiroff 2023: light curves differ at 8.3σ; Zhao et al. 2025 (arXiv:2508.21413): rejected |
| GRB 210812A | Veres et al. 2021 (arXiv:2110.06065): episodes 33.3 s apart, flux ratio about 4.5, lens about 10⁶ M☉ | Zhao et al. 2025: rejected |
| GRB 090717A | Kalantari et al. 2021, 2022 (arXiv:2105.00585, 2205.05278): lens (4.2 ± 6.6) × 10⁶ M☉ (redshifted), confirmed at 1σ | Mukherjee & Nemiroff 2023: energy ratio differs at >90%, light curves at 8.3σ; Zhao et al. 2025: rejected |
| GRB 081126A, 081122A, 110517B | Lin et al. 2021 (arXiv:2112.07288): candidates from about 3,000 Fermi GBM bursts | Zhao et al. 2025: rejected |
| GRB 201104A | Wang et al. 2022 (arXiv:2205.02982): proposed lensed short burst | Not retested in the papers found |

- Zhao et al. 2025 applied light-curve, photon-count hardness, duration, spectral-lag, pulse-shape and spectral tests. Each of the six bursts they retested failed at least one test.
- The lesson for the parent: a high light-curve correlation alone has never held up. Every earlier claim failed when someone tested whether the brightness ratio is the same in every energy band. The parent's flat 2.64 ± 0.23 ratio across 8–320 keV, and the follow-ups that repeat it on raw GBM and BAT data, address exactly this test.

### 3. Searches for separate bursts days apart have all been null
- Veres et al. 2009 (arXiv:0912.3928, early Fermi data), Li et al. 2014 (arXiv:1406.3102, BATSE) and Ahlgren & Larsson 2020 (arXiv:2006.07095, about 2,700 Fermi GBM bursts over 11 years) found no convincing pair.
- Ahlgren & Larsson found that their most similar pairs were single-pulse bursts, best explained by bursts resembling each other by chance. They also found that measurement errors and photon noise can make two genuinely lensed images look different. Both points bear on how to read the parent's empirical null of real GBM pairs.
- Ryczanowski et al. 2026 (arXiv:2604.06311) matched Swift XRT bursts to galaxy clusters and found 17 within 2′ of a cluster. Of these, 14 are at, or consistent with, a higher redshift than the cluster, so they are magnified to some degree, with μ < 10 for all but one. None was reported as split into multiple images.

### 4. Points from reviews that bear on the parent claim
- Levan et al. 2025 (arXiv:2503.19977) review the field and state that no lensed GRB is unambiguous. They note that GRB jets have structure on small scales, so lensing of a GRB may not look the same at all energies. A flat ratio across energies therefore supports lensing, but a mismatch would not by itself rule it out.
- Gamma-ray lensing delays have been measured only for blazars, which are long-lived and repeat: PKS 1830−211 (27.5 ± 1.3 d at 3σ, Barnacka et al. 2011, arXiv:1011.4498; remeasured by Buson et al. 2025, arXiv:2511.19419) and B0218+357 (Cheung et al. 2014, arXiv:1401.0548).

### Conclusion
- The parent's statement that no multi-day, galaxy-scale lensed GRB has been confirmed matches the literature. If confirmed, this pair would be the first of its kind and the first lensed GRB of any kind to survive scrutiny.
- The record of earlier claims argues for weighting the energy-by-energy tests and the independent re-analyses over the headline correlation.

### Limits
- I searched arXiv abstracts, not full texts. Conference abstracts, GCN Circulars and non-arXiv journals could hold further claims.
- The 1986–1992 papers predate arXiv. I checked them in SciX/ADS (bibcodes 1986ApJ...308L..43P, 1987ApJ...317L..51P, 1992ApJ...389L..41M, 1987ApJ...320L.111L), so `verify_refs.py` does not cover them.
