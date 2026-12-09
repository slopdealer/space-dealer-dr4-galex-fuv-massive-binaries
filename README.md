# Gaia DR4 high-mass-function binaries with GALEX ultraviolet: circular orbits in ultraviolet-excess systems and candidate dark massive companions (AS-021)

> **Wording revised 9 December 2026.** The title and summary now state what was measured and credit earlier work. Earlier archived versions keep the title they were published under.

**Author:** Sean Russell (Space Dealer, Slop Dealer Research Institute, Perth, WA, Australia)
**Paper:** https://slopdealer.com/research/papers/as-021/
**Published:** 2026-12-07

> **Correction notice (9 December 2026).** 1 object is relabelled after a SIMBAD re-check; prior designations are credited for 2 catalogued objects. See the [notice at the end of this file](#correction-notice-9-december-2026) and `data/prior_identifications_20261209.csv`. The text, tables and figures of this release are otherwise unchanged, and the archived Zenodo record predates this notice.

> **Note (9 December 2026).** Some objects in this study have existing catalogue entries that the text does not mention. See [Further catalogue entries](#further-catalogue-entries-9-december-2026) below.

> **Standard checks notice (9 December 2026).** Notes are added for 4 objects. See the [notice in this file](#standard-checks-notice-9-december-2026) and `data/standard_checks_20261209.csv`. The text, tables and figures of this release are otherwise unchanged, and the archived Zenodo record predates this notice.

## Summary

A cross-modal Gaia DR4 x MAST GALEX Far-UV/Near-UV survey of `1,017` bright (`G <= 13.8`), high-Galactic-latitude (`|b| >= 15 deg`) high-mass-function (`f(M) >= 0.20 M_sun`) `AstroSpectroSB1` (`474`) and `SB1` (`543`) binaries drawn from the `16,795`-star `f(M) >= 0.12 M_sun` parent pool, establishing:

1. **6.17x Post-Mass-Transfer Circularization Excess (`P >= 30 d`):** `14/26` (`53.8%`, median `e = 0.0285`) of GALEX FUV-excess binaries are dead-circular (`e <= 0.05`) versus `136/855` (`15.9%`, median `e = 0.2203`) of FUV-normal binaries (`OR = 6.17`, Fisher `p = 1.47e-5`; `OR = 7.30`, `p = 1.03e-5` at `P >= 50 d`), surviving bright-star GALEX saturation filtering (`< 13.5 mag`, `OR = 6.06`, `p = 2.43e-4`) and strict FUV/NUV sky-footprint controls (`OR = 3.42-5.21`).
2. **4-Modal Optical `fluxratio` Dissection (`MW p = 4.56e-3`):** Across `474` `AstroSpectroSB1` binaries, FUV-excess systems have median `fluxratio = 0.2384` (`13/16 = 81.2% >= 0.10`) versus `0.0963` (`48.3%`) for FUV-normal binaries, cleanly separating luminous composite `G/K + B/A` giants and `2+1` hierarchical triples (such as `DR4 4083352371844273024` at `889 d, e = 0.0032` and `eRASS1`-bright inner-EB triple `DR4 5566728797637156352`) from optically dark massive companions.
3. **Jensen Equal-Mass Twin-MS Convexity Bound (`6/23` Compact-Remnant Candidates):** Among `23` optically dark (`fluxratio <= 0.08`, `M_2 >= 1.1 M_sun`) `AstroSpectroSB1` binaries with `GALEX FUV` detections, `22/23` violate a single main-sequence companion and `22/23` (`M_FUV0 > +2.5`) exclude a `1.5-3.0 M_sun` stripped-envelope helium star, while `17/23` remain compatible with an equal-mass `2+1` inner MS pair. Exactly `6/23` beat the strict Jensen convexity lower bound (`fluxratio_upper < fr_twin_ms`), implying at least one compact remnant only if the primary masses and flux ratios are exact (no errors propagated; two flux ratios are negative, and Gaia's p_dark favours luminous companions for 2565373864137735040 and 6453094358292937984) (`HIP 22757` `1.740 M_sun`, DR4 `1874164131285937408` `1.514 M_sun`, `5446310318525312768` `1.360 M_sun`, `1106573382943852032` `1.349 M_sun`, `6453094358292937984` `1.237 M_sun`, and `2565373864137735040` `1.143 M_sun`).
4. **Direct `GALEX` Far-UV Thermometer for Chandrasekhar-Mass Remnants:** At identical companion mass (`1.349` vs `1.360 M_sun`), `DR4 1106573382943852032` (Paliwal 2026) shows an unsaturated `0.22"` `GALEX FUV = 19.103, NUV = 18.164` (`FUV - NUV = +0.939`, `M_FUV0 = +11.34`, `+2.59 mag` excess), consistent with a hot relativistic `1.35 M_sun` ultra-massive WD or with chromospheric activity of the G8V primary (a VSX rotational variable) (`R = 0.0032 R_sun`, `T_eff ~ 32,260 K`, testable against G8V chromospheric activity), whereas `DR4 5446310318525312768` (`M_FUV0 = +13.74`, `FUV - NUV = +5.67`, `eRASS1`-quiet) caps any WD at `T_eff <= 19,021 K` or favors a cold neutron star.

## Quick Verification

```bash
python verify_dr4_galex_fuv_binaries_bundle.py
```

Requires only the Python 3 standard library (`16/16` checks passing).

## Correction notice (9 December 2026)

An error was found in the automated SIMBAD lookup used across this programme: it could miss existing identifications. Every catalogue object from this study has now been re-checked against SIMBAD within 3 arcseconds. Of the 3 objects with a specific SIMBAD type or at least five references: **1** is already known in the literature as the same kind of object and is now listed as an independent recovery, not a discovery; **2** are catalogued objects for which this study reports a property not listed in SIMBAD; their status is unchanged and the prior designation is credited below. Objects marked as named in the original text were already identified by a prior designation in this paper; for those, only the catalogue label changes. The text, tables and figures of this release are otherwise unchanged from the original publication. Machine-readable copy: `data/prior_identifications_20261209.csv`. The corrected object catalogue is at https://slopdealer.com/research/catalog/.

| Gaia DR4 source ID | Name in this study | SIMBAD identifier | SIMBAD type | References | Status and note |
| --- | --- | --- | --- | --- | --- |
| `5446310318525312768` | Jensen-Remnant DR4 312768 | CD-35 6227 | spectroscopic binary | 5 | **Known Object (Independent Recovery).** Already in the literature as Gaia DR3 astrometric binary flagged with probable compact companion (SIMBAD: CD-35 6227, 5 references). This row is an independent recovery, not a new discovery. |
| `4880141987191199232` | HIP 22757 | HD 31332 | spectroscopic binary | 19 | Status unchanged. Named in the original text as HIP 22757. |
| `6453094358292937984` | Jensen-Remnant DR4 937984 | HD 200838 | spectroscopic binary | 11 | Status unchanged. |

## Further catalogue entries (9 December 2026)

The SIMBAD re-check recorded elsewhere in this file searched within 3 arcseconds of the Gaia 2016 position. That radius misses stars with large proper motions, and that re-check did not include the variable-star catalogues. A further check run on the same day found the additional entries below. The check searched SIMBAD at the year-2000 position of each star and matched positions against AAVSO VSX, the ASAS-SN variable star catalogue, the ZTF catalogue of periodic variables (Chen et al. 2020) and the Multiple Star Catalog (Tokovinin 2018).

Where the text above describes one of these objects as uncatalogued, new, absent from VSX or unclassified, this table supersedes that description. The measurements reported in this study are not changed by this section.

| Gaia DR4 source ID | Name used in this study | Existing entry | Catalogue | Listed type | Separation (arcsec) |
|---|---|---|---|---|---|
| `1106573382943852032` | Jensen-Remnant DR4 852032 | Gaia DR3 1106573382943852032 | AAVSO VSX | ROT | 0.20 |

## Standard checks notice (9 December 2026)

Every catalogue object of this programme has been re-examined with a set of standard astronomical checks: orbit and velocity consistency, lens geometry, contamination of the image by neighbouring sources, and comparison with catalogues published by other groups. 4 objects of this study are affected: for **4** a note is added and the status is unchanged. The text, tables and figures of this release are otherwise unchanged from the original publication. Machine-readable copy: `data/standard_checks_20261209.csv`. The corrected object catalogue is at https://slopdealer.com/research/catalog/.

| Gaia DR4 source ID | Name in this study | Status | Note |
| --- | --- | --- | --- |
| `1106573382943852032` | Jensen-Remnant DR4 852032 | Unchanged: Known Object (Independent Recovery) | First identified as a dark Chandrasekhar-mass companion candidate by Paliwal (2026); listed in AAVSO VSX as a rotational variable. The Gaia scatter is at the 89.7th percentile of 78 stars of the same magnitude (99th needed to call it variable), so the quoted variability is consistent with measurement noise. |
| `2565373864137735040` | Jensen-Remnant DR4 735040 | Unchanged: Under Review (Failed Standard Check) | The orbit was first published in the Gaia DR3 non-single-star catalogue (Gaia Collaboration, Arenou et al. 2023), and Gaia's DR4 validation table gives a dark-companion probability of only 0.08. Gaia's probability that the companion is dark is 0.08, below 0.1, so the companion is probably a luminous star. |
| `5446310318525312768` | Jensen-Remnant DR4 312768 | Unchanged: Known Object (Independent Recovery) | This star was already a Gaia DR3 compact companion candidate (Ganguly et al. 2023; spectroscopic follow-up sample of arXiv:2608.06453, with a 867 day orbit and a 1.39 solar mass companion). This star is in the Mueller-Horn et al. (2026, A&A 709, A62) catalogue of Gaia DR3 dormant compact-object binary candidates (main-sequence sample), which infers a companion of 1.07 (+0.50, -0.34) solar masses from the Gaia DR3 velocity scatter. |
| `6453094358292937984` | Jensen-Remnant DR4 937984 | Unchanged: Under Review (Failed Standard Check) | A known spectroscopic binary candidate (Birko et al. 2019) with a 330 day orbit in Gaia DR3 (Gaia Collaboration, Arenou et al. 2023); Gaia's DR4 validation table gives a dark-companion probability of only 0.06. Gaia's probability that the companion is dark is 0.06, below 0.1, so the companion is probably a luminous star. |

## Acknowledgements

This work uses public data from the European Space Agency mission Gaia, processed by the Gaia Data Processing and Analysis Consortium (DPAC); the eROSITA all-sky survey (eRASS1) on the Spectrum-Roentgen-Gamma mission; the Zwicky Transient Facility; the SIMBAD database and the VizieR catalogue service, operated at CDS, Strasbourg; the AAVSO International Variable Star Index (VSX); the GALEX mission; the All-Sky Automated Survey for Supernovae; the Multiple Star Catalog (Tokovinin). Earlier designations and papers for individual objects are credited in the tables and notes above.
