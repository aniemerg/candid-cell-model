"""Capacity scenarios per competent polypeptide in s^-1.

Numbers below are transferred ceilings. See calibration/hela/human_gem/
kinetic_data/enzyme_measurements.csv for assay context and conversions.
An enzyme in this compartment can operate more slowly than a purified site.
The two extreme bundles are sensitivity calculations, not confidence limits.
"""

# Nominal capacity per active chain. The assumed 50% competent fraction
# is applied once, at the protein-to-compartment boundary. For example,
# about 0.65 million LAT1 light chains at 20/s give a common capacity of
# 39 fmol/cell/h. See transport_data/README.md for borrowed transport
# scales, the HeLa net exchange data and distinct gross-tracer assays.
ASSUMED_S = dict(
    LAT1=20.0,
    LAT3=30.0,
    xCT=40.0,
    CAT=110.0,
    SNAT=60.0,
    EAAT=50.0,
    CTL=50.0,
    MPC=600.0,
    RPIA=50.0,
    ALDH18A1=20.0,
    # Per assembled complex at 25 C (Sci Adv eadn4582).
    # MDH isoenzymes use the default assumed ceiling.
    PDC=600.0,
)
DEFAULT_S = 20.0
SCENARIOS = ("mixed", "assay_low", "assay_high")


def turnovers(family, genes, scenario):
    """Turnovers in the order of the quantified products for this group."""
    k = SCENARIOS.index(scenario)
    # CDP reduction with the other subunit in excess. Aye & Stubbe,
    # doi:10.1073/pnas.1013274108. Approximate midpoint or extremes
    # of each chain-specific range. RRM2B borrows RRM2. Transfer the
    # resulting common capacity to all four diphosphate substrates.
    rates = {
        # Recombinant human GS, radioactive glutamate and ammonia.
        # PMC1218900. Specific activity per 42.064 kDa polypeptide.
        "GLUL": (15.9 * 42.064 / 60,) * 3,
        # Human glutamate-cysteine ligase plus modifier, cysteine
        # titration at pH 8, Table 2, doi:10.1021/bi200708w.
        # Transfer the apparent specific activity with a 103.49 kDa
        # heterodimer denominator. Alternatives use catalytic chain only
        # or the higher Vmax from varying ATP. See kinetic_data/.
        "GCLC": (1.23 * 103.49 / 60, 1.23 * 72.77 / 60, 2.38 * 103.49 / 60),
        "GCLM": (1.23 * 103.49 / 60, 1.23 * 72.77 / 60, 2.38 * 103.49 / 60),
        # Human GSS with gamma-glutamyl-aminobutyrate, PMID 21771585.
        "GSS": (15.68,) * 3,
        # Recombinant human ACC1 and ACLY, saturating substrate
        # ceilings. Cheng et al. PMID 16854592, table of conversions
        # doi:10.1042/BSR20222496 and doi:10.1021/bi300611s.
        "ACACA": (10.1, 10.1, 10.1),
        "ACLY": (2.4, 2.4, 2.4),
        # 440 nmol NADPH/min/mg across ~273 kDa human FASN chains
        # (PMC2442872 Table II). Each two reductions buys one extension.
        # The limiting repeated step MAR02151 is needed 7 times per C16.
        # Assembly into working dimers is included in the active fraction.
        "FASN": (440 * 0.273 / 60 / 2,) * 3,
        # ASCT2 serine recovery in HEK293 (PMC8773628 Fig 6). Borrow
        # across the five supported substrates in transport_data/.
        "SLC1A5": (75.0, 75.0, 75.0),
        "RRM1": (1.165, 0.98, 1.35),
        "RRM2": (2.665, 2.25, 3.08),
        "RRM2B": (2.665, 2.25, 3.08),
        # Full-length human alpha2 or alpha1, beta without or with
        # PKA. doi:10.1016/j.jmb.2006.08.084; 10.1371/journal.pone.0154702
        "CHKA": (83.1, 18.6, 83.1),
        "CHKB": (30.10, 30.10, 48.25),
        # Glycerol-3-P or palmitoyl-CoA varied. Transfer only to GPAM.
        # Other GPATs retain their assumed rates. doi:10.1038/s41594-022-00884-7
        "GPAM": (3.0, 3.0, 4.8),
        # Human G6PD and PGD. doi:10.3390/ijms161226124,
        # 10.1016/S0300-9084(75)80308-7, 10.3109/14756360903257900
        "G6PD": (233.0, 233.0, 233.0),
        # Human TKT acting on X5P at 30 C (PMID 20667822). Borrow
        # the rate in reverse for both reactions. Low uses tagged TKT.
        "TKT": (6.3, 3.1, 6.3),
        "PGD": (17.7, 11.6, 17.7),
        # Human ALT2, varying pyruvate or glutamate in alanine-forming
        # direction, doi:10.3892/ijmm_00000173. No measured matrix pools.
        "GPT2": (86.7, 86.7, 155.0),
        # ASNS, vary Asp or Gln (other substrate abundant). Human WT
        # enzyme, apparent PPi production. doi:10.1038/s41467-024-54912-9
        "ASNS": (0.83, 0.49, 0.83),
        # Strong dependence on quinone and assay membrane. Keep an
        # assumed effective envelope between Q10 and decylubiquinone
        # ceilings in the mixed case. doi:10.1080/15257770.2021.2023749
        "DHODH": (DEFAULT_S, 2.2, 45.7),
        # A hamster CPS-II coupled assay at high PRPP (0.49/s) and a
        # human isolated DHOase at pH 5.5 (3.19/s) have markedly different
        # contexts. Neither describes the whole human complex in vivo.
        # Use the CPS-II transfer only in the conservative bundle.
        # doi:10.1093/nar/gkh789, 10.1016/j.str.2013.10.016
        "CAD": (DEFAULT_S, 0.49, DEFAULT_S),
    }
    fallback = ASSUMED_S.get(family, DEFAULT_S)
    return tuple(rates[g][k] if g in rates else fallback for g in genes)
