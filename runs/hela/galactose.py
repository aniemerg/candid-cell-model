"""One cytosolic UDP-Gal pool for QTGAL and a finite Golgi glycan cohort.

Amounts are in U per reference cell, with 1 U = cytosol_pl amol. A Golgi
amount is divided by its lumen volume in pL after conversion to amol, so
luminal micromolar constants use a different scale from cytosolic ones.
The shared expression program supplies and retires the active proteins.
"""

from dataclasses import dataclass
import math
from typing import ClassVar

import numpy as np


GENES = (
    ("GALE", "Q14376"),
    ("SLC35A2", "P78381"),
    ("SLC35A3", "Q9Y2D2"),
    ("B4GALT1", "P15291"),
    ("B4GALT2", "O60909"),
    ("B4GALT3", "O60512"),
    ("B4GALT4", "O60513"),
    ("B4GALT5", "O43286"),
    ("B4GALT7", "Q9UBV7"),
    ("B3GALT6", "Q96L58"),
    ("GALNT1", "Q10472"),
    ("C1GALT1", "Q9NS00"),
    ("B3GNT2", "Q9NY97"),
    ("ENTPD4", "Q9Y227"),
    ("ENTPD6", "O75354"),
    ("CANT1", "Q8WVQ1"),
)

HEX_DONORS = ("cyt_udp_glc_u", "golgi_udp_gal_u")  # plus the shared cytosolic UDP-Gal
HEXNAC_DONORS = (
    "cyt_udp_glcnac_u", "cyt_udp_galnac_u", "golgi_udp_glcnac_u", "golgi_udp_galnac_u",
)
URIDINE = HEX_DONORS + HEXNAC_DONORS + ("cyt_udp_u", "cyt_ump_u", "golgi_udp_u", "golgi_ump_u")
# Separate accessible glycan cohorts. Each site stays in one stage through
# Golgi processing, so alternate reactions can draw down the same amount.
SITES = (
    "n_glcnac_u", "n_lacnac_u", "bare_o_u", "o_galnac_u", "core1_u",
    "glccer_u", "laccer_u", "lc3cer_u", "nlc4cer_u", "xyl_ser_u", "gal_xyl_u", "linker_u",
)
INPUT_SITES = ("n_glcnac_u", "bare_o_u", "glccer_u", "lc3cer_u", "xyl_ser_u")
STAGES = URIDINE + ("golgi_phosphate_u",) + SITES + (
    "gal_incorporated_u", "hexnac_incorporated_u", "fed_hex_u", "fed_hexnac_u", "exited_sites_u",
)
INDEX = {name: i for i, name in enumerate(STAGES)}


def saturation(amount, half):
    return amount / (half + amount)


@dataclass(frozen=True)
class Transfer:
    label: str
    enzyme: str
    donor: str
    site: str
    product: str
    turnover_h: float
    donor_half_uM: float
    site_half_uM: float


GAL = "golgi_udp_gal_u"
GALNAC = "golgi_udp_galnac_u"
GLCNAC = "golgi_udp_glcnac_u"
TRANSFERS = (
    # l11_b4galt1 and PMID 821753, human milk enzyme and glycopeptides.
    # Estimate effective saturation (25 µM donor, 60/h per site) for the
    # mature HeLa Golgi fraction. Tethered acceptor midpoints are assumed.
    Transfer("b4galt1", "B4GALT1", GAL, "n_glcnac_u", "n_lacnac_u", 60.0, 25.0, 20.0),
    # l02_b4galt2, PMIDs 9405390/11588157, UDP-Gal Km 0.011 mM.
    # Use the LacNAc step alone and borrow its effective turnover above.
    Transfer("b4galt2", "B4GALT2", GAL, "n_glcnac_u", "n_lacnac_u", 60.0, 11.0, 20.0),
    # l02_b4galt3, RHEA:22932 and 31499. A single B4GALT3 pool serves
    # both acceptors. B4GALT4 (PMID 9792633) shares Lc3Cer with it.
    # The effective donor and membrane acceptor constants are assumed.
    Transfer("b4galt3_n", "B4GALT3", GAL, "n_glcnac_u", "n_lacnac_u", 60.0, 25.0, 20.0),
    Transfer("b4galt3_lipid", "B4GALT3", GAL, "lc3cer_u", "nlc4cer_u", 60.0, 25.0, 20.0),
    Transfer("b4galt4", "B4GALT4", GAL, "lc3cer_u", "nlc4cer_u", 60.0, 25.0, 20.0),
    # l02_b4galt5 and l11_b4galt6. Borrow the measured apparent UDP-Gal
    # 0.5 µM and GlcCer 3 µM from human kidney membranes (PMID 3099851),
    # with isoform and membrane presentation unresolved. Use apparent site
    # concentration per lumen volume for the accessible lipid fraction.
    Transfer("b4galt5", "B4GALT5", GAL, "glccer_u", "laccer_u", 60.0, 0.5, 3.0),
    # l02_b4galt7, RHEA:15297 and 11780. Use the unphosphorylated path.
    # doi:10.1042/BJ20081093 Table 2 reports apparent 0.31 mM UDP-Gal
    # and 0.16 mM 4MU-Xyl Km values for the human membrane enzyme in
    # HeLa extracts, with 68/min turnover for the purified MBP fusion.
    # Borrow both acceptor and turnover as proxies for tethered Xyl-Ser.
    Transfer("b4galt7", "B4GALT7", GAL, "xyl_ser_u", "gal_xyl_u", 60 * 68.0, 310.0, 160.0),
    # Borrow the ~230-fold weaker Gal-Xyl occupancy measured relative to
    # phospho-Gal-Xyl (PMC4226115). Absolute half-points are illustrative.
    Transfer("b3galt6", "B3GALT6", GAL, "gal_xyl_u", "linker_u", 60.0, 25.0, 230 * 20.0),
    # l01_galnt1, EC 2.4.1.41 and PMID 8181460. Restrict to a common
    # eligible O-site cohort, with effective constants as for B4GALT1.
    # C1GALT1 assumes competence after COSMC-assisted maturation.
    Transfer("galnt1", "GALNT1", GALNAC, "bare_o_u", "o_galnac_u", 60.0, 25.0, 20.0),
    Transfer("c1galt1", "C1GALT1", GAL, "o_galnac_u", "core1_u", 60.0, 25.0, 20.0),
)


@dataclass(frozen=True)
class GalactoseFlux:
    dstate_h: np.ndarray
    udp_gal_change_u_h: float
    readouts: dict[str, float]


@dataclass(frozen=True)
class Galactose:
    stages: ClassVar[tuple[str, ...]] = STAGES
    chemistry: bool = True
    # HeLa nocodazole-treated Golgi volume 13.5 µm³ (PMC4394477). Use
    # 0.0135 pL as an effective accessible HeLa lumen for this scenario.
    golgi_pl: float = 0.0135
    # Effective upstream supply of already activated sugars after other
    # clients, including the existing glycogen balance. No local ATP or
    # glycogen charge. The illustrative rates are shared by on/off arms.
    udp_glc_supply_u_h: float = 1.0
    udp_glcnac_supply_u_h: float = 0.5
    # Initial UDP-Gal comes from the existing HeLa state (30 U), unless
    # the cell uses this option for a matched depletion experiment.
    initial_udp_gal_u: float | None = None
    initial_udp_glc_u: float = 90.0  # starts near assumed 3:1 UDP-Glc:Gal ratio
    # HT29 estimate ~8e7 UDP-GlcNAc molecules/cell (PMC2597562) is ~141 U
    # at 0.94 pL. Choose 100 U here, with a smaller assumed GalNAc share.
    initial_udp_glcnac_u: float = 100.0
    initial_udp_galnac_u: float = 10.0
    initial_golgi_ump_u: float = 0.1  # seed one finite exchangeable nucleotide pool
    # Effective incoming accessible sites, not whole-cell glycoprotein
    # or glycolipid synthesis. Same boundary per class in on/off arms.
    site_supply_u_h: float = 0.25
    initial_site_u: float = 0.25
    dispatch_h: float = 3.0  # l11_b4galt1 illustrative 0.5/T at 10 min per T
    reverse_exchange: bool = True

    def __post_init__(self):
        values = (
            self.udp_glc_supply_u_h, self.udp_glcnac_supply_u_h,
            self.initial_udp_glc_u, self.initial_udp_glcnac_u, self.initial_udp_galnac_u,
            self.initial_golgi_ump_u, self.site_supply_u_h, self.initial_site_u, self.dispatch_h,
        )
        if self.initial_udp_gal_u is not None:
            values += (self.initial_udp_gal_u,)
        if not all(math.isfinite(v) and v >= 0.0 for v in values):
            raise ValueError("Golgi amounts and rates must be finite and nonnegative")
        if not math.isfinite(self.golgi_pl) or self.golgi_pl <= 0.0:
            raise ValueError("Golgi lumen volume must be positive")

    def initial(self):
        x = np.zeros(len(STAGES))
        x[INDEX["cyt_udp_glc_u"]] = self.initial_udp_glc_u
        x[INDEX["cyt_udp_glcnac_u"]] = self.initial_udp_glcnac_u
        x[INDEX["cyt_udp_galnac_u"]] = self.initial_udp_galnac_u
        x[INDEX["golgi_ump_u"]] = self.initial_golgi_ump_u
        for site in INPUT_SITES:
            x[INDEX[site]] = self.initial_site_u
        return x

    def flux(self, state, *, active_u, udp_gal_u, qtgal_u_h, growth_h, cytosol_pl):
        """Return only the UDP-Gal correction to the existing QTGAL debit.

        `active_u` gives assembled active chain equivalents by gene, with
        one catalytic site per subunit of the GALE dimer. `qtgal_u_h` is
        the existing salvage rate. Its coproduct enters cytosolic UDP once.
        """
        x = dict(zip(STAGES, state, strict=True))
        # Keep signed amounts for balance diagnostics and dilution. Clamp
        # rate inputs so small solver undershoots do not reverse a reaction.
        available = {name: max(0.0, value) for name, value in x.items()}
        enzyme = {gene: self.chemistry * max(0.0, active_u[gene]) for gene, _ in GENES}
        gamma = cytosol_pl / self.golgi_pl
        lumen = {name: gamma * available[name] for name in (*URIDINE, *SITES)
                 if name.startswith("golgi_") or name in SITES}
        gal_c = max(0.0, udp_gal_u)
        glc_c = available["cyt_udp_glc_u"]
        glcnac_c = available["cyt_udp_glcnac_u"]
        galnac_c = available["cyt_udp_galnac_u"]

        # Timson 2005 Table 1 (doi:10.1111/j.1742-4658.2005.05017.x):
        # purified human GALE UDP-Gal Km 69 µM and kcat 36/s toward Glc.
        # Match a Glc:Gal equilibrium of 3:1 via an assumed Glc midpoint
        # of 207 µM and equal maximal rates. The acetylated pair uses
        # provisional 100 µM half-points, equal equilibrium and 10% of
        # the hexose turnover. Both reactions retain enzyme-bound NAD.
        # PMC6996900 supports the two activities and glycome dependency.
        glc_occ, gal_occ = glc_c / 207.0, gal_c / 69.0
        glcnac_occ, galnac_occ = glcnac_c / 100.0, galnac_c / 100.0
        gale_rate = (3600.0 * 36.0 * enzyme["GALE"]
                     / (1.0 + glc_occ + gal_occ + glcnac_occ + galnac_occ))
        gale_gal = gale_rate * (glc_occ - gal_occ)
        gale_galnac = 0.1 * gale_rate * (glcnac_occ - galnac_occ)

        # A2 UDP-Gal apparent Km 3.2 µM and Vmax 574 pmol/h/mg total
        # protein in permeabilized CHO (PMC6661012, Fig. 3C). Translate
        # the Vmax using 250 pg HeLa protein and 4,839 reference SLC35A2
        # chains to a borrowed ~17,900/h per site. The GalNAc arm in
        # l08b_slc35a2_galnac shares that capacity (R-HSA-735702). Segawa
        # et al. report 2.5 µM apparent Km for UDP-GalNAc with human UGT1
        # in yeast microsomes (doi:10.1046/j.0014-2956.2001.02632.x Fig. 6).
        # SLC35A3 carries one selected GlcNAc branch, with 8 µM borrowed
        # from human SLC35D2 (PMID 15082721) and matched turnover. See
        # PMID 32938718 for evidence of alternative GlcNAc routes.
        # Symmetric exchange extends l08_golgi_gal_return. The assumed
        # UMP midpoint of 10 µM is shared by all the luminal requests.
        ump_l = lumen["golgi_ump_u"] / 10.0
        ump_c = self.reverse_exchange * available["cyt_ump_u"] / 10.0
        counter = 1.0 + ump_l + ump_c
        gal_c_occ, gal_l_occ = gal_c / 3.2, lumen[GAL] / 3.2
        galnac_c_occ, galnac_l_occ = galnac_c / 2.5, lumen[GALNAC] / 2.5
        glcnac_c_occ, glcnac_l_occ = glcnac_c / 8.0, lumen[GLCNAC] / 8.0
        a2 = (17900.0 * enzyme["SLC35A2"] / counter
              / (1.0 + gal_c_occ + gal_l_occ + galnac_c_occ + galnac_l_occ))
        a3 = 17900.0 * enzyme["SLC35A3"] / counter / (1.0 + glcnac_c_occ + glcnac_l_occ)
        into_gal = a2 * (gal_c_occ * ump_l - gal_l_occ * ump_c)
        into_galnac = a2 * (galnac_c_occ * ump_l - galnac_l_occ * ump_c)
        into_glcnac = a3 * (glcnac_c_occ * ump_l - glcnac_l_occ * ump_c)
        exchange = into_gal + into_galnac + into_glcnac

        dx = {name: -growth_h * amount for name, amount in x.items()}
        dx["cyt_udp_glc_u"] += self.udp_glc_supply_u_h - gale_gal
        dx["cyt_udp_glcnac_u"] += self.udp_glcnac_supply_u_h - gale_galnac - into_glcnac
        dx["cyt_udp_galnac_u"] += gale_galnac - into_galnac
        dx["cyt_udp_u"] += qtgal_u_h
        dx["cyt_ump_u"] += exchange
        dx[GAL] += into_gal
        dx[GALNAC] += into_galnac
        dx[GLCNAC] += into_glcnac
        dx["golgi_ump_u"] -= exchange
        dx["gal_incorporated_u"] += qtgal_u_h
        dx["fed_hex_u"] += self.udp_glc_supply_u_h
        dx["fed_hexnac_u"] += self.udp_glcnac_supply_u_h

        # ENTPD4 (PMID 9556635), ENTPD6 (PMID 10948193) and CANT1
        # (PMIDs 12234496/15248776) all hydrolyze luminal UDP. Apply native
        # met_entpd4_golgi, l01_entpd6 and l02_cant1 turnover scales as
        # assumed rates in h⁻¹ at T=10 min with an assumed midpoint of
        # 100 µM. Buffer water, calcium and other competing nucleotides.
        hydrolase = 6.0 * enzyme["ENTPD4"] + 4.16 * enzyme["ENTPD6"] + 12.0 * enzyme["CANT1"]
        recycled = hydrolase * saturation(lumen["golgi_udp_u"], 100.0)
        dx["golgi_udp_u"] -= recycled
        dx["golgi_ump_u"] += recycled
        dx["golgi_phosphate_u"] += recycled

        occupancy = {}
        for row in TRANSFERS:
            occupancy[row.enzyme] = occupancy.get(row.enzyme, 1.0) + lumen[row.site] / row.site_half_uM
        rates = {}
        for row in TRANSFERS:
            rate = (row.turnover_h * enzyme[row.enzyme]
                    * saturation(lumen[row.donor], row.donor_half_uM)
                    * (lumen[row.site] / row.site_half_uM) / occupancy[row.enzyme])
            dx[row.donor] -= rate
            dx[row.site] -= rate
            dx[row.product] += rate
            dx["golgi_udp_u"] += rate
            incorporated = "gal_incorporated_u" if row.donor == GAL else "hexnac_incorporated_u"
            dx[incorporated] += rate
            rates[f"gal_{row.label}_u_h"] = rate

        # l12_b3gnt2 and PMC7948737 Eq. 1. The purified human domain fit
        # gives 35.8/min, 216 µM UDP-GlcNAc and 8.99 mM LacNAc in the
        # rapid-equilibrium random-order law. Accessible tethered LacNAc
        # per lumen volume stands in for the assay's soluble acceptor.
        donor, acceptor = lumen[GLCNAC] / 216.0, lumen["n_lacnac_u"] / 8990.0
        extension = (60.0 * 35.8 * enzyme["B3GNT2"] * donor * acceptor
                     / (0.24 * (1.0 + donor + acceptor) + donor * acceptor))
        dx[GLCNAC] -= extension
        dx["n_lacnac_u"] -= extension
        dx["n_glcnac_u"] += extension
        dx["golgi_udp_u"] += extension
        dx["hexnac_incorporated_u"] += extension

        for name in INPUT_SITES:
            dx[name] += self.site_supply_u_h
        for name in SITES:
            exit_rate = self.dispatch_h * available[name]
            dx[name] -= exit_rate
            dx["exited_sites_u"] += exit_rate

        # The existing -QTGAL term remains in salvage.py. Both it and this
        # correction are included in the stoichiometric diagnostics below.
        correction = gale_gal - into_gal - growth_h * udp_gal_u
        dgal = correction - qtgal_u_h
        hexose = sum(x[name] for name in HEX_DONORS) + udp_gal_u + x["gal_incorporated_u"] - x["fed_hex_u"]
        hexnac = sum(x[name] for name in HEXNAC_DONORS) + x["hexnac_incorporated_u"] - x["fed_hexnac_u"]
        uridine = sum(x[name] for name in URIDINE) + udp_gal_u - x["fed_hex_u"] - x["fed_hexnac_u"]
        return GalactoseFlux(np.fromiter(dx.values(), float, len(STAGES)), correction, {
            **{f"gal_{name}": value for name, value in x.items()},
            **rates,
            "gal_gale_udp_gal_u_h": gale_gal,
            "gal_gale_udp_galnac_u_h": gale_galnac,
            "gal_golgi_udp_gal_uM": lumen[GAL],
            "gal_udp_gal_import_u_h": into_gal,
            "gal_udp_galnac_import_u_h": into_galnac,
            "gal_udp_glcnac_import_u_h": into_glcnac,
            "gal_golgi_udp_recycled_u_h": recycled,
            "gal_b3gnt2_u_h": extension,
            "gal_lacnac_dispatch_u_h": self.dispatch_h * available["n_lacnac_u"],
            "gal_core1_dispatch_u_h": self.dispatch_h * available["core1_u"],
            "gal_hexose_residual_u_h": (
                sum(dx[name] for name in HEX_DONORS) + dgal + dx["gal_incorporated_u"]
                - dx["fed_hex_u"] + growth_h * hexose
            ),
            "gal_hexnac_residual_u_h": (
                sum(dx[name] for name in HEXNAC_DONORS) + dx["hexnac_incorporated_u"]
                - dx["fed_hexnac_u"] + growth_h * hexnac
            ),
            "gal_uridine_residual_u_h": (
                sum(dx[name] for name in URIDINE) + dgal - dx["fed_hex_u"] - dx["fed_hexnac_u"]
                + growth_h * uridine
            ),
            "gal_site_residual_u_h": (
                sum(dx[name] + growth_h * x[name] for name in SITES)
                + dx["exited_sites_u"] + growth_h * x["exited_sites_u"]
                - len(INPUT_SITES) * self.site_supply_u_h
            ),
        })
