"""Per-cell reference amounts for the reduced, proliferating HeLa projection.

The time unit is one hour. The common amount unit is a µM equivalent in
the reference cytosol, i.e. 0.94 amol at the default volume. Whole-cell
assays constrain amounts. They do not establish cytosolic concentrations.
Treating an entire chain count as accessible is an upper-bound assumption.
This conversion applies to this scenario only.
"""
import csv
from dataclasses import dataclass
from functools import lru_cache
import math
from pathlib import Path

from .turnover import DOUBLING_H, rate_for
from .qtrt import initial_tgt_u, partition

# PMID 16418172, BioNumbers 106664, separate HeLa cytoplasmic preparation.
# Not the volume per cell of the whole culture or the culture medium.
CYTOSOL_PL = .94
# doi:10.3390/ijms24032081 §2.4 gives a *whole-cell* reference of 2425 µm^3.
WHOLE_CELL_PL = 2.425
MOLECULES_PER_AMOL = 602214.076  # 6.02214076e23 mol^-1 exactly
INPUTS = Path(__file__).resolve().parents[2] / "calibration/hela/frozen"
# Historic gene aliases (e.g. GTDC1, B3GNTL1) are resolved by accession.
ID = dict(QTRT1="Q9BXR0", QTRT2="Q9H974", QNG1="Q5T6V5", QTMAN="Q4AE62",
          QTGAL="Q67FW5", SLC35F2="Q8IXU6", SLC2A1="P11166", LDHA="P00338",
          HK1="P19367", HK2="P52789", PFKP="Q01813", PKM="P14618")


@lru_cache(maxsize=1)
def chains():
    """Use only frozen development estimates from the HeLa proteome."""
    with (INPUTS / "abundance/focus.csv").open(newline="") as stream:
        return {row["accession"]: row for row in csv.DictReader(stream)}


@dataclass(frozen=True)
class Context:
    cytosol_pl: float = CYTOSOL_PL
    doubling_h: float = DOUBLING_H
    size_scale: float = 1.0  # multiplier of protein copies when testing mass uncertainty
    pairing: float = 2.0  # (µM h)^−1, borrowed from SC03 l06_queuine.TgtAssembly
    accessible_tgt: float = 1.0  # accessible fractions of total chains, unknown
    supply_scale: float = 1.0

    def __post_init__(self):
        if (not all(math.isfinite(x) and x > 0 for x in (self.cytosol_pl, self.size_scale))
                or not self.doubling_h > 0 or not 0 <= self.accessible_tgt <= 1
                or not math.isfinite(self.pairing) or self.pairing < 0
                or not math.isfinite(self.supply_scale) or self.supply_scale < 0):
            raise ValueError("Positive reference size, finite rates and a physical accessible fraction required")

    @property
    def growth(self):
        """ln(2)/doubling time, h^-1. Use doubling_h=inf for zero growth."""
        return math.log(2.) / self.doubling_h

    @property
    def copies_per_u(self):
        return self.cytosol_pl * MOLECULES_PER_AMOL

    def copies(self, gene):
        return self.size_scale * float(chains()[ID[gene]]["input_copies"])

    def amount(self, gene, eligible=1.):
        if not 0 <= eligible <= 1:
            raise ValueError("Active or accessible fraction exceeds the measured total")
        return eligible * self.copies(gene) / self.copies_per_u

    @lru_cache(maxsize=128)
    def intrinsic(self, gene):
        return rate_for(ID[gene])

    def loss(self, gene):
        return self.intrinsic(gene) + self.growth

    def supply(self, gene, eligible=1.):
        return self.supply_scale * self.amount(gene, eligible) * self.loss(gene)

    def flux_to_u_h(self, nmol_per_million_per_h):
        # 1 nmol / 10^6 cells = 1000 amol per cell.
        return nmol_per_million_per_h * 1000 / self.cytosol_pl

    def pmol_per_well(self, u, cells):
        # 1 pmol = 10^6 amol. Use actual or explicitly assumed cell count.
        return u * self.cytosol_pl * cells / 1e6

    def tgt(self, immature_qtrt1_u=0.):
        """Balanced free QTRT1, free QTRT2 and active 1:1 heterodimer in U.

        In addition to growth, co-retire both bound chains at the smaller
        intrinsic rate. Excess loss of either chain returns its survivor to
        the free pool. Total intrinsic loss of each chain is then exactly its
        own rate times its free-plus-bound stock. This partition is assumed.
        Solve b*(T1−E)*(T2−E) = (growth + max(k1,k2))*E stably.
        """
        t1, t2 = self.amount("QTRT1"), self.amount("QTRT2")
        active = initial_tgt_u(
            t1, t2, immature_qtrt1_u, self.accessible_tgt,
            self.pairing, max(self.loss("QTRT1"), self.loss("QTRT2")),
        )
        first, second = partition(t1, t2, immature_qtrt1_u, active, self.accessible_tgt)
        return first.raw_free_u, second.raw_free_u, active


def chain_rates(context, f1, f2, active):
    """Time derivatives, using the once-only birth and loss accounting above."""
    k1, k2 = context.intrinsic("QTRT1"), context.intrinsic("QTRT2")
    assemble = context.pairing * f1 * f2
    u1 = context.supply("QTRT1", context.accessible_tgt)
    u2 = context.supply("QTRT2", context.accessible_tgt)
    return (u1 - (k1 + context.growth)*f1 - assemble + max(0., k2-k1)*active,
            u2 - (k2 + context.growth)*f2 - assemble + max(0., k1-k2)*active,
            assemble - (max(k1, k2) + context.growth)*active)
