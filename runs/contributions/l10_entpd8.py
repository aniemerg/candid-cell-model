"""Q5MY95 RHEA:20988. Optional ENTPD8 at the cell surface.

PMID 16752921 as curated in UniProt, Mg at pH 7.5, ATP and ADP
Km 226 and 127 µM. Use this matched pair rather than the ATP value
of 81 µM from PMID 17095758. At the CD73 bath scale 1 mM/U, ATP
competes with P2X and ADP can exchange between two ectonucleotidases.
Each AMP formed through both cuts returns two extracellular phosphate
units. No cytosolic ATP draw. Buffer water and protons.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_p2rx1 import atp
from runs.contributions.l06_plpp3 import phosphate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nt5e import amp
from runs.contributions.l11_entpd2 import adp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceNtpdaseEight(Component):
    source = (
        "Assume mutually exclusive nucleotide binding. PMID 17095758 "
        "supports triphosphate preference. Choose 1/T ATP turnover "
        "as for ENTPD2 and an illustrative 0.4/T for ADP."
    )
    enzyme: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    first_rate = parameter(1 / T, nonnegative=True)
    second_rate = parameter(0.4 / T, nonnegative=True)
    _a = tri / (0.226 * U)
    _b = di / (0.127 * U)
    _available = enzyme / (1 + _a + _b)
    first = cycle(
        rate=first_rate * _available * _a,
        per_cycle=[move(1, tri, di), form(1, pi)], publish_extent=True,
    )
    second = cycle(
        rate=second_rate * _available * _b,
        per_cycle=[move(1, di, mono), form(1, pi)], publish_extent=True,
    )


active = cell.stock(cytosol, "surface_entpd8", U)
route = SurfaceNtpdaseEight(enzyme=active, tri=atp, di=adp, mono=amp, pi=phosphate)
parts: tuple[Component, ...] = (
    route, Access(pool=adp).named("extracellular_adp_access"),
    synthesis(active, 0 * U / T, source="Optional surface cohort in the extracellular pulse."),
    degradation(active, 0.1 / T, source="Borrow ENTPD2 mean active lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
