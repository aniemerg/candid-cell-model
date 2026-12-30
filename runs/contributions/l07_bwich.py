"""Optional B-WICH remodeling of the existing wrapped rDNA cohort.

Q9UIG0 IDA 746097 supports BAZ1B membership, NAS 746074 links Pol I.
Histone binding (746062, IEA) does not specify a mark. Human rDNA
studies PMID 21559432 support a promoter accessibility effect without
requiring increased UBF binding. Assume wrapped templates are available
to B-WICH without assigning a particular histone recognition mechanism.

Enable l07_wrapping at 1/T rewrapping and add 1 U of available
SNF2H/nuclear myosin sets. Contrast with no partner input. Follow
free BAZ1B, exposure and 47S release. Each bound BAZ1B equivalent holds
one partner set until release. Closed structural partner cohort.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.contributions.l07_auts2 import Auts2Recruitment
from runs.contributions.l07_nbaf import NeuronalOpening
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_sl1 import sl1_ready
from runs.contributions.l07_wrapping import wrapped
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class BwichAssembly(Auts2Recruitment):
    source = "PMID 16603771. Borrow reversible 1 T assembly at unit input and 2 T residence."


class RdnaExposure(NeuronalOpening):
    source = (
        "PMID 21559432. Borrow the neuronal remodeling scale of 0.4/(U² T), "
        "one ATP equivalent per opening and rapid nucleocytosolic exchange."
    )


baz1b = cell.stock(nucleus, "available_baz1b", U)
partners = cell.stock(nucleus, "snf2h_nuclear_myosin_sets", U)
active = cell.stock(nucleus, "active_bwich", U)
start: dict[Stock, Quantity] = {baz1b: 1 * U, partners: 0 * U, active: 0 * U}
assembly = BwichAssembly(available=baz1b, complex_site=partners, recruited=active)
opening = RdnaExposure(
    enzyme=active, closed=wrapped, opened=sl1_ready, atp=atp_c, adp=adp_c, phosphate=phosphate_c,
)
supply = pt.synthesis(baz1b, 0.05 * U / T, source="Assume nuclear input balances basal loss.")
loss = pt.degradation(baz1b, 0.05 / T, source="Assume free lifetime 20 T as for SMARCA2.")
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=baz1b).named("free_baz1b_access"),
    assembly, opening, supply, loss, RemodelerAccess(pool=wrapped).named("rdna_unwrap_access"),
)
