"""P08243, RHEA:12228. Human glutamine-dependent ASNS in cytosol.

PMID 39627226 Table 1 reports WT apparent Km values at pH 8 and
37 °C of 0.25 mM Asp and 0.9 mM Gln. Use l01_aspg's 1 U per mM.
The 25 °C Asp value and free ammonia kinetics are separate conditions.
Assume complete nitrogen transfer with buffered water and protons.
ASNS competes with CAD and DARS1 for Asp and supplies NARS1 and ASPG.
ATP gives AMP plus PPi. Track both nitrogen atoms on Asn and one on Glu.
"""

from runs.oligomerization import homomer
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l01_aspg import asn, asp
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l05_snat1 import glutamine
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AsparagineSynthesis(Component):
    source = (
        "Assume independent substrate occupancy with ATP midpoint 1 U "
        "and 1/T turnover as in ASPG. Keep assay turnover in seconds "
        "separate from the illustrative T scale."
    )
    enzyme: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    residue: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    amidate = cycle(
        rate=turnover * enzyme * acceptor / (0.25 * U + acceptor)
        * donor / (0.9 * U + donor) * atp / (1 * U + atp),
        per_cycle=[spend(1, acceptor), spend(1, donor), spend(1, atp),
                   form(1, product), form(1, residue), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_asns", U)
reaction = AsparagineSynthesis(
    enzyme=active, acceptor=asp, donor=glutamine, product=asn, residue=glutamate,
    atp=atp_c, amp=amp, ppi=ppi,
)
# ASNS forms a 2-chain enzyme. Mature ASNS counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
asns_assembly = homomer(
    "ASNS", cytosol, active, ((1, 1, 2),),
    particles=False, association=0.5 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB P08243 (ASNS), RHEA:12228. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(asns_assembly.chain, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, }
parts = (*parts, *asns_assembly.parts)
start.update(asns_assembly.start)
