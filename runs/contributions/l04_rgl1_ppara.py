"""Route KRAS-GTP to RalA through PPARA-induced RGL1.

R-HSA-1989777. Reactome lists positive regulation by the PPARA:RXRA
coactivator complex, citing PMID 20110263 (HepG2 PPARalpha ChIP-chip
with GW7647). That abstract does not name RGL1, so the direction rests
on the Reactome curation and no fold change is used. Select free
NCOA1 as the one coactivator and pool the other listed cofactors as
permissive.

PMID 7498475: RGL, a ralGDS family member, binds GTP-bound ras p21 as
an effector, and GTP-bound rap1 competes for it. UniProt Q9NZL6
describes a probable Ral exchange factor. Assume one RGL1 per
membrane KRAS-GTP, that only the recruited form exchanges RalA, and
that occupied KRAS-GTP is withheld from RASA1 until release. Rap1
competition is not represented. Exchange borrows the RALGPS1 scale.
Intrinsic and GAP reset of RalA stay with their owners, so this adds
exchange only.

Each exchange spends one shared GTP and returns one GDP. Compare a
PPARA pulse at fixed KRAS-GTP and RalA. Follow RalA-GTP at the
exocyst, MYO1C and FOXO4, KRAS-GTP left for RASA1, and GTP use.
Count one KRAS, one GTP and one RGL1 per recruited unit. Implemented
without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import translation as tr
from runs.contributions.l04_apoa5_ppara import ppara_message
from runs.contributions.l05_kras import on as kras_gtp
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_ncoa1 import free as ncoa1
from runs.contributions.l08_ralgps1 import active, inactive
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class RasRecruitment(NucleosomeContact):
    source = "PMID 7498475. Borrow the HRAS effector 1/(U T) binding and 0.5/T escape."


class RecruitedExchange(Component):
    source = (
        "Q9NZL6. Borrow the RALGPS1 exchange scale of 1/(U² T). One GDP "
        "leaves as one shared GTP binds. No reset here."
    )
    gef: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(rate=activity * gef * inactive * donor,
                 per_cycle=[move(1, inactive, active), move(1, donor, displaced)],
                 publish_extent=True)


rgl1, recruited, engaged = states = tuple(cell.stock(cytosol, k, U) for k in (
    "cytosolic_rgl1", "membrane_kras_gtp_rgl1", "rgl1_ribosomes",
))
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start, message = ppara_message("rgl1", ncoa1)
parts += (
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=rgl1).named("l04_translate_rgl1"),
    # Translation is the only source. The 10 T free lifetime is assumed.
    degradation(rgl1, 0.1 / T, source="Assume 10 T lifetime, as for membrane RALGPS1."),
    Access(pool=rgl1).named("l04_rgl1_access"),
    RasRecruitment(reader=rgl1, free=kras_gtp, bound=recruited).named("l04_rgl1_kras_recruitment"),
    RecruitedExchange(gef=recruited, inactive=inactive, active=active, donor=gtp,
                      displaced=gdp).named("l04_rgl1_rala_exchange"),
)
start.update({s: 0 * U for s in states})
