"""Conditional SUMO-sensitive INHA reporter sharing nuclear SF-1.

Compare INHA occupancy and ARF-dependent tag transfer with or without
PIAS3 at fixed supplied INHA sites. Count tagged and INHA-bound SF-1
alongside the CYP19A1 and CYP11A1 cohorts. Follow initially free SF-1
through first capture only for tagged molecules. Their subsequent binding
to permissive sites is unresolved, so avoid inferring CYP repression.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l04_mnt, l04_nr0b1, transcription as tx
from runs.contributions.l09_arf import charged, free
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Sf1Conjugation(Component):
    source = (
        "Reactome R-HSA-4546386. Select PIAS3 from the alternative "
        "ligases and assume one SUMO1 on free SF-1's DNA-binding domain. "
        "PMID 18838537 reports selective loss of binding to the noncanonical "
        "inhibin-alpha site with Lys119 modification. Use complete exclusion "
        "there for a short pulse before editing. Assume l10_pias1 kinetics "
        "of 1 U/T at unit inputs, omitting other SUMO sites."
    )
    ligase: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    tag = cycle(rate=transfer * ligase * target * loaded,
                per_cycle=[move(1, target, tagged), move(1, loaded, spent)],
                publish_extent=True)


class InhaBinding(l04_nr0b1.SF1Binding):
    source = "PMID 18838537. Borrow CYP19A1 association and release for unmodified SF-1."


class InhaOutput(l04_mnt.MNTTemplate):
    source = "Assume an accessible gonadal INHA reporter with the existing SF-1 Pol II weighting."


pias3 = cell.stock(nucleus, "active_pias3", U)
modified = cell.stock(nucleus, "sumo1_nr5a1_dbd", U)
vacant = cell.stock(nucleus, "inha_vacant", U)
bound = cell.stock(nucleus, "inha_sf1", U)
rna = cell.stock(nucleus, "inha_induced_rna", U)
reaction = Sf1Conjugation(ligase=pias3, target=l04_nr0b1.sf1, tagged=modified,
                          loaded=charged, spent=free)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(pias3, 0 * U / T, source="Conditional PIAS3 pulse only."),
    degradation(pias3, 0.1 / T, source="Borrow 10 T illustrative lifetime from PIAS1."),
    InhaBinding(free=l04_nr0b1.sf1, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    InhaOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=bound, message=rna),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pias3, modified, vacant, bound, rna)}
