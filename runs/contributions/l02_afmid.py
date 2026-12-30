"""Follow N-formylkynurenine into cytosolic transamination.

Q63HM1 GO:0005829 and row 479209 (IEA, EC 3.5.1.9). Human KYAT1
UniProt Q16773, EC 2.6.1.7 and PMID 19338303 motivate irreversible
kynurenate production with rapid cyclization. Restrict the acceptor to
2-oxoglutarate. No assumed movement to the mitochondrial AADAT pool.
Water and protons implicit. Assume stable PLP loading of incoming KYAT1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.bridge_supply import assemble_supply
from runs.contributions.l03_bbox1 import keto
from runs.contributions.l05_lss import formate
from runs.contributions.l08_vglut1 import glutamate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class KynurenineProduction(Component):
    source = (
        "Q63HM1 and Q16773. Assume a 1 T hydrolysis scale at unit "
        "arylformamidase, twice the downstream hazard borrowed from "
        "l03_aadat at unit aminotransferase and keto acid."
    )
    afmid: Stock = reads_amount(U)
    kyat1: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    kyn: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    glutamate: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    hydrolyze = cycle(
        rate=cleavage * afmid * precursor,
        per_cycle=[spend(1, precursor), form(1, kyn), form(1, carbon)],
        publish_extent=True,
    )
    transaminate = cycle(
        rate=transfer * kyat1 * kyn * acceptor,
        per_cycle=[spend(1, kyn), spend(1, acceptor), form(1, acid), form(1, glutamate)],
        publish_extent=True,
    )


afmid = cell.stock(cytosol, "active_afmid", U)
kyat1 = cell.stock(cytosol, "active_kyat1", U)
precursor = cell.stock(cytosol, "n_formylkynurenine", U)
kyn = cell.stock(cytosol, "kynurenine", U)
acid = cell.stock(cytosol, "kynurenate", U)
route = KynurenineProduction(afmid=afmid, kyat1=kyat1, precursor=precursor, kyn=kyn,
                              carbon=formate, acceptor=keto, acid=acid, glutamate=glutamate)
parts: tuple[Component, ...] = (
    route,
    *(synthesis(s, 0.05 * U / T, source="Assume steady active protein replacement at 1 U.")
      for s in (afmid, kyat1)),
    *(degradation(s, 0.05 / T, source="Borrow the l03_aadat illustrative 20 T lifetime.")
      for s in (afmid, kyat1)),
)
# Compare kynurenate and shared BBOX1 demand after adding precursor with
# and without AFMID. Precursor + kyn + acid tracks this initially absent
# pulse. Each transferred nitrogen goes to the shared glutamate pool.
start: dict[Stock, Quantity] = {
    afmid: 1 * U, kyat1: 1 * U, precursor: 0 * U, kyn: 0 * U, acid: 0 * U,
}


# Human AFMID, UniProtKB 2026_04 Q63HM1. Release one free cytosolic chain per translation
# completion.
# UniProtKB Q63HM1, RHEA:13009, inferred from a protein family rule.
# Count 2 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
afmid_assembly, expression_birth = assemble_supply(
    parts, "AFMID", afmid, cytosol, ((1, 1, 2),),
    route="rapid", existing_message=True, shared=False,
    association=1 / (U * T), dissociation=0.05 / T,
    occupancy=0 / U, loss=0.025 / T,
    source="AFMID precursor loss is illustrative. UniProtKB Q63HM1 supports the assembly.",
)
parts = expression_birth.parts
start.update(expression_birth.start)
