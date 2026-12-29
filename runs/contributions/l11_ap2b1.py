"""Resolve a late AP2B1 contact in two occupied arrestin necks.
Compare AVPR2 and ADRB2 entry as pit Src varies. Each committed
neck still contains its receptor, ARRB2 and complete neck until
scission, with one extra beta2 phosphate beyond mu2 and receptor.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l11_adrb2_arrb as beta, l11_avpr2_arrb as v2
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class AdaptinDisengagement(Component):
    source = (
        "PMID 11777907 ARRB2 contact with beta2-adaptin. PMID 18938240 "
        "c-Src-dependent AP2B1 Y737 phosphorylation in coated pits "
        "including beta2-adrenergic and V2 receptor responses. PMC11115578 "
        "contact dissociation. Assume a late branch where arrestin loses "
        "the adaptin contact but clathrin retains cargo through scission. "
        "Keep parallel basal entry. Assume 1/T marking at unit kinase "
        "and ATP, existing scission rate, rapid beta2 dephosphorylation "
        "upon release. Return two Pi from beta2 and dynamin, leaving "
        "mu2 marked for PP2A. Water buffered."
    )
    enzyme: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    epsin: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    team: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=transfer * enzyme * captured * atp,
                 per_cycle=[move(1, captured, committed), move(1, atp, adp)], publish_extent=True)
    depart = cycle(rate=release * committed * membrane * donor,
                   per_cycle=[move(1, committed, internal), move(1, membrane, patch), form(1, epsin),
                              form(1, coat), form(1, adaptor), form(1, team), move(1, donor, released),
                              form(2, pi)], publish_extent=True)


enzyme, adr, avp = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "pit_active_src", "adrb2_arrb2_neck_ap2b1_py737", "avpr2_arrb2_neck_ap2b1_py737",
    )
)
parts: tuple[Component, ...] = (
    *(AdaptinDisengagement(enzyme=enzyme, captured=cargo, committed=held, internal=inside,
                           membrane=beta.bud, patch=beta.coated, epsin=beta.membrane, coat=beta.lattice,
                           adaptor=beta.amph, team=beta.dynamin, atp=atp_c, adp=adp_c,
                           donor=beta.gtp, released=beta.gdp, pi=beta.phosphate_c).named(label)
      for cargo, held, inside, label in ((beta.captured, adr, beta.entered, "ap2b1_adrb2"),
                                        (v2.captured, avp, v2.internal, "ap2b1_avpr2"))),
    synthesis(enzyme, 0 * U / T, source="Optional active pit-localized Src."),
    degradation(enzyme, 0.05 / T, source="Borrow 20 T AAK1 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
