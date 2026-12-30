"""Q68CL5, PMID 34782749 and doi:10.1038/s41467-026-73195-w.
Resolve an optional eight-component holo-TPGC cohort. Use one
functional allotment of each, without inferring measured copies,
an obligatory assembly order or inactivity of all smaller forms.
Replace equal preloaded l12_ttll1 enzyme with these precursors,
holding existing ongoing supply fixed. Compare TTLL6 substrate
and glutamate use with variable TPGS2. Each committed complex
leaves with all eight components on existing TTLL1 turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ttll1 import enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlutamylaseAssembly(Component):
    source = (
        "Assume cooperative association with a CSTPP1:LRRC49 "
        "set before commitment with TTLL1, TPGS1, NICN1, TBC1D19 "
        "and KIAA1841. Each encounter takes 1 T at unit partners, "
        "matching TTLL1 unit-input ligation. Assume 2 T escape."
    )
    adaptor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=on * adaptor * scaffold,
                 per_cycle=[move(1, adaptor, captured), spend(1, scaffold)])
    release = cycle(rate=off * captured, per_cycle=[move(1, captured, adaptor), form(1, scaffold)])
    finish = cycle(rate=on * captured * partners,
                   per_cycle=[move(1, captured, holo), spend(1, partners)], publish_extent=True)


adaptor, scaffold, captured, partners = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_tpgs2", "cstpp1_lrrc49_set", "tpgs2_cstpp1_lrrc49", "ttll1_tpgs1_nicn1_tbc1d19_kiaa1841_set",
    )
)
parts: tuple[Component, ...] = (
    GlutamylaseAssembly(adaptor=adaptor, scaffold=scaffold, captured=captured, partners=partners, holo=enzyme),
    Access(pool=adaptor).named("tpgs2_access"),
    Access(pool=captured).named("tpgs2_capture_access"),
    synthesis(adaptor, 0 * U / T, source="Optional resolved TPGS2 supply."),
    degradation(adaptor, 0.05 / T, source="Borrow active TTLL1 mean lifetime 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# TPGS2 (UniProt Q68CL5, GO:0030674) supplies the cytosol pool read by GlutamylaseAssembly.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "TPGS2", adaptor, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
