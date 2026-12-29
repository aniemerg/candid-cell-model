"""Developing skeletal muscle with permissive exposed ACTA1 sites.
Compare M-band CKM demand and ACTA1 available for decoration as
embryonic head input varies. Each attached state holds one ACTA1
with its structural ADP. Count motor adenylate separately in loaded
and attached, and one extra phosphate only in loaded. Stop before
force feedback. No fast adult MYH2 input required.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_myom1 import local_atp, local_adp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_acta1 import retained
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EmbryonicHead(Component):
    source = (
        "PMC4858979 WT human embryonic S1, actomyosin ADP release "
        "22/s and affinity 14 micromolar. Use slow release qualitatively, "
        "without a seconds/T conversion. Assume 2 T ADP residence, "
        "1 T hydrolysis and attachment at unit inputs. Pool ATP capture "
        "and hydrolysis on a detached head. Approximate rapid detachment "
        "after ADP loss in ATP-rich conditions. Water and Mg buffered."
    )
    ready: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    charging = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    hydrolyze = cycle(rate=charging * ready * atp, per_cycle=[move(1, ready, loaded), spend(1, atp)])
    stroke = cycle(rate=binding * loaded * actin, publish_extent=True,
                   per_cycle=[move(1, loaded, attached), spend(1, actin), form(1, pi)])
    recover = cycle(rate=release * attached,
                    per_cycle=[move(1, attached, ready), form(1, actin), form(1, adp)])


ready, loaded, attached = (cell.stock(cytosol, name, U) for name in (
    "assembled_myh3_heads", "myh3_adp_pi", "acta1_myh3_adp",
))
parts: tuple[Component, ...] = (
    EmbryonicHead(ready=ready, loaded=loaded, actin=retained, attached=attached,
                  atp=local_atp, adp=local_adp, pi=phosphate_c),
    Access(pool=ready).named("myh3_head_access"),
    synthesis(ready, 0 * U / T, source="Effective developmental head supply including light chains."),
    degradation(ready, 0.01 / T, source="Borrow free skeletal head loss from MYL1."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ready, loaded, attached)}
