"""Residual mitotic checkpoint signal during a securin tagging pulse.

Q13257, PMID 25383541. A checkpoint complex containing one CDC20 can
bind a second CDC20 on active APC/C. Supply the checkpoint-specific
CDC20 with closed MAD2L1 as a preformed pair. It is distinct from the
CDC20 already on APC/C and from the later FZR1-displaced cohort. Keep
the original opposed-domain dependence of securin tagging unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_securin import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ClosedMad2Inhibition(Component):
    source = (
        "Use one BUBR1:BUB3 per closed MAD2L1:CDC20. Assume assembly "
        "and sequestration on the 1 T FZR1 exchange scale at unit inputs. "
        "Neglect disassembly and APC/C loss while inhibited during this "
        "early interval. No new checkpoint generation in this pulse."
    )
    pair: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    checkpoint: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    completion = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=completion * pair * partners,
                     per_cycle=[spend(1, partners), move(1, pair, checkpoint)])
    inhibit = cycle(rate=capture * checkpoint * ligase,
                    per_cycle=[spend(1, checkpoint), spend(1, ligase), form(1, held)],
                    publish_extent=True)


pair = cell.stock(cytosol, "closed_mad2l1_cdc20", U)
partners = cell.stock(cytosol, "bubr1_bub3", U)
checkpoint = cell.stock(cytosol, "mitotic_checkpoint_complex", U)
held = cell.stock(cytosol, "mcc_apc_cdc20", U)
route = ClosedMad2Inhibition(pair=pair, partners=partners, checkpoint=checkpoint,
                             ligase=active, held=held)
parts: tuple[Component, ...] = (route,)
# Vary pair at equal partners and positive opposed domains. Track securin
# products and count one MAD2L1 per pair, checkpoint or held assembly.
start: dict[Stock, Quantity] = {s: 0 * U for s in (pair, partners, checkpoint, held)}
