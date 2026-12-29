"""Q9P2H5 doi:10.1038/s41467-018-03107-0. Human USP35 opposes
APC/C-CDH1-dependent Aurora B turnover. Select accessible free
kinase at mitotic exit. Leave the separate nonproteolytic KLHL13
tag on chromosomal kinase unchanged. Reuse INCENP's free partner.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l09_fzr1 as apc
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.l09_erad import Delivery
from runs.contributions.l12_incenp import kinase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class RescueAurora(Component):
    source = (
        "Assume complete removal of four ubiquitins before proteasome "
        "capture. Buffer water and match capture slope at unit enzyme. "
        "Treat bound tags as retained through committed processing."
    )
    enzyme: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    recycled: Stock = reads_amount(U)
    k = parameter(0.5 / (U * T), nonnegative=True)
    rescue = cycle(rate=k * enzyme * tagged,
                   per_cycle=[move(1, tagged, available), form(4, recycled)], publish_extent=True)


active, occupied, retired = (
    cell.stock(cytosol, name, U) for name in (
        "mitotic_usp35", "proteasome_aurkb", "aurkb_peptide_tag_equivalents",
    )
)
# Borrow four-Ub cutoff and E2 assignments from late cyclin.
chain = tuple(cell.stock(cytosol, f"apc_aurkb_ub{i}", U) for i in range(1, 5))
parts: tuple[Component, ...] = (
    *(apc.CyclinTransfer(apc=apc.active, current=current, product=product,
                         charged=apc.charged_s if i else apc.charged_c,
                         idle=apc.ube2s if i else apc.ube2c).named(f"aurkb_apc_{i+1}")
      for i, (current, product) in enumerate(zip((kinase, *chain[:-1]), chain))),
    Access(pool=kinase).named("aurkb_before_incenp"),
    Access(pool=chain[-1]).named("aurkb_rescue_access"),
    RescueAurora(enzyme=active, tagged=chain[-1], available=kinase, recycled=ubiquitin),
    Delivery(extracted=chain[-1], available=free, occupied=occupied).named("deliver_aurkb"),
    Process(bound=occupied, free=free, products=retired).named("retire_aurkb"),
    degradation(active, 0.1 / T, source="Assume 10 T available lifetime as for mitotic E2 pulse."),
)
# At fixed CDH1 and kinase compare INCENP capture across USP35
# inputs. Count each chain once for kinase and by length for Ub.
# Occupied and retired each account for four committed tags.
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, occupied, retired, *chain)}
